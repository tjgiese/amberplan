# MM Kernels: Cache-Aligned Data Layouts, Spatial Sorting, and 4-Way Loop Unrolling

This document details the low-level CPU memory architecture and instruction-level optimizations used in the pure-MM non-bonded kernels (`triclinic_md_aligned.hpp` and `main_mm_mpi.cpp`), alongside the design trade-offs compared to the zero-copy `std::array<double, 3>` layout used in the QM/MM driver (`qmmm_nlist.hpp`).

---

## 1. Memory Layout: Frequency-Split AoS (`PosType` and `ForceVec`)

In pairwise molecular dynamics force evaluation, every neighbor interaction `(i, j)` accesses all three spatial coordinates `(x, y, z)` and the atom `type` simultaneously, and—when using Newton's third law—accumulates all three force components `(fx, fy, fz)` onto atom `j` simultaneously.

Instead of splitting components across separate arrays (`x[]`, `y[]`, `z[]`, `type[]`), `AtomStorage` groups fields by **access lifecycle** and aligns hot structs to 32-byte half-cache-line boundaries:

```cpp
// Hot read-only struct during force & neighbor loops: exactly 32 bytes
struct alignas(32) PosType {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    int32_t type = 0;
    int32_t pad = 0;
};
static_assert(sizeof(PosType) == 32);

// Hot read-write struct during force loop: exactly 32 bytes
struct alignas(32) ForceVec {
    double fx = 0.0;
    double fy = 0.0;
    double fz = 0.0;
    double pad = 0.0;
};
static_assert(sizeof(ForceVec) == 32);
```

### Hardware & Microarchitectural Benefits

| Metric | Pure SoA (`x[], y[], z[], type[]`) | Aligned Hybrid AoS (`PosType` + `ForceVec`) |
| :--- | :--- | :--- |
| **L1D Cache Line Fetches per Random `j`** | Up to **4 separate cache lines** (`x[j]`, `y[j]`, `z[j]`, `type[j]`) | **1 single 32-byte fetch** (2 atoms fit cleanly in one 64B cache line; never straddles a cache-line boundary) |
| **DTLB Page Walks per Random `j`** | Up to **4 separate virtual memory pages** | **1 single virtual memory page** |
| **Newton's 3rd Law Write (`force[j] -= f`)** | Dirties **3 separate cache lines** (`fx[j], fy[j], fz[j]`) | Dirties **1 single cache line** (`force[j]`) |
| **SIMD Gather Bottleneck** | Relies on `vgatherdpd` / `vscatterdpd` (high latency on modern x86 CPUs) | Uses standard aligned 256-bit loads (`vmovapd`) without hardware gather/scatter stalls |
| **Cold Data Pollution** | Avoided | Avoided (`vel[]` and `global_id[]` are stored in separate vectors and never loaded during force sweeps) |

### Comparison with QM/MM Zero-Copy Layout (`std::array<double, 3>`)
In `qmmm_nlist.hpp`, `SystemStorage` uses unpadded 24-byte `std::array<double, 3>` (`[[x, y, z], ...]`) so that `&pos[0][0]` casts directly to `const double*` for C/Fortran QM APIs without repacking. Because QM SCF evaluation accounts for >90% of wall-clock time in QM/MM runs, eliminating layout conversion overhead outweighs the minor cache-line straddling penalty of 24-byte structs.

---

## 2. Half-Cutoff Spatial Binning & Cache-Locality Sorting

### Half-Cutoff Cartesian Sub-Binning (`0.5 * r_list`)
Rather than dividing the domain into cubic bins of edge length $r_{	ext{list}} = r_{	ext{cut}} + r_{	ext{skin}}$ (which searches a $3 	imes 3 	imes 3$ stencil of volume $27 r_{	ext{list}}^3$), `TriclinicNeighborList` uses bins of edge length $0.5 \, r_{	ext{list}}$ with a pruned $5 	imes 5 	imes 5$ half-shell stencil (63 cells):
* **Search Volume Reduction:** Drops candidate cell volume from $27 \, r_{	ext{list}}^3$ down to $pprox 15.6 \, r_{	ext{list}}^3$, eliminating over **42%** of wasted $r^2 < r_{	ext{list}}^2$ distance checks during neighbor list construction.
* **Triclinic AABB Robustness:** By wrapping all local and ghost atoms in a Cartesian Axis-Aligned Bounding Box (AABB) after transforming fractional coordinates $\mathbf{r} = \mathbf{H}\mathbf{s}$, bin geometry remains strictly orthogonal regardless of how severely skewed $\mathbf{H}$ is.

### Periodic Spatial Bin Sorting (`sort_and_build`)
Whenever the Verlet list rebuilds (typically every 10–20 timesteps when $\max_i \|\Delta \mathbf{r}_i\| > r_{	ext{skin}}/2$):
1. Each local atom $i \in [0, N_{	ext{local}})$ is assigned its flattened Cartesian cell index `(iz * ny + iy) * nx + ix`.
2. Local atoms are permuted in memory (`pos`, `vel`, `global_id`) into ascending cell order.
3. **Cache Effect:** Because neighboring atoms reside in the same or adjacent cells, their indices `j0, j1, j2, j3` in the Compressed Row Storage (CSR) neighbor array are tightly clustered in memory. When atom `i` iterates over its neighbor list, consecutive `pos[j]` and `force[j]` accesses hit the exact same 64-byte L1D cache lines already prefetched by neighboring iterations.

---

## 3. 4-Way Unrolled Pairwise Force Kernel (`compute_lj_forces_unrolled4`)

The inner loop in `triclinic_md_aligned.hpp` unrolls neighbor traversal by 4 (`idx += 4`) to saturate floating-point execution ports and eliminate branch mispredictions:

### Key Instruction-Level Optimizations

1. **Breaking Loop-Carried Dependency Chains:**
   Accumulating directly into a single `(fxi, fyi, fzi)` forces the CPU to serialize floating-point additions (`vaddsd`, ~3–4 cycle latency per addition). Maintaining four independent accumulator sets `(fxi0..3, fyi0..3, fzi0..3)` lets out-of-order execution units issue 4 independent addition chains concurrently and reduce them once at the end of atom `i`'s loop.

2. **Pipelined Reciprocal Divisions (`1.0 / r2`):**
   Floating-point division (`vdivpd`) has high latency (~13–14 cycles) but is pipelined on modern x86 cores. Issuing `m0 / r2_0`, `m1 / r2_1`, `m2 / r2_2`, and `m3 / r2_3` back-to-back overlaps their execution latencies.

3. **Branchless Cutoff Masking:**
   Because the Verlet list stores pairs out to $r_{	ext{cut}} + r_{	ext{skin}}$, roughly 25–35% of pairs in the skin shell have $r^2 \ge r_{	ext{cut}}^2$. Using an `if (r2 < r_cut_sq)` branch inside the inner loop causes frequent branch mispredictions (~15–20 cycle penalty each). Instead, the kernel evaluates a branchless mask:
   ```cpp
   const double m0 = (r2_0 < r_cut_sq) ? 1.0 : 0.0;
   const double inv_r2_0 = m0 / r2_0;
   ```
   The compiler emits a branchless `vcmpsd` + `vandpd` instruction sequence; when `m0 == 0.0`, `inv_r2_0`, `inv_r6_0`, `f0`, and all force/virial increments evaluate cleanly to `0.0` with zero control-flow hazards.

4. **Alias-Free Newton Scatter (`force[j0..j3]`):**
   Because a Verlet neighbor list contains no duplicate neighbor indices for a given atom `i`, `j0`, `j1`, `j2`, and `j3` are guaranteed to point to four distinct `ForceVec` structs. Combined with `__restrict` pointers (`const PosType* __restrict pos`, `ForceVec* __restrict force`), the compiler knows `force[j0..j3]` cannot alias each other or `pos`, enabling aggressive load/store scheduling without false memory-dependence stalls.

5. **Full 6-Component Triclinic Virial Accumulation:**
   The symmetric virial tensor $\mathbf{W} = \sum_{i<j} \Delta \mathbf{r}_{ij} \otimes \mathbf{F}_{ij}$ (`Wxx, Wyy, Wzz, Wxy, Wxz, Wyz`) is accumulated directly in registers across all 4 unrolled lanes per iteration, supporting full anisotropic stress and NPT barostatting in arbitrary non-orthogonal unit cells.
