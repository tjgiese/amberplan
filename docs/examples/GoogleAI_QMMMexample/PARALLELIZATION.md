# Parallelization Architecture: Triclinic Domain Decomposition, Staged MPI Sweeps, and Distributed 3D FFTs

This document details the MPI communication and parallel decomposition algorithms used across `triclinic_mpi_domain.hpp`, `qmmm_mpi_driver.hpp`, `esp_prolate_solver_pot.hpp`, `pme_bspline_solver.hpp`, and `qmmm_dynamic_charges.hpp`.

---

## 1. 3D Fractional Spatial Decomposition

Standard spatial decomposition assigns each MPI rank a rectangular subdomain in Cartesian space. For non-orthogonal (triclinic) unit cells defined by lattice vectors $\mathbf{H} = [\mathbf{a}, \mathbf{b}, \mathbf{c}]$, rectangular Cartesian subdomains cannot tile a sheared parallelepiped without ragged stair-stepped boundaries.

### Mapping to the Fractional Unit Cube $[0, 1)^3$
Both `TriclinicMPIDomain` and `TriclinicQMMMDomain` map every Cartesian coordinate $\mathbf{r}$ into fractional (reduced) coordinates:

$$\mathbf{s} = \mathbf{H}^{-1}\mathbf{r} \in [0, 1)^3$$

In fractional space, **every triclinic unit cell becomes an exact unit cube**. Using `MPI_Dims_create` and `MPI_Cart_create` (with periodic topology enabled along all three axes), the $P$ MPI ranks are arranged into a 3D Cartesian process grid $P_x \times P_y \times P_z = P$. Each rank $(c_x, c_y, c_z)$ owns a strictly axis-aligned brick in fractional space:

$$\Omega_{\text{rank}} = \left[\frac{c_x}{P_x}, \frac{c_x + 1}{P_x}\right) \times \left[\frac{c_y}{P_y}, \frac{c_y + 1}{P_y}\right) \times \left[\frac{c_z}{P_z}, \frac{c_z + 1}{P_z}\right)$$

### Exact Triclinic Halo Width
A sphere of Cartesian interaction cutoff $r_{\text{list}} = r_{\text{cut}} + r_{\text{skin}}$ maps to a tilted ellipsoid in fractional space. The perpendicular distance between opposite parallel faces of the unit cell along fractional axis $\alpha \in \{x, y, z\}$ is $d_\alpha^\perp = \|\mathbf{H}^{-\mathsf{T}}\hat{\mathbf{e}}_\alpha\|^{-1}$. Therefore, the exact fractional halo thickness $\Delta s_\alpha$ required to guarantee that every atom within Cartesian distance $r_{\text{list}}$ of a subdomain face is imported is:

$$\Delta s_\alpha = r_{\text{list}} \|\mathbf{H}^{-\mathsf{T}}\hat{\mathbf{e}}_\alpha\| = r_{\text{list}} \sqrt{(H^{-1}_{\alpha 0})^2 + (H^{-1}_{\alpha 1})^2 + (H^{-1}_{\alpha 2})^2}$$

---

## 2. Plimpton 6-Way Staged MPI Communication

Rather than posting 26 point-to-point MPI messages per rank (6 faces, 12 edges, and 8 corners), all atom migration, ghost building, coordinate updates, and reverse force reductions execute as **three sequential 1D sweeps** ($\pm s_x$, then $\pm s_y$, then $\pm s_z$).

### Why 6 Messages Replace 26
During Sweep 0 ($\pm s_x$), ranks exchange face atoms along $x$. During Sweep 1 ($\pm s_y$), ranks inspect **both** their own local atoms *and* the ghost atoms just received during Sweep 0—automatically forwarding edge atoms along $y$. During Sweep 2 ($\pm s_z$), ranks inspect local atoms plus all ghosts from Sweeps 0 and 1—automatically forwarding corner atoms along $z$.

```
Sweep 0 (±sx):  [Rank] <---> [±X Neighbors]   (Imports X-face ghosts)
Sweep 1 (±sy):  [Rank] <---> [±Y Neighbors]   (Imports Y-face + XY-edge ghosts)
Sweep 2 (±sz):  [Rank] <---> [±Z Neighbors]   (Imports Z-face + XZ/YZ-edge + XYZ-corner ghosts)
```

### Multi-Hop Support for Thin or Highly Skewed Subdomains
When running at high rank counts or with severely sheared cell matrices $\mathbf{H}$, the fractional halo width $\Delta s_\alpha$ can exceed a single subdomain's thickness $L_{s,\alpha} = 1 / P_\alpha$. Both domain drivers compute:

$$N_{\text{hops},\alpha} = \max\left(1, \left\lceil \frac{\Delta s_\alpha}{L_{s,\alpha}} \right\rceil\right)$$

and iterate the $\pm \alpha$ exchange $N_{\text{hops},\alpha}$ times, tracking cumulative fractional periodic shifts $\mathbf{n} \in \mathbb{Z}^3$ so ghost coordinates $\mathbf{r}_{\text{ghost}} = \mathbf{H}(\mathbf{s}_{\text{local}} + \mathbf{n})$ remain exact across multiple periodic wraps.

### Four Staged Communication Operations

| Method | When Called | Payload | Direction |
| :--- | :--- | :--- | :--- |
| **`migrate_atoms`** | Rebuild steps (after integration) | Full atom state (`pos`, `vel`, `charge`, `type`, `region`, `global_id`) | Local atoms outside $\Omega_{\text{rank}}$ $\to$ owning rank |
| **`build_ghosts`** | Rebuild steps (after migration) | Atom state + periodic shift $\mathbf{n}$ | Local + prior-sweep ghosts within $\Delta s_\alpha$ $\to$ neighbor ranks (records `send_lists_` & `recv_counts_`) |
| **`forward_ghost_positions`** | Non-rebuild steps (every step) | Cartesian `Vec3` positions only (`24 bytes/atom`) | Replays cached `send_lists_` in forward order ($x \to y \to z$) |
| **`reverse_ghost_forces`** | Every step (after force evaluation) | Cartesian `Vec3` force vectors (`24 bytes/atom`) | Replays cached `send_lists_` in **reverse order** ($z \to y \to x$), summing ghost forces back onto owning local atoms |

---

## 3. Deterministic Half-Shell Ownership Across MPI Boundaries

When Newton's 3rd law (`newton on`) is enabled, each interacting pair $(i, j)$ spanning an MPI subdomain boundary must be evaluated by **exactly one** MPI rank—otherwise the pair force is either double-counted or missed entirely.

Because ghost atom $j$ on Rank A is a periodic image of a local atom $j'$ on Rank B, their Cartesian coordinates satisfy $\mathbf{r}_j \neq \mathbf{r}_{j'}$ even if `global_id[i] == global_id[j]` (a small box interacting with its own periodic image). Both neighbor list builders resolve boundary pairs using a **strict lexicographical Cartesian tie-breaker** (`strict_coordinate_less`):

$$\text{accept}(i_{\text{local}}, j_{\text{ghost}}) \iff (z_i, y_i, x_i, \text{id}_i) <_{\text{lex}} (z_j, y_j, x_j, \text{id}_j)$$

Because the vector displacement flips sign on the neighboring rank ($\mathbf{r}_{j'} - \mathbf{r}_{i'} = -(\mathbf{r}_j - \mathbf{r}_i)$), the predicate evaluates to `true` on one rank and `false` on the other with mathematical certainty.

---

## 4. Distributed 3D Mesh Spreading & Pencil/Slab FFT (`ESPProlateSolver` & `PMEBSplineSolver`)

Long-range reciprocal electrostatics requires spreading particle charges onto a global $N_x \times N_y \times N_z$ grid, executing a forward 3D FFT, applying the triclinic Green's function $\hat{G}(\mathbf{k})$, executing an inverse 3D FFT, and interpolating forces and potentials back to atoms.

### Step A: Local Grid Patch + 6-Way Halo Exchange
Each MPI rank owns the sub-grid $[g_{x,0}, g_{x,1}) \times [g_{y,0}, g_{y,1}) \times [g_{z,0}, g_{z,1})$ aligned with its fractional subdomain $\Omega_{\text{rank}}$, padded on all sides by a ghost apron of width $H_{\text{pad}} = \lceil P/2 \rceil + 1$ grid points (where $P$ is the PSWF or B-spline support order).

1. **Local Spreading:** Each rank spreads its local charges onto its padded local grid patch without locks or atomics.
2. **6-Way Grid Halo Reduction (Forward):** A 6-way MPI sweep along $\pm x, \pm y, \pm z$ sends the overlapping ghost apron slabs to adjacent ranks and adds them into their owned grid interiors.
3. **3D FFT + Convolution:** Performed across `MPI_COMM_WORLD`.
4. **6-Way Grid Halo Broadcast (Inverse):** Before interpolating forces/potentials back to local atoms near subdomain faces, a reverse 6-way MPI sweep populates the $H_{\text{pad}}$ ghost apron around each rank's potential grid $\Phi_{\text{grid}}$.

### Step B: Distributed 3D FFT via `MPI_Alltoallv` Slab Transposes & `FFTW3`
To execute a global $N_x \times N_y \times N_z$ complex DFT without external parallel FFT dependencies, both solvers decompose the transform into local 1D `fftw_plan_many_dft` calls interleaved with two collective `MPI_Alltoallv` transposes:

```
1. Z-Slab Layout (ranks partition Nz):
   └── Local 2D FFT along X and Y (fftw_plan_many_dft along X, then Y)
2. MPI_Alltoallv Transpose (Z-slabs -> Y-slabs, ranks partition Ny):
   └── Local 1D FFT along Z (fftw_plan_many_dft along Z)
3. Reciprocal-Space Convolution (in Y-slab layout):
   └── Multiply by triclinic Green's function G_hat(kx, ky, kz),
       accumulate E_rec, Phi_hat, and 6-component reciprocal virial W_rec
4. Inverse 1D FFT along Z -> MPI_Alltoallv Transpose (Y-slabs -> Z-slabs)
   └── Inverse 2D FFT along Y and X -> Grid potential Phi(gx, gy, gz)
```

Because `MPI_Alltoallv` handles arbitrary remainder rows when $N_y$ or $N_z$ is not divisible by $P$, the solver works for any grid dimension and any MPI communicator size.

---

## 5. Sub-Communicator QM Engine Execution (`DynamicQMMMInterface`)

In polarizable QM/MM simulations, the MM domain decomposition scales across hundreds of CPU cores, whereas the QM SCF calculation (DFT/HF/semi-empirical) typically runs on a single node or GPU group (`max_qm_ranks`).

`DynamicQMMMInterface` isolates the two parallel regimes via `MPI_Comm_split`:

1. **Gather Distributed QM & MM Embedding Sites:**
   * All MM ranks holding QM atoms pack their local QM coordinates and IDs; `MPI_Allgatherv` assembles the complete, global-ID-sorted QM geometry on every rank.
   * Each rank scans its local MM atoms and deduplicated ghost MM atoms within $r_{\text{elec}}$ of the QM region, unwraps periodic images into the QM centroid's continuous frame, and `MPI_Allgatherv` gathers the candidate embedding charges.
   * Ranks deduplicate overlapping ghost MM charges by `(global_id, image_shift)` so every external point charge appears exactly once.
2. **Execute QM Solver on `qm_comm_`:**
   * Only ranks with `rank < max_qm_ranks` enter `external_qm_engine_evaluate_polarized_cp(...)` using the dedicated `qm_comm_` communicator; remaining MM ranks bypass the QM library call completely.
3. **Broadcast Polarized Charges & Scatter Forces:**
   * Rank 0 broadcasts the converged SCF charges $\mathbf{q}^{\text{QM}}$, coupled-perturbed charge derivatives $\partial \mathbf{q}^{\text{QM}} / \partial \mathbf{R}$, QM forces, and MM embedding forces to `MPI_COMM_WORLD`.
   * Every rank updates `sys.charge[i]` on both local and ghost QM atoms **before** `ESPProlateSolver` spreads charges onto the 3D FFT grid, ensuring full self-consistency between the QM multipole polarization and the periodic MM electrostatic mesh.
