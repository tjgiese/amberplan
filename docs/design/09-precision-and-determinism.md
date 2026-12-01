# 9. Numerical precision and determinism

Survey questions: **Q8** (bit-for-bit reproducibility), **Q9** (precision per
build or per region).

## The concern, in the operator's words

The original guidelines on precision (architecture record, §6):

> * **Separate Types by Numerical Role:** Distinguish between:
>   * **Storage type** (`CoordT`, `ForceT`): e.g., `double`, `float`, or scaled fixed-point integers (`int64_t`).
>   * **Working/math type** (`MathT`): intermediate calculations inside kernels.
>   * **Accumulator type** (`AccT`): wide types (such as `double` or `int64_t`) for summing forces, energies, and virials to avoid overflow and precision loss.
> * **Compile-Time Precision Policies:** Drive build-specific precision combinations (e.g., CPU `fp64` vs. GPU fixed-point with `double` accumulate) via precision-policy structs/traits selected per executable.
> * **Do Not Over-Template the Codebase:**
>   * Template **only** low-level numerical kernels and reusable array-conversion helpers.
>   * Keep I/O, parsers, step orchestration, and plugin boundaries **non-templated** to protect compile times and readability.
> * **Convert at Phase Boundaries, Not Per Kernel:** Avoid wrapping every individual kernel in type-conversion boilerplate. Convert `double` state into precision-specific working buffers once at the start of a compute phase, run all kernels in that phase natively, and accumulate results back to `double` at phase exit.

## The problem in plain words

Two related questions:

1. **Determinism.** Floating-point addition is not associative: (a + b) + c
   can differ from a + (b + c) in the last bits. On a GPU, thousands of
   threads add their contributions to the same force array in whatever order
   they finish, and that order changes from run to run. Two identical runs
   then drift apart after a few thousand steps. The physics is the same (the
   trajectories are equally valid), but debugging, regression tests and
   exact restarts become harder.

2. **Precision per region.** The draft chooses precision per executable, as
   pmemd.cuda does with its precision models (SPFP: single-precision math with
   fixed-point accumulation; DPFP: double-precision math with fixed-point
   accumulation). In a composite system the regions want different things:
   ML potentials usually run in single precision (`float32`), QM SCF needs
   double precision, and MM may use fixed point.

**Fixed-point accumulation** is the usual answer to the first question.
Each force contribution is multiplied by a large power of two, rounded to a
64-bit integer, and added with an integer atomic add. Integer addition is
exact and associative, so the order of additions no longer matters and the
result is bit-identical every run. pmemd.cuda does this. Whether and where
GROMACS uses fixed-point reductions is listed in the architecture record's
prior-art section but is not verified here.

Terms used below:

| Term | Meaning |
|------|---------|
| storage type | how a quantity is kept in memory between phases |
| working type | the type used for arithmetic inside a kernel |
| accumulator type | the type sums are collected in |
| precision policy | a small struct naming these three types for one build or region |
| reduction | any sum over many contributions (forces, energy, virial) |

## The picture: where types change during one step

```mermaid
flowchart LR
    S[("State<br/>double")]
    subgraph mm["MM region"]
        W1["working buffers<br/>float"]
        K1["kernels<br/>(float math)"]
        A1[("accumulators<br/>int64 fixed point")]
    end
    subgraph ml["ML region"]
        W2["float32<br/>tensors"]
    end
    subgraph qm["QM region"]
        W3["double<br/>SCF"]
    end
    F[("Total forces<br/>double")]
    S -->|"convert once"| W1 --> K1 -->|"atomic +="| A1
    S -->|"convert once"| W2
    S --> W3
    A1 -->|"convert at<br/>phase exit"| F
    W2 -->|"convert"| F
    W3 --> F
```

Conversions happen at the edges of each phase (the draft's rule), and with
per-region precision, the edges of each region. The order in which the
regions' results are added into the total also matters for determinism.

The code sketches below are illustrations, simplified to show one idea; they
are not proposed code.

## Determinism (Q8)

What fixed-point accumulation looks like in a kernel:

```cpp
constexpr double kForceScale = 1099511627776.0;   // 2^40 (illustrative)

__device__ void add_force(unsigned long long* f_fixed, int i, float fx) {
    long long v = __float2ll_rn(fx * kForceScale); // round to integer
    atomicAdd(&f_fixed[i], static_cast<unsigned long long>(v));  // exact, any order
}

// Host side: a class owns the device buffer; the kernel gets a raw pointer.
DeviceBuffer<unsigned long long> d_fx(n_atoms);
nonbonded_kernel<<<grid, block, 0, stream>>>(d_x.data(), d_fx.data(), n_atoms);
```

### Q8-A: determinism is a goal for every build

```cpp
// Every reduction must be order-independent or in a fixed order.
static_assert(Policy::deterministic, "all policies must be deterministic");
total_force = sum_in_fixed_order({mm.forces, qm.forces, ml.forces});
```

**Benefits**

- Identical input, build and hardware give identical results: bugs can be
  reproduced exactly, and regression tests can compare bit for bit.
- Exact checkpoint and restart become possible (§15 of the architecture
  record).
- pmemd.cuda users already expect this.

**Limitations**

- Every reduction in every kernel, plugin and library must obey it. External
  QM and ML codes (cuBLAS, PyTorch) are often not deterministic by default,
  and making them so can cost speed or be impossible.
- Fixed point needs a chosen scale: too small loses precision, too large
  overflows for large forces.
- MPI reductions must happen in a fixed order, which constrains scheduling
  (Q27, [page 5](05-mpi-rank-groups.md)).

### Q8-B: determinism for a reference build only

```cpp
struct ReferencePolicy { using Coord = double; using Math = double;
                         using Acc = double; static constexpr bool deterministic = true; };
struct FastPolicy      { using Coord = float;  using Math = float;
                         using Acc = double; static constexpr bool deterministic = false; };

// Tests run the reference build; production may use the fast one.
EXPECT_NEAR(fast.energy, reference.energy, tolerance_for<FastPolicy>());
```

**Benefits**

- A trustworthy oracle exists (the CPU `float64` reference of §13), while
  fast builds are free to use non-deterministic atomics or libraries.
- Plugins that cannot be made deterministic still work in fast builds.

**Limitations**

- A bug that appears only in the fast build cannot be reproduced exactly.
- Two builds to keep in agreement, with tolerances that must be justified.

### Q8-C: determinism is a non-goal

```cpp
// Floating-point atomics; results agree within tolerances only.
atomicAdd(&fx[i], contribution);   // float or double, order varies
```

**Benefits**

- Simplest kernels and the most freedom to use fast libraries and
  asynchronous scheduling.
- No fixed-point scale to choose or overflow to guard against.

**Limitations**

- Two identical runs diverge after some steps; debugging relies on
  statistics, not exact comparison.
- Tests must use tolerances everywhere, and choosing them well is hard.
- Exact restart is not possible.

## Precision per build or per region (Q9)

### Q9-A: per executable, for all regions

```cpp
// Chosen at compile time; one policy for the whole program.
#if defined(AMBER_SPFP)
using Policy = SpfpPolicy;   // float math, int64 accumulate
#else
using Policy = DpfpPolicy;   // double math, int64 accumulate
#endif

template <class P> void nonbonded(const typename P::Coord* x, typename P::Acc* f, std::size_t n);
nonbonded<Policy>(state.x.data(), forces.data(), state.x.size());
```

**Benefits**

- Simple, and matches the draft and pmemd.cuda.
- No conversions between regions; each kernel is compiled once per build.

**Limitations**

- An ML model wants `float32` and a QM SCF wants `float64` in the same run;
  a single policy fits one of them badly, or the plugin converts internally
  anyway.

### Q9-B: per region, chosen at setup

```cpp
enum class Precision { F32, F64, Fixed64 };

struct Region {
    std::vector<int> atoms;
    Precision        precision = Precision::F64;   // from the input
};

// Dispatch once per region per step (coarse runtime dispatch, §7):
switch (r.precision) {
    case Precision::F32:     run_region<F32Policy>(r, s, f);   break;
    case Precision::F64:     run_region<F64Policy>(r, s, f);   break;
    case Precision::Fixed64: run_region<FixedPolicy>(r, s, f); break;
}
```

**Benefits**

- Each region runs in the precision its model needs.
- The draft's "convert at phase boundaries" rule applies naturally: a region
  is a phase.

**Limitations**

- Every templated kernel is compiled for every policy that a region might
  use, which grows build time and the test matrix (Q16, page 12).
- Conversions at every region boundary, every step.
- Determinism (Q8) must hold across the mix.

### Q9-C: per executable for MM, per region for QM and ML

```cpp
using MmPolicy = SpfpPolicy;                 // fixed by the build
// QM and ML regions declare their own precision; they are plugins anyway.
qm.precision = Precision::F64;
ml.precision = Precision::F32;
```

**Benefits**

- The many MM kernels are compiled once per build, as today.
- QM and ML regions, usually plugins with their own internal types, choose
  what suits them.

**Limitations**

- Still a conversion at each QM/ML boundary.
- An MM region inside a composite (for example a polarizable or ONIOM inner
  MM region) cannot choose differently from the main MM region.

## What else it affects

- [Regions and how they couple](07-regions-and-coupling.md): the region is
  where a per-region precision would live; the order of the final force sum
  across regions (Q5).
- [GPU portability](10-gpu-portability.md): 64-bit integer atomics and their
  speed differ between vendors and portability layers (Q7).
- [Scope and roadmap](12-scope-and-roadmap.md): the executable matrix (Q16)
  and the first milestone's acceptance test (Q17).
- [MPI rank groups](05-mpi-rank-groups.md): the order of MPI reductions.

## The survey questions

- **Q8** Should identical runs give bit-identical results: always, only for a
  reference build, or not at all (agreement within stated tolerances)?
- **Q9** Should precision be chosen per executable, per region, or per
  executable for MM and per region for QM and ML?
