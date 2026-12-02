# 9. Numerical precision and determinism

> **Draft (2026-12-02), new page format.**
> **Decided (operator, 2026-11-30):**
> - **Q8:** bit-for-bit reproducibility only for a reference build (for
>   example CPU double precision, or fixed point). Fast builds may differ
>   within stated tolerances.
> - **Q9:** precision is per executable for MM. The main program doesn't know
>   the precision details of the plugins. The CPU code uses double precision,
>   and the plugin interface uses double precision.

1. [How precision policies enter the code](#1-how-precision-policies-enter-the-code)
2. [Where types convert](#2-where-types-convert)
3. [What makes the reference build reproducible](#3-what-makes-the-reference-build-reproducible)

Each option has **Benefits**, **Limitations** and **Performance** lists and
each decision ends with a **suggested choice** for discussion. Code samples
are illustrations in modern C++ (C++20).

## Introduction

The original guidelines separate three types by numerical role:
- **storage**: how coordinates and forces are kept between phases;
- **working**: the arithmetic inside a kernel;
- **accumulator**: wide types, such as `double` or 64-bit fixed point, for
  sums of forces, energies and virials.

Build-specific combinations come from compile-time **precision policies**:
CPU `fp64`, or GPU single-precision math with fixed-point accumulation, as in
pmemd.cuda's SPFP. The guidelines also warn against templating the whole code
base. Only low-level kernels and conversion helpers are templated; I/O,
parsers, step orchestration and plugin boundaries are not. Conversion happens
at phase boundaries, not around every kernel.

Floating-point addition is not associative. When thousands of GPU threads add
into one force array in varying order, two identical runs drift apart.
**Fixed-point accumulation** fixes that: each contribution is scaled by a power
of two, rounded to a 64-bit integer, and added with integer atomics. Integer
addition is exact and associative, so the order no longer matters.

The decisions above settle the policy: per executable for MM, double at the
CPU and plugin level, and reproducibility for a reference build. This page is
about how that looks in the code, consistent with pages 0, 2, 7 and 13.

```mermaid
flowchart LR
    ST[("State (double)<br/>xyz, force: page 0")]
    subgraph GPU["GPU MM phase (policy of this executable)"]
        CV1["convert once:<br/>double → working type"]
        K["templated kernels<br/>Math = float or double<br/>Acc = int64 fixed point or double"]
        CV2["convert once:<br/>accumulator → double"]
    end
    PL["plugins<br/>(double at the interface,<br/>own precision inside)"]
    ST --> CV1 --> K --> CV2 --> ST
    ST -->|"double request"| PL -->|"double result"| ST
```

## 1. How precision policies enter the code

### Option A: template everything on the precision

**Benefits**
- Any type can be used anywhere.

**Limitations**
- Every class, including I/O and orchestration, becomes a template. Compile
  times and error messages suffer, and readability is lost, which is exactly
  what the guidelines warn against.

**Performance**
- No advantage over option B: the inner loops are what matter, and they are
  templated either way.

### Option B: a policy struct templates the kernels only

```cpp
struct SPFP {                                    // GPU fast build
    using Math = float;
    using Acc  = std::int64_t;                   // fixed point
    static constexpr double scale = 0x1p40;      // 2^40, a fixed-point scale
};
struct FP64 {                                    // CPU build, reference build
    using Math = double;
    using Acc  = double;
    static constexpr double scale = 1.0;
};

template <class Policy>
void nonbonded_kernel(std::span<const typename Policy::Math> xyz,
                      std::span<typename Policy::Acc> force_acc,
                      const NeighborList& nl);

// Selected once per executable at compile time; the rest of the code is not templated.
using ActivePolicy = AMBER_PRECISION_POLICY;     // set by the build
```

**Benefits**
- Exactly the guideline: templates only where the arithmetic is.
- One executable per policy, as decided (per executable for MM).

**Limitations**
- Each policy is a separate build (the executable matrix, page 10 / Q16).

**Performance**
- Kernels are fully specialized at compile time, with no run-time type
  dispatch in inner loops.

### Option C: a run-time precision switch

**Benefits**
- One executable for all precisions.

**Limitations**
- Every kernel is compiled for every policy and dispatched at run time. The
  binary grows, and the decision "per executable" is contradicted.

**Performance**
- A branch per kernel call; negligible, but no gain.

### Suggested choice: option B

**Why:** it is the decided policy and the guideline in one: templates where
the arithmetic is, plain code everywhere else, one policy per executable.

## 2. Where types convert

**The decision:** where does data change type during a step?

The page-0 state is `double` (Q9: the CPU code is double). A GPU MM phase
converts once on entry and once on exit. Plugins receive `double` at the
interface (Q9) and convert internally to whatever they use: an ML model in
`float32`, a QM code in `double`.

```cpp
// GPU phase boundary: one conversion each way, not one per kernel.
device.upload_converted<ActivePolicy::Math>(state.xyz);      // only when coordinates changed
run_mm_kernels<ActivePolicy>(device);                        // working + accumulator types
device.download_forces_as_double(eval.force);                // Acc → double, += into the slot
```

**Benefits**
- One conversion per phase. Kernels never see mixed types.
- The engine doesn't need to know any plugin's internal precision, which the
  decision requires.

**Limitations**
- Every phase boundary needs a conversion helper (templated, written once).

**Performance**
- With GPU-resident state (page 0), coordinates converted on the device stay
  there. The host copy and its conversion happen only when the host needs
  them.

### Suggested choice: convert at GPU phase boundaries and at the plugin boundary only

**Why:** this is the guideline "convert at phase boundaries, not per kernel",
placed where pages 0 and 2 already put the boundaries.

## 3. What makes the reference build reproducible

**Decided:** the reference build must be bit-for-bit reproducible. Several
design choices on other pages already serve that, and the reference build
adds a few rules:

| Source of run-to-run differences | Rule in the reference build |
|----------------------------------|----------------------------|
| order of floating-point sums inside a kernel | CPU double with a fixed loop order, or fixed-point accumulation on the GPU |
| order in which providers add their forces | fixed: input order (page 7, section 3) |
| order of tasks on shared ranks | fixed: input order (page 5) |
| MPI reductions | fixed reduction order: reduce in rank order, or fixed point |
| threads in CPU kernels | per-thread partial sums, combined in thread order |
| plugins | outside the engine's control: a plugin reports whether it is deterministic (capability, page 2); the reference build warns when one isn't |

```cpp
// MPI sum in a fixed order: gather to the root in rank order, add in rank order.
std::vector<double> parts = gather_to_root(comm, local_energy);   // MPI_Gather
double total = std::accumulate(parts.begin(), parts.end(), 0.0);  // same order every run
MPI_Bcast(&total, 1, MPI_DOUBLE, 0, comm);
```

**Benefits**
- Exact regression tests and exact restarts in the reference build.

**Limitations**
- Some rules (ordered reductions) cost speed, which is why they apply to the
  reference build only.

**Performance**
- Fast builds use unordered reductions and floating-point atomics where they
  are faster, within stated tolerances.

### Suggested choice: the rules above, active in the reference build; fixed-point GPU accumulation in the fast builds as well

**Why:** the ordering rules cost little where pages 5 and 7 already fix the
order, and only the reference build pays for ordered reductions. Fixed-point
accumulation is fast on GPUs and gives reproducible GPU sums too, as
pmemd.cuda shows.

## What else it affects

- [Page 0](00-data-structures.md): the state is `double`.
- [Page 2](02-plugin-interface.md): the interface is `double`; "deterministic"
  is a capability.
- [Page 5](05-mpi-rank-groups.md) and [page 7](07-regions-and-coupling.md):
  fixed task order and fixed accumulation order.
- [Page 10](10-gpu-portability.md): the number of executables (backend ×
  policy).
