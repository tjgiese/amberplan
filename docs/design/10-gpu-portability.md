# 10. GPU portability and the build matrix

> **Draft (2026-12-02), new page format.**
> **Decided (operator, 2026-11-30):**
> - **Q7:** separate CUDA and HIP code (Q7-A).
> - **Q16:** initially just CPU, but there will likely be different code
>   versions for the various CUDA/HIP precision standards.
> - **Q5:** whatever can run on the GPU runs there.

1. [How the engine reaches a backend](#1-how-the-engine-reaches-a-backend)
2. [How much code CUDA and HIP share](#2-how-much-code-cuda-and-hip-share)
3. [The build matrix](#3-the-build-matrix)

Each option has **Benefits**, **Limitations** and **Performance** lists and
each decision ends with a **suggested choice** for discussion. Code samples
are illustrations in modern C++ (C++20).

## Introduction

The engine targets CPUs first, then NVIDIA GPUs (CUDA) and AMD GPUs (HIP).
Portability layers such as Kokkos and SYCL were considered. The decision is
separate CUDA and HIP code, which keeps each backend tuned for its hardware
(warp size 32 on NVIDIA, wavefront size 64 on most AMD GPUs; different
atomics and memory hierarchies) and avoids a third-party layer between the
engine and the hardware.

What that leaves open is the structure around the kernels:
- how the step loop reaches CPU, CUDA or HIP code without knowing which it
  has;
- how much the two GPU backends share;
- which executables get built (backend × precision policy, page 9).

```mermaid
flowchart TB
    LOOP["step loop, orchestration<br/>(plain C++, not templated,<br/>no CUDA/HIP)"]
    IF["Backend interface<br/>(one per executable)"]
    CPU["CpuBackend<br/>FP64"]
    CUDA["CudaBackend<br/>SPFP / DPFP"]
    HIP["HipBackend<br/>SPFP / DPFP"]
    MATH["shared math header<br/>(host/device inline functions:<br/>LJ, Coulomb, B-splines)"]
    LOOP --> IF --> CPU & CUDA & HIP
    MATH -.-> CPU & CUDA & HIP
```

## 1. How the engine reaches a backend

### Option A: preprocessor branches through the code

```cpp
#if defined(AMBER_CUDA)
    cuda_nonbonded<<<grid, block, 0, stream>>>(/* ... */);
#elif defined(AMBER_HIP)
    hipLaunchKernelGGL(hip_nonbonded, grid, block, 0, stream, /* ... */);
#else
    cpu_nonbonded(/* ... */);
#endif
```

**Benefits**
- No abstraction to design.

**Limitations**
- `#if` blocks spread through orchestration code. The step loop becomes hard
  to read and to test without a GPU.

**Performance**
- None either way.

### Option B: a backend interface, one implementation per executable

```cpp
class Backend {                              // orchestration-level interface
public:
    virtual ~Backend() = default;
    virtual void upload_state(const State& s) = 0;              // page 9: converts once
    virtual void mm_forces(const System& sys, Evaluation& eval, bool forces) = 0;
    virtual void integrate(System& sys, double dt) = 0;
    virtual void download_state(State& s) = 0;                  // only when the host needs it
};

std::unique_ptr<Backend> make_backend(const RunPlan& plan);     // CpuBackend, CudaBackend or HipBackend
```

**Benefits**
- The step loop, plugins and I/O never see CUDA or HIP. They're compiled once,
  with an ordinary C++ compiler.
- The CPU backend is the reference implementation, and GPU backends are
  tested against it.

**Limitations**
- The interface must be coarse enough (whole phases, not single kernels) to
  let each backend organize its own kernels and streams.

**Performance**
- One virtual call per phase per step. Kernels inside a backend are direct
  launches with no abstraction.

### Suggested choice: option B, with coarse phase-level calls

**Why:** with separate CUDA and HIP code, something must keep them out of the
orchestration layer. A phase-level interface does that at no measurable cost,
and it matches the guideline that orchestration stays non-templated and
readable.

## 2. How much code CUDA and HIP share

### Option A: nothing; two complete kernel sets

**Benefits**
- Each backend is free to differ everywhere.

**Limitations**
- The physics (LJ, Coulomb, PME B-splines, softcore) is written twice, and a
  bug fixed in one copy can survive in the other.

**Performance**
- Each kernel is tuned for its hardware.

### Option B: shared inline math, separate kernels

```cpp
// amber_math.hpp: included by CPU, CUDA and HIP code alike.
#if defined(__CUDACC__) || defined(__HIPCC__)
#  define AMBER_HD __host__ __device__
#else
#  define AMBER_HD
#endif

template <class Math>
AMBER_HD inline Math lj_force_over_r(Math r2, Math a, Math b) {
    const Math inv2 = Math(1) / r2, inv6 = inv2 * inv2 * inv2;
    return (Math(12) * a * inv6 - Math(6) * b) * inv6 * inv2;   // E = a/r^12 - b/r^6
}
```

The kernels themselves (thread layout, tiling, shared memory, atomics) stay
separate per backend. Only the formulas are shared.

**Benefits**
- The physics is written once and tested once, including on the CPU.
- Hardware-specific organization stays where it belongs, in each backend's
  kernels.

**Limitations**
- The shared header must stay free of anything backend-specific.

**Performance**
- Inline functions compile into the kernels with no call overhead, so the
  sharing costs nothing at run time.

### Suggested choice: option B

**Why:** it keeps the decided separation where it matters for performance
(kernel organization) and removes duplication where it only causes bugs (the
formulas).

## 3. The build matrix

With precision per executable (page 9) and separate backends, each
combination is an executable:

| Executable | Backend | Policy | When |
|------------|---------|--------|------|
| CPU | CpuBackend | FP64 (reference build) | first release |
| CUDA SPFP | CudaBackend | float math, fixed-point accumulation | later |
| CUDA DPFP | CudaBackend | double math, fixed-point accumulation | later |
| HIP SPFP / DPFP | HipBackend | as for CUDA | later |

Plugins are not part of the matrix: they're loaded at run time and keep their
own precision (page 9). ML stacks that conflict use workers (page 6), not
extra engine builds.

**Suggested choice:** the CPU build first, then GPU builds by policy, as
decided. CI runs every built executable against the CPU reference within
stated tolerances (page 9).

## What else it affects

- [Page 0](00-data-structures.md): GPU buffers have their own layout;
  conversion at upload and download.
- [Page 7](07-regions-and-coupling.md): per-provider device placement.
- [Page 9](09-precision-and-determinism.md): precision policies; the CPU
  reference build.
- [Page 12](12-scope-and-roadmap.md): the CPU-first milestone.
