# 10. GPU portability

Survey question: **Q7** (how to support NVIDIA and AMD GPUs).

## The concern, in the operator's words

From the original guidelines (architecture record, §1):

> * **Execution Targets:** Dual CPU and GPU (CUDA/HIP) support, built across multiple executable configurations combining hardware backends and numerical precision models.

## The problem in plain words

NVIDIA GPUs are programmed in **CUDA**. AMD GPUs are programmed in **HIP**,
which is deliberately very close to CUDA: most kernels translate almost line by
line, and AMD's `hipify` tools do much of the translation automatically. Intel
GPUs use **SYCL** (through oneAPI). **Portability layers** such as **Kokkos**
(used by LAMMPS) and **SYCL** let one C++ source compile for several kinds of
hardware, including plain CPUs.

The choice touches every GPU kernel, the build system (§14 of the architecture
record), the libraries the code can use (FFTs for PME, BLAS for QM), and how
much each kernel can be tuned for one vendor. It also matters for plugins: a
GPU plugin receives device pointers and a stream from the engine, and both
must come from the same runtime.

| Approach | Sources to maintain | Vendors reached | Vendor-specific tuning |
|----------|--------------------|-----------------|------------------------|
| CUDA + HIP separately | two | NVIDIA, AMD | full, per vendor |
| HIP only | one | AMD natively, NVIDIA through HIP's CUDA backend | mostly AMD-shaped; NVIDIA through `#if` |
| Kokkos | one | NVIDIA, AMD, Intel, CPU | through Kokkos; raw intrinsics harder |
| SYCL | one | Intel natively; NVIDIA, AMD through plugins | through extensions |
| NVIDIA only | one | NVIDIA | full |

## The picture: from kernel source to hardware

```mermaid
flowchart LR
    subgraph src["Kernel source"]
        K["nonbonded kernel"]
    end
    subgraph tool["Compiled by"]
        NV["nvcc"]
        HC["hipcc / clang"]
        KK["Kokkos<br/>(over CUDA, HIP,<br/>SYCL, OpenMP)"]
        SY["SYCL compiler"]
    end
    subgraph hw["Runs on"]
        G1["NVIDIA GPU"]
        G2["AMD GPU"]
        G3["Intel GPU"]
        C["CPU"]
    end
    K --> NV & HC & KK & SY
    NV --> G1
    HC --> G1 & G2
    KK --> G1 & G2 & G3 & C
    SY --> G1 & G2 & G3 & C
    E["Engine:<br/>buffers, streams,<br/>FFT, BLAS"] --> K
    E -->|"device pointer<br/>+ stream"| P["GPU plugin"]
```

The code sketches below are illustrations, simplified to show one idea; they
are not proposed code. In each, a class owns the device memory and the kernel
receives raw pointers, which is where the GPU crossing happens.

## The options

### Q7-A: separate CUDA and HIP code

```cpp
// cuda/nonbonded.cu
__global__ void nonbonded(const float* x, const float* y, const float* z,
                          unsigned long long* fx, int n) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    // ... NVIDIA-tuned loop, warp size 32, __shfl_sync ...
}

// hip/nonbonded.hip  (kept in step by hand or by hipify, then tuned)
__global__ void nonbonded(const float* x, const float* y, const float* z,
                          unsigned long long* fx, int n) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
    // ... AMD-tuned loop, wavefront size 64, __shfl ...
}
```

**Benefits**

- Each vendor gets fully tuned kernels (warp size 32 vs wavefront 64,
  shared-memory sizes, vendor intrinsics).
- Uses each vendor's native libraries (cuFFT/rocFFT, cuBLAS/rocBLAS) without
  wrappers.
- Probably close to how pmemd.cuda gained AMD support (not verified here),
  so existing experience may apply.

**Limitations**

- Two copies of every kernel; a bug fix or new feature must be made twice and
  tested on both.
- The copies drift apart over time unless kept in step by tooling.
- Doubles the GPU part of the test matrix.

### Q7-B: one source in HIP, compiled for both

```cpp
#include <hip/hip_runtime.h>

__global__ void nonbonded(const float* x, const float* y, const float* z,
                          unsigned long long* fx, int n) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i >= n) return;
#if defined(__HIP_PLATFORM_AMD__)
    constexpr int kWarp = 64;
#else
    constexpr int kWarp = 32;     // HIP's NVIDIA backend
#endif
    // ... one loop, small vendor branches ...
}

DeviceBuffer<float> d_x(n);       // wraps hipMalloc / hipFree
hipLaunchKernelGGL(nonbonded, grid, block, 0, stream,
                   d_x.data(), d_y.data(), d_z.data(), d_fx.data(), n);
```

**Benefits**

- One source; HIP on NVIDIA compiles to CUDA underneath, so speed on NVIDIA
  can stay close to native.
- Familiar to anyone who writes CUDA.
- Small vendor differences handled with `#if` in a few places.

**Limitations**

- Depends on AMD's HIP toolchain being installed and maintained on NVIDIA
  systems too, which some clusters do not provide.
- New CUDA features reach HIP late or not at all.
- Plugins written in pure CUDA must still interoperate (streams and pointers
  are compatible on NVIDIA, but the build gets more complicated).

### Q7-C: a portability layer, Kokkos

```cpp
#include <Kokkos_Core.hpp>

void nonbonded(Kokkos::View<const float*> x, Kokkos::View<const float*> y,
               Kokkos::View<const float*> z, Kokkos::View<double*> fx) {
    Kokkos::parallel_for("nonbonded", x.extent(0), KOKKOS_LAMBDA(int i) {
        double fi = 0.0;
        // ... loop over neighbors of i ...
        fx(i) += fi;
    });
}

// Views own their memory; pass raw pointers only to a C plugin:
plugin.eval(handle, x.extent(0), x.data(), y.data(), z.data(), fx.data(),
            stream_of(Kokkos::DefaultExecutionSpace{}));
```

**Benefits**

- One source runs on NVIDIA, AMD, Intel GPUs and on CPUs (OpenMP), including
  the CPU reference build.
- Proven in molecular simulation: LAMMPS's KOKKOS package.
- Views carry their memory space in the type, which catches host/device
  mix-ups at compile time (the goal of `DevicePtr<T>` in §4).

**Limitations**

- Fine-grained tuning (warp shuffles, specific shared-memory layouts) is
  harder; the fastest kernels may still need backend-specific code.
- A large dependency that controls the build, and whose release schedule the
  project follows.
- Plugins must agree on how memory and streams are exposed; Kokkos types
  cannot cross a C interface.
- Fixed-point atomics and determinism (page 9) depend on what Kokkos exposes
  per backend.

### Q7-D: a portability layer, SYCL

```cpp
#include <sycl/sycl.hpp>

void nonbonded(sycl::queue& q, const float* x, const float* y, const float* z,
               double* fx, std::size_t n) {
    q.parallel_for(sycl::range<1>(n), [=](sycl::id<1> i) {
        double fi = 0.0;
        // ... loop over neighbors of i ...
        fx[i] += fi;
    }).wait();
}

// A class owns the USM allocation; the kernel sees the raw pointer.
UsmBuffer<float> d_x(q, n);       // wraps sycl::malloc_device / sycl::free
nonbonded(q, d_x.data(), d_y.data(), d_z.data(), d_fx.data(), n);
```

**Benefits**

- An open standard (Khronos), not tied to one vendor or library.
- The native route to Intel GPUs; NVIDIA and AMD supported through
  implementations such as oneAPI plugins and AdaptiveCpp.
- Standard C++ lambdas; CPUs also supported.

**Limitations**

- Performance and maturity on NVIDIA and AMD depend on the implementation
  used; GROMACS uses SYCL for Intel and AMD, but experience elsewhere is
  mixed (not verified here).
- Fewer molecular-simulation libraries and less community experience than
  CUDA or Kokkos.
- Interoperating with CUDA or HIP plugins (sharing streams and pointers)
  needs backend-specific interop calls.

### Q7-E: NVIDIA only for now

```cpp
// CUDA only; HIP or another layer could be added later.
__global__ void nonbonded(const float* x, const float* y, const float* z,
                          unsigned long long* fx, int n);
```

**Benefits**

- One source, one toolchain, the most mature libraries and profilers.
- Fastest route to a working first milestone.

**Limitations**

- Excludes AMD-based clusters, including several large national systems.
- Adding a second vendor later may mean revisiting every kernel; the design
  should at least keep vendor-specific calls in a few places.

## What else it affects

- [Numerical precision and determinism](09-precision-and-determinism.md):
  64-bit integer atomics and their speed differ between vendors (Q8).
- [Scope and roadmap](12-scope-and-roadmap.md): each backend multiplies the
  executable and test matrix (Q16), and CI needs GPU runners for every vendor
  supported.
- [Plugin interface](02-plugin-interface.md): device pointers and streams passed to
  GPU plugins must come from a runtime the plugin understands.
- [ML library versions](06-ml-library-versions.md): ML runtimes (PyTorch, LibTorch)
  support CUDA and ROCm differently.

## The survey question

- **Q7** How should the code support both NVIDIA and AMD GPUs: separate CUDA
  and HIP code, one source in HIP, a portability layer (Kokkos or SYCL), or
  NVIDIA only for now?
