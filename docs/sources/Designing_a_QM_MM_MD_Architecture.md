# **Designing a QM/MM MD Architecture**

[https\://gemini.google.com/app/d959e704a07a8e39](https://gemini.google.com/app/d959e704a07a8e39)

*User prompt: I want to use claude to help program a c++ program. However, for most things, I'd want CPU and GPU versions of the code. This will be a molecular dynamics code that supports QM/MM. How should I organize the data structures? I would normally create c++ classes that have many data members, but perhaps things should be organized more simply? Because, if the gpu-mode is used, then there would need to be communication between them. Should the functions accept c++ containers, like std::vector, or \-- if the function doesn't create or destroy memory \-- then write the function with c-style arguments (integer array size and raw pointer to the data)? How do "plug-ins" work? For example, we might want to write some GPL QM sofftware that can be distributed separately and "inserted" into the proprietary package.*

Response: For a **QM/MM molecular dynamics (MD)** engine targeting both CPU and GPU, shifting away from "heavy object-oriented" classes (like an Atom class with dozens of fields) toward **data-oriented design** and a **C-ABI plugin boundary** will save you massive headaches in performance, memory transfers, and licensing.

### **1\. Data Layout: SoA Over AoS for CPU & GPU**

In MD, hot loops (forces, neighbor lists, integration, electrostatic embedding) touch one or two properties across thousands or millions of atoms rather than all fields of one atom at once.

> * **Structure of Arrays (SoA) instead of Array of Structures (AoS):** Store std::vector\<double\> x, y, z, vx, vy, vz, fx, fy, fz, q (or flat arrays) rather than std::vector\<Atom\>. On GPUs, SoA enables **coalesced memory access** across warps/wavefronts; on CPUs, it improves SIMD vectorization and cache-line utilization.  
> * **Keep heavy C++ classes at the orchestration level:** Use classes for Simulation, Integrator, ForceField, or QMMMPartition that *own* buffers and manage lifecycle, while inner computational kernels operate on plain arrays/views.  
> * **Separate MM and QM/region indexing:** Maintain atom index arrays or masks/lists for QM atoms, active/boundary MM atoms, and link atoms so QM/MM electrostatic/bonded embedding doesn't require copying the entire system or branching heavily on every atom.  
> * **Performance-portability frameworks (optional):** Libraries like **Kokkos** or **RAJA** let you write one kernel style and map memory spaces/layouts to CPU threads or CUDA/HIP GPUs, though raw arrays or thin span/view wrappers work well if you want minimal external dependencies.

### **2\. Function Signatures: std::vector vs. Count \+ Pointer (or Span)**

Your instinct about functions that *do not* allocate or resize memory is spot-on:

> * **Prefer (size\_t n, const double\* ...) or (int n, double\* ...) for compute kernels:**  
  * A kernel that reads coordinates and accumulates forces doesn't need std::vector. Accepting a count and raw pointers (or a non-owning view like std::span inside C++-only code) decouples the math from container types and works cleanly with device pointers, sub-arrays, or memory pools.  
  * Be explicit about **force accumulation vs. overwrite** (+= vs. \=), because QM/MM typically adds QM/MM interaction forces on top of MM forces.  
> * **Use std::vector (or owning buffer types) at higher management layers:** Resizing particle lists, parsing topologies, or building initial state belongs in setup/host code, not inside tight inner loops.  
> * **Watch CPU vs. GPU pointer spaces:** A raw double\* on the host cannot be dereferenced directly inside a CUDA/HIP kernel unless it's a device pointer or unified/managed memory. Keep host-side and device-side buffers clearly separated or tracked by an execution/memory context so you don't accidentally pass a host pointer to a GPU kernel (or vice versa) and silently transfer or crash.

### **3\. Plugins, GPL QM Code, and Proprietary MD Code**

#### **How a C++ Plugin Architecture Works**

Because C++ name mangling, std::vector/std::string layouts, vtables, and exception ABIs are **not guaranteed compatible** across compilers, compiler versions, or standard library builds:

> 1. **Define a pure C (extern "C") ABI header:** Pass plain C structs (PODs), primitive types, counts, and raw pointers (e.g., qm\_compute\_energy\_and\_forces(qm\_handle\_t ctx, int n\_qm, const double\* qm\_xyz, const int\* qm\_z, int n\_mm, const double\* mm\_xyz, const double\* mm\_q, double\* out\_energy, double\* out\_qm\_forces, double\* out\_mm\_forces)). Avoid std::vector, std::string, or polymorphic C++ classes across the shared-library boundary.  
> 2. **Use an opaque handle (void\* or typed pointer struct):** The plugin allocates its internal C++ state behind an opaque pointer created by a qm\_create(...) function and freed by qm\_destroy(...).  
> 3. **Load dynamically at runtime:** The host loads .so / .dylib / .dll via dlopen \+ dlsym (POSIX) or LoadLibrary \+ GetProcAddress (Windows) rather than linking against the plugin at compile/link time.  
> 4. **Clarify memory & GPU ownership:** Specify in the ABI contract who allocates output buffers, what units (Bohr vs. Ångström, Hartree vs. kcal/mol) are used, and whether pointers are host pointers or device pointers (if the plugin runs on GPU, either pass device pointers under an agreed GPU runtime/stream convention or have the plugin manage its own GPU buffers and transfer only the needed arrays).

#### **Licensing Note (GPL vs. Proprietary)**

> * This is a **technical** question, not legal advice—consult a software/IP attorney before distributing commercial software.  
> * In general, **linking** GPL code statically or dynamically into a proprietary binary creates major copyleft obligations under the GNU GPL.  
> * Many projects use **runtime plugin loading (dlopen)** with a clean C interface, **separate processes/IPC**, or **permissively licensed** interfaces/libraries (like MIT/BSD/LGPL), though legal interpretations of dynamic linking vs. separate executables/plugins with GPL code can be nuanced—so have legal review your exact distribution and integration model.

### **Working with Claude on This Codebase**

When prompting Claude to write or refactor code for this architecture:

> * Ask for **SoA data layouts** and **plain pointer \+ count kernel signatures** with explicit units and ownership rules.  
> * Specify the **target execution space** (CPU/OpenMP vs. CUDA/HIP) for every function so it doesn't mix host and device assumptions.  
> * Keep the **C ABI boundary (extern "C")** in its own small header file so Claude doesn't accidentally leak std::vector or C++ exceptions across plugin boundaries.

**Sources**

> 1. [LAMMPS-KOKKOS: Performance Portable Molecular Dynamics](https://arxiv.org/html/2508.13523v1)  
> 2. [Using Kokkos to implement a molecular dynamics simulation](https://mediatum.ub.tum.de/doc/1601718/ua0croo4ppstzlxf5hcp2imen.pdf)  
> 3. [Designing a plugin based application, ABI questions. : r/cpp\_questions](https://www.reddit.com/r/cpp_questions/comments/1jue5u8/designing_a_plugin_based_application_abi_questions/)

---

*User prompt: How would I control precision. Presumably there could be different executables built for various floating point or fixed precision models in combination with CPU and GPU. For example, perhaps CPU has double precision and GPU has a special fixed precision model (more limited but faster than single precision) with double precision accumulate.*

Response: Controlling precision across multiple build configurations—such as double on CPU alongside mixed-precision or fixed-point accumulation on GPU (similar in spirit to fixed-point force accumulation models used in GPU MD engines like AMBER or mixed-precision storage/compute patterns)—works best when precision is treated as a **compile-time policy/type trait** inside kernels, while **storage, accumulation, and conversions** are explicit rather than left to implicit casts.

### **1\. Separate Storage, Compute, and Accumulation Types**

In mixed-precision or custom fixed-point MD, using one single type for everything usually causes either overflow or accuracy loss. Instead, split types by role:

> * **Storage type (CoordT, ForceT):** What sits in arrays in RAM or VRAM (e.g., double, float, or a packed/scaled fixed-point integer like int64\_t for *Qm*.*f*​ fixed-point representation).  
> * **Working/math type (MathT):** What intermediate distances, potentials, or splines use inside a kernel (often float or double depending on stability sensitivity).  
> * **Accumulator type (AccT):** What sums forces, energies, or virials across many neighbors or threads—often double or a wide fixed-point integer (int64\_t) even when storage or intermediate math is narrower, because scalar sums (energy/virial) and force reductions can otherwise lose precision or overflow as system size grows.  
> * **Sensitive sub-steps:** Keep steps that subtract nearly equal numbers or enforce tight constraints (such as SHAKE/RATTLE or energy/momentum checks) in higher precision (double) when needed.

### **2\. Controlling Precision Across Different Executables**

Building distinct binaries (e.g., md\_cpu\_fp64, md\_gpu\_fp32\_acc64, md\_gpu\_fixed\_acc64) avoids runtime branching inside inner loops and lets the compiler/GPU toolchain optimize each precision model cleanly:

> * **Precision policy structs / traits:** Define a precision-policy struct per build configuration (via CMake options or a generated/selected config header) that bundles types and conversion/scaling rules:  
  * CoordType, ForceType, EnergyAccType  
  * Fixed-point scale factors or fractional bit counts (e.g., scale factor *S*\=2*f*) when using fixed-point representation, kept alongside the data or policy rather than hard-coded in scattered files.  
> * **Templated kernels over the policy or types:** Write core math functions as templates parameterized by the precision policy (or storage/accumulator types), so each executable instantiates only the precision combination it needs.  
> * **Avoid std::vector in the precision/kernel layer:** Keep std::vector in host-side setup/I/O if convenient, while kernels and device buffers use typed pointers (CoordType\*, AccType\*) or lightweight view types so buffer element types match the executable's precision policy.

### **3\. Handling Fixed-Point \+ Double Accumulate on GPU**

If your GPU path uses a custom fixed-point format with a double (or wide integer) accumulator:

> * **Define exact scaling and range bounds up front:** A fixed-point format trades dynamic range for fixed resolution. Document the maximum coordinate/force magnitude allowed before saturation or wraparound, and enforce unit conversions (e.g., Ångström vs. Bohr, kcal/mol vs. Hartree) at boundaries.  
> * **Keep conversions explicit at kernel entry and exit:** Convert inputs to the working math type, accumulate into the accumulator type (using atomic operations carefully on GPU—note that native atomicAdd support and performance vary by type and architecture, so fixed-point int64\_t or double atomics/reductions should be benchmarked on your target GPUs), and convert back to storage/output types when finishing a stage.  
> * **Keep the plugin C ABI precision-explicit:** If a plugin crosses a shared-library boundary, either fix the ABI units and pointer types (for example, double\* for exchange/forces/energy while letting the plugin use whatever internal precision it wants) or pass explicit format/scale metadata in a C struct so two separately built components never misinterpret a raw buffer's bit layout.

When prompting Claude to generate this structure, specify the exact **storage type, working type, accumulator type, fixed-point scaling convention, and target backend (CPU vs. GPU)** for each function so it doesn't silently collapse everything to double or float.

**Sources**

> 1. [Routine Microsecond Molecular Dynamics Simulations with AMBER](https://pubs.acs.org/jctcce/article/9/9/3878/794160/Routine-Microsecond-Molecular-Dynamics-Simulations)

---

*User prompt: But would every function and class need to be templated to support all the various datatypes?*

Response: No—templating everything is a common trap in C++ scientific codes because it inflates compile times, bloats binaries, makes debugging harder, and makes Claude generate overly tangled generic code. Only **precision-sensitive compute kernels and type-aware buffer wrappers** need templates; the rest of the program can use fixed types, type erasure, or runtime/ABI boundaries.

### **1\. What Actually Needs Templates vs. What Doesn't**

| Layer / Component | Template It? | Why |
| :---- | :---- | :---- |
| **Inner force, neighbor, and constraint kernels** | **Yes** (or build-selected policy) | Directly depend on storage, math, and accumulator types (CoordT, MathT, AccT) and fixed-point scaling. |
| **Typed device/host buffer views** | **Sometimes** (lightweight) | A thin pointer/span wrapper avoids passing 12 raw pointers while staying zero-overhead. |
| **Simulation driver, I/O, topology parsers, logging** | **No** | Reads files, parses parameters, schedules steps—rarely bottlenecked by precision types. |
| **QM/MM plugin C ABI boundary** | **No** | Must use concrete C types (double, int64\_t, int) so separate builds/languages share a stable layout. |
| **High-level step scheduler / orchestrator** | **Usually no** | Can hold a single precision configuration or interface for the active executable. |

### **2\. Three Ways to Avoid Templating Everything**

> * **Pick the precision model per executable (simplest):** If each built binary targets one precision model (for example, md\_cpu\_fp64 or md\_gpu\_fixed\_acc64), you don't even need runtime switching between precision models inside one binary. A single selected policy alias or header defines the active types for that build, and only low-level kernels need to be generic over the policy.  
> * **Convert at boundaries instead of propagating types everywhere:** Keep file parsers, topology builders, neighbor-list setup, and plugin exchange in a canonical representation (often double on host/ABI), and convert into the kernel's storage/fixed-point format right before or at kernel entry.  
> * **Use explicit instantiation when you have a small fixed set of types:** If a few functions are templated (say for float, double, and a fixed-point type), explicitly instantiate them in .cpp/.cu files rather than dumping every template body into headers. That keeps compile times manageable and catches type errors in one place.

### **3\. Practical Rule for Working with Claude**

Tell Claude explicitly: **"Only template the low-level numerical kernels and precision policy; keep orchestration, I/O, and plugin interfaces non-templated."** Without that constraint, Claude will often over-template classes that never touch floating-point or fixed-point math.

---

*User prompt: But would there need to be a template function layer around the templated functions? If the main code is double precision and only the low-level functions were some other datatype, then would need some form of conversion layer that could cast the types of the input and output arguments (potentially many large arrays)*

Response: You hit on a real trade-off: if the main state lives in double while a low-level kernel expects float or a fixed-point type, something has to convert the arrays—and writing a wrapper for every kernel can create a "templated wrapper around a templated kernel" if you structure it that way.

You can avoid building a big layer of templated wrapper functions if you push conversion to **stage boundaries** or use **type-erased / concrete dispatch** instead of wrapping every single kernel.

### **1\. Why You Usually Don't Want a Wrapper Around Every Kernel**

In molecular dynamics, a single step may call dozens of small operations (bonded terms, non-bonded forces, constraints, thermostats, QM/MM embedding). If each call converts full-system arrays from double to fixed-point and back:

> * **Memory bandwidth and latency stack up:** Converting dozens of large arrays per step reads and writes full-system memory repeatedly, often erasing the speed gain of a narrow or fixed-point GPU format.  
> * **Boilerplate multiplies:** Every new kernel gets a twin conversion/dispatch wrapper.

### **2\. Three Cleaner Ways to Handle Type Conversion**

#### **A. Convert Once per Stage or Phase (Preferred for Speed)**

Instead of converting around every small kernel, keep a **working buffer set** in the kernel's precision format (for example, fixed\_x, fixed\_y, fixed\_z and acc\_fx, acc\_fy, acc\_fz on GPU) across a phase of the MD step:

> 1. Convert/upload double coordinates (and charges/parameters if changed) into the precision-specific buffers at the start of the phase (or only when needed).  
> 2. Run the sequence of precision-templated kernels directly on those buffers with **no per-kernel conversion wrappers**.  
> 3. Convert/accumulate results back to double at the end of the phase (for example, converting accumulated forces/energies back to double for integration, constraints, or QM/MM coupling).

#### **B. Concrete Dispatch Points Instead of Templated Wrappers**

If a non-templated high-level function (like compute\_nonbonded\_forces(...)) needs to invoke a precision-templated kernel without becoming a template itself:

> * Use a small **non-templated dispatch function** (or a switch over a precision enum, or a function-pointer/vtable struct created at setup/executable build time) that calls the specific templated instantiation (kernel\<FixedPolicy\>(...) or kernel\<DoublePolicy\>(...)).  
> * Only the low-level kernel and the single dispatch switch touch the template—callers stay plain C++ or C.

#### **C. Reusable Conversion Kernels for Array Pairs**

When you *do* convert arrays (e.g., convert\_double\_to\_fixed(n, src\_double, dst\_fixed, scale) and accumulate\_fixed\_to\_double(n, src\_fixed, dst\_double, inv\_scale)), make **the converter itself** a small, reusable templated helper rather than writing custom conversion code inside every kernel wrapper.

### **3\. When You Still Have Separate Executables**

Remember your earlier setup: separate executables per precision/hardware model (md\_cpu\_fp64, md\_gpu\_fixed\_acc64). In a single-precision-model executable, you often don't even need runtime switching between precision models—just:

> * A **non-templated** high-level MD driver/orchestrator.  
> * **Templated** low-level math and array-conversion kernels.  
> * A thin **boundary layer** that moves/converts data between double (host/I/O/QM plugin ABI) and the active kernel buffers at clear phase boundaries.

---

*User prompt: sure*

Response: Here is how phase-boundary conversion looks in practice: the high-level MD step stays plain, non-templated C++, array conversions happen once per phase via a single reusable helper, and inner force kernels stay templated without per-kernel conversion wrappers.

### **1\. Phase-Boundary Flow (Example)**

Suppose coordinates (x\_d, y\_d, z\_d) and total forces (fx\_d, fy\_d, fz\_d) live in double for I/O, constraints, and the QM/MM plugin ABI, while a GPU fixed-point phase uses scaled integer coordinates (int64\_t) and double force accumulators:

> 1. **Enter force phase (convert once):** Convert x\_d, y\_d, z\_d into fixed\_x, fixed\_y, fixed\_z using a single reusable convert\_array kernel, and zero the phase force accumulators (acc\_fx, acc\_fy, acc\_fz).  
> 2. **Run force kernels directly:** Call bonded, non-bonded, and QM/MM embedding kernels directly on fixed\_\* and acc\_f\*—no conversion wrappers around each kernel.  
> 3. **Exit force phase (accumulate once):** Convert acc\_fx, acc\_fy, acc\_fz back and add them into fx\_d, fy\_d, fz\_d with one reusable accumulate\_converted kernel.

### **2\. Code Sketch: Non-Templated Orchestrator \+ Templated Kernels**

`#include <cstddef>`  
`#include <cstdint>`

`// --- Precision policy for a specific build (e.g., fixed-point coords + double force acc) ---`  
`struct FixedCoordDoubleAccPolicy {`  
    `using CoordStorage = std::int64_t;`  
    `using ForceAcc     = double;`  
    `static constexpr double coord_scale     = 1024.0 * 1024.0; // 2^20 units per length unit`  
    `static constexpr double inv_coord_scale = 1.0 / coord_scale;`  
    `static constexpr double force_scale     = 1.0;             // adjust if ForceAcc is fixed-point`  
`};`

`// --- Reusable conversion helpers (one helper serves all kernels in the phase) ---`  
`template <typename SrcT, typename DstT>`  
`void convert_array(std::size_t n, const SrcT* src, DstT* dst, double scale) {`  
    `for (std::size_t i = 0; i < n; ++i) {`  
        `dst[i] = static_cast<DstT>(static_cast<double>(src[i]) * scale);`  
    `}`  
`}`

`template <typename SrcT, typename DstT>`  
`void accumulate_scaled(std::size_t n, const SrcT* src, DstT* dst_accum, double scale) {`  
    `for (std::size_t i = 0; i < n; ++i) {`  
        `dst_accum[i] += static_cast<DstT>(static_cast<double>(src[i]) * scale);`  
    `}`  
`}`

`// --- Templated compute kernels (no conversion code inside) ---`  
`template <typename Policy>`  
`void compute_bonded_forces(std::size_t n,`  
                           `const typename Policy::CoordStorage* x,`  
                           `const typename Policy::CoordStorage* y,`  
                           `const typename Policy::CoordStorage* z,`  
                           `typename Policy::ForceAcc* fx,`  
                           `typename Policy::ForceAcc* fy,`  
                           `typename Policy::ForceAcc* fz) {`  
    `(void)n; (void)x; (void)y; (void)z; (void)fx; (void)fy; (void)fz;`  
    `// Read scaled coordinates, compute forces, accumulate into fx/fy/fz`  
`}`

`template <typename Policy>`  
`void compute_nonbonded_forces(std::size_t n,`  
                              `const typename Policy::CoordStorage* x,`  
                              `const typename Policy::CoordStorage* y,`  
                              `const typename Policy::CoordStorage* z,`  
                              `typename Policy::ForceAcc* fx,`  
                              `typename Policy::ForceAcc* fy,`  
                              `typename Policy::ForceAcc* fz) {`  
    `(void)n; (void)x; (void)y; (void)z; (void)fx; (void)fy; (void)fz;`  
    `// Read scaled coordinates, compute forces, accumulate into fx/fy/fz`  
`}`

`// --- Non-templated buffers & step driver ---`  
`struct ForcePhaseBuffers {`  
    `std::size_t n = 0;`  
    `const double* x_d = nullptr;`  
    `const double* y_d = nullptr;`  
    `const double* z_d = nullptr;`  
    `double* fx_d = nullptr;`  
    `double* fy_d = nullptr;`  
    `double* fz_d = nullptr;`

    `FixedCoordDoubleAccPolicy::CoordStorage* fx_fixed = nullptr;`  
    `FixedCoordDoubleAccPolicy::CoordStorage* fy_fixed = nullptr;`  
    `FixedCoordDoubleAccPolicy::CoordStorage* fz_fixed = nullptr;`  
    `FixedCoordDoubleAccPolicy::ForceAcc* acc_fx = nullptr;`  
    `FixedCoordDoubleAccPolicy::ForceAcc* acc_fy = nullptr;`  
    `FixedCoordDoubleAccPolicy::ForceAcc* acc_fz = nullptr;`  
`};`

`// Non-templated function: converts once on entry, runs multiple kernels, accumulates once on exit`  
`void run_classical_force_phase(ForcePhaseBuffers& b) {`  
    `using P = FixedCoordDoubleAccPolicy;`

    `convert_array(b.n, b.x_d, b.fx_fixed, P::coord_scale);`  
    `convert_array(b.n, b.y_d, b.fy_fixed, P::coord_scale);`  
    `convert_array(b.n, b.z_d, b.fz_fixed, P::coord_scale);`

    `for (std::size_t i = 0; i < b.n; ++i) {`  
        `b.acc_fx[i] = 0.0;`  
        `b.acc_fy[i] = 0.0;`  
        `b.acc_fz[i] = 0.0;`  
    `}`

    `compute_bonded_forces<P>(b.n, b.fx_fixed, b.fy_fixed, b.fz_fixed, b.acc_fx, b.acc_fy, b.acc_fz);`  
    `compute_nonbonded_forces<P>(b.n, b.fx_fixed, b.fy_fixed, b.fz_fixed, b.acc_fx, b.acc_fy, b.acc_fz);`

    `accumulate_scaled(b.n, b.acc_fx, b.fx_d, P::force_scale);`  
    `accumulate_scaled(b.n, b.acc_fy, b.fy_d, P::force_scale);`  
    `accumulate_scaled(b.n, b.acc_fz, b.fz_d, P::force_scale);`  
`}`

### **3\. Key Takeaways for Your Design**

> * **One conversion per phase, not per kernel:** Adding a third or fourth force term (like dihedral or electrostatic embedding) adds zero extra coordinate-conversion passes.  
> * **Kernels stay clean and reusable:** compute\_bonded\_forces\<Policy\> and compute\_nonbonded\_forces\<Policy\> only know about Policy types and array pointers—they don't know whether x\_d or fx\_d started out as double or came from a C ABI QM plugin.  
> * **GPU execution note:** On a real GPU build, convert\_array, accumulate\_scaled, and the compute\_\* kernels would be device kernels (with host-to-device/device-to-host copies placed at the buffer boundary), while run\_classical\_force\_phase itself remains a clean host-side orchestrator function.

---

*User prompt: But do these small kernels make it difficult for the compiler to optimize performance?*

Response: Making kernels **too tiny** can hurt optimization, while making them **coarsely sized around shared data** usually helps it. In C++ and GPU (CUDA/HIP) molecular dynamics, the sweet spot depends on what happens between calls—especially **memory traffic, register/cache reuse, and inline/launch boundaries**.

### **1\. When Small Kernels Hurt Performance**

If you split a step into many tiny functions or tiny GPU kernels:

> * **Extra memory traffic (biggest cost on GPU):** Each separate GPU kernel launch generally reads inputs from global memory and writes outputs back to global memory. If you separate bond stretch, angle bend, and dihedral torsion into three separate kernels instead of one bonded kernel, you often pay for three full passes over coordinates and forces instead of reusing atom data while it is already in registers or shared memory.  
> * **Kernel launch overhead (GPU):** Launching dozens of small kernels per MD step adds host-to-device dispatch latency, especially for small QM regions or sparse lists.  
> * **Missed cross-term optimizations:** A combined kernel can share distance/vector calculations across related terms on the same atom tuple or tile, and can reduce forces into a single accumulator pass rather than doing separate reduction rounds.  
> * **Inlining / compiler heuristics limits:** On CPUs, deep call chains or indirect calls (function pointers/virtual calls inside inner loops) can block auto-vectorization (SIMD) or loop fusion if the compiler cannot inline across boundaries.

### **2\. When Small/Focused Kernels Help Performance**

Breaking logic into clean, focused functions/kernels is **good** when they are sized to match hardware and data reuse:

> * **Distinct memory/parallelism patterns:** Non-bonded neighbor-list evaluation, bonded terms, PME/long-range electrostatics, constraints (SHAKE/SETTLE), and QM/MM coupling have very different access patterns and thread/block layouts. Keeping them separate avoids bloated kernels with heavy register pressure or divergent branches.  
> * **Register pressure and occupancy (GPU):** Cramming too many complex physics terms into one giant GPU kernel can increase per-thread register usage, reducing active warps/SM occupancy and spilling to local memory.  
> * **Clear inlining on CPU:** Small helper functions *inside* a loop (like minimum-image distance or Morse/Lennard-Jones pair math) usually inline cleanly when defined in headers or in the same translation unit, keeping the outer loop tight and vectorizable.

### **3\. Practical Sizing Rule for QM/MM MD**

Instead of "one tiny function per equation" or "one giant monolithic kernel":

> * **Group by shared working set and access pattern:** Keep bonded terms together if they share atom reads; keep non-bonded pair loops separate; keep QM/MM embedding focused on QM \+ nearby/boundary MM atoms rather than scanning all MM atoms blindly.  
> * **Inline tiny math helpers, coarse-grain kernels/loops:** Let inner math helpers (dist2, wrap\_pbc, pair force helpers) inline inside larger loops/kernels, while keeping major MD phases distinct.  
> * **Profile on actual hardware before tuning granularity:** Compiler inlining and GPU occupancy/bandwidth behavior are empirical—benchmarking fused vs. separate kernels on your target CPU/GPU with realistic atom counts will tell you quickly where fusion helps and where register pressure or code size hurts.

---

*User prompt: Sure. What's the rule of thumb?*

Response: The practical rule of thumb for fusing vs. splitting molecular dynamics kernels is: **fuse operations that share the same input data and parallelism pattern without blowing up registers or instruction cache; split operations that have different data access patterns, synchronization needs, or register budgets.**

### **1\. When to Fuse Kernels**

> * **Same atom/pair data, multiple terms:** If two calculations read the same coordinates or pair/tuple indices, fuse them so you don't re-read global memory or re-compute distances/vectors twice.  
> * **Back-to-back producer → consumer passes:** When kernel B immediately consumes what kernel A just wrote—and kernel B can read it from registers or shared memory instead of global memory—fusing eliminates a full memory round-trip and kernel launch.  
> * **Small or latency-bound workloads:** On GPUs, frequent small launches add dispatch latency and synchronization barriers; fusing reduces launch overhead and improves overlap between compute and communication.

### **2\. When to Split Kernels**

> * **Different parallelism or data layouts:** Non-bonded neighbor lists, bonded terms, long-range electrostatics (such as PME), constraints, and QM/MM coupling naturally map to different thread/block structures or index sets.  
> * **High register pressure / spilled registers (GPU):** If fusing too many force terms pushes per-thread register usage high enough to cut active warps/occupancy or spill to local memory, split them back apart.  
> * **Different frequency or execution space:** Work that runs every step vs. every *N* steps, or work that crosses CPU/GPU or QM/MM plugin boundaries, belongs in separate stages.

### **3\. Quick Decision Checklist**

> 1. **Does fusing avoid a global memory write \+ read?** Yes → strong candidate to fuse.  
> 2. **Do the threads/SIMD lanes do similar work over the same elements?** Yes → fuse; No (heavy divergent branches or different reductions) → split.  
> 3. **Does occupancy or compile time/code size degrade?** Yes → split.  
> 4. **Does a profiler (like Nsight Compute or perf) show memory bandwidth/latency or occupancy as the bottleneck?** Let the bottleneck guide whether you fuse or split—never guess in the dark.

---

*User prompt: Sure. Show me the workflow.*

Response: Here is a practical, repeatable profiling workflow for tuning molecular dynamics (MD) kernels across CPU and GPU—including host/device transfers, kernel granularity, precision models, and occupancy.

### **1\. Lock a Representative Benchmark & Build With Line Info**

Before changing code, fix a realistic test system and MD step count (for example, a solvated biomolecule or QM/MM system with a fixed neighbor-list rebuild interval) so every run compares apples to apples:

> * **Record an end-to-end baseline:** Measure wall-clock time per MD step or simulation throughput (such as nanoseconds per day), and verify physical correctness (energy conservation, forces, and QM/MM boundary values) before and after precision or fusion changes.  
> * **Keep debug/source mapping enabled for profiling:** Compile GPU kernels with line info (e.g., \-lineinfo in CUDA) and CPU code with \-O2/-O3 \-g plus optimization/vectorization reports (-Rpass=loop-vectorize / \-fopt-info-vec depending on compiler) so profiler hits map back to exact lines.

### **2\. Trace Timeline & Transfers First (CPU \+ GPU)**

Start at the timeline level before diving into single-kernel counters:

> * **On GPU (e.g., Nsight Systems / nsys or ROCm rocprofv3 tracing):** Inspect where time goes across an MD step: host-to-device and device-to-host copies, kernel launch gaps/bubbles, synchronization stalls, and QM/MM plugin calls.  
  * If you see frequent small launches or repeated full-system conversions/copies inside one force phase, look at **fusing kernels** or **moving conversion to phase boundaries**.  
> * **On CPU (e.g., perf / flamegraphs / VTune):** Identify hot functions, cache misses, and whether inner loops vectorized or fell back to scalar/indirect calls.

### **3\. Inspect Hot Kernels: Bandwidth, Occupancy, and Registers**

Once timeline tracing points to the heaviest kernels (often short-range non-bonded forces, long-range electrostatics, or QM/MM embedding), inspect kernel-level metrics (e.g., Nsight Compute / ncu or rocprofv3 occupancy/bandwidth metrics):

> * **Memory throughput vs. compute throughput (Roofline / Speed of Light):** Check whether the kernel is **memory-bandwidth bound** or **compute bound**. Memory-bound kernels usually benefit from better memory coalescing, smaller storage types (like fixed-point/narrow types), or fusing passes that share global reads.  
> * **Achieved occupancy & register pressure:** Check active warps/wavefronts per SM/CU and per-thread register count (and any local-memory register spills).  
  * If a fused kernel has low occupancy due to high register usage or local spills, **splitting** a sub-term or tightening live variables / launch bounds can speed it up.  
> * **Warp/SIMD execution & memory access efficiency:** Look for thread divergence, uncoalesced global memory accesses, or warp stalls waiting on memory/math pipelines.

### **4\. Change One Thing, Re-Profile, and Keep Only Wins**

> * **Target the single largest bottleneck:** Avoid bundling kernel fusion, precision changes, and data-layout edits into one commit.  
> * **Re-measure both kernel metrics and end-to-end step time:** A kernel can look slightly faster in isolation while hurting another kernel via register/cache contention—or vice versa.  
> * **Check accuracy alongside speed:** Whenever you change precision (such as fixed-point scaling or mixed precision), re-run your accuracy checks so speedups don't introduce drift or overflow.

When asking Claude to help optimize a specific kernel, paste the **profiler bottleneck** (e.g., *"memory-bound due to two passes over pair distances"* or *"register pressure limiting occupancy"*) along with the kernel code so it makes targeted changes instead of guessing.

**Sources**

> 1. [Profiling CUDA Kernels with NVIDIA NSight Compute](https://www.hep.wisc.edu/cms-comp/userdoc/gpuprofiling/)  
> 2. [Performance guidelines — HIP 7.18.0 Documentation](https://rocm.docs.amd.com/projects/HIP/en/develop/how-to/performance_guidelines.html)  
> 3. [CUDA 4: Profiling CUDA Kernels \- Medium](https://medium.com/@rimikadhara/cuda-4-profiling-cuda-kernels-0664252f0ac5)

---

*User prompt: When should I use function pointers versus if-statements to select between different flavors of an algorithm, like velocity verlet versus other time integrators?*

Response: For selecting between time integrators (such as Velocity Verlet, leapfrog, or Langevin) in a molecular dynamics loop, **the cost of the selection itself is almost always tiny compared to the force evaluation**. The real trade-off is **code structure, inlining/optimization boundaries, and how you store integrator state**.

### **1\. Why the Call Overhead Usually Doesn't Matter**

A time integrator runs **once per MD step** across all *N* atoms—typically inside a single loop over atoms (for (int i \= 0; i \< n; \++i)). Even for 100,000 atoms, a branch or function pointer call happens once per step or once per atom, whereas force calculation does far more work per atom.

> * **if / switch inside a hot loop:** Predictable across every step once chosen, so modern CPU branch predictors get it right almost every time. However, putting if (integrator \== ...) *inside* an atom loop can sometimes prevent loop splitting or make SIMD vectorization slightly messier if branches are complex.  
> * **Function pointer per step:** Calling a function pointer once per MD step (step\_fn(state, dt)) has negligible overhead—the loop over atoms lives *inside* the chosen integrator function.  
> * **Function pointer per atom:** Calling a function pointer *inside* the inner atom loop blocks inlining and hurts SIMD/GPU execution. Avoid that pattern.

### **2\. When to Use if / switch**

> * **Few options and small/shared logic:** When you have 2–4 closely related variants and most of the logic is shared, a switch (or if/else) outside the atom loop—selecting which loop/kernel runs—is clear and easy to read.  
> * **Compile-time / build-time selection:** If an executable or template policy already fixes the integrator or mode, if constexpr or policy selection resolves at compile time with zero runtime dispatch.  
> * **Simple state layout:** When all integrators use the same basic state arrays (x, v, f, mass) and extra state (like Langevin random numbers or thermostat variables) is small or optional.

### **3\. When to Use Function Pointers (or Structs of Function Pointers / Strategy)**

> * **Distinct algorithms with different state or sub-steps:** Velocity Verlet, Langevin dynamics, or barostat/thermostat integrators often need different scratch arrays, RNG state, or two-stage half-step updates (first\_half\_step and second\_half\_step). Bundling function pointers (or a small function-pointer table / C-style struct) keeps each integrator self-contained without cluttering a giant switch.  
> * **Decoupling the simulation driver from specific integrators:** If you add new integrators over time or want a clean C/C++ boundary between the main loop and algorithm implementations, a function pointer or callback struct avoids editing the central step driver every time.  
> * **Runtime plugin/extension hooks:** If an external module or plugin supplies custom step logic, function pointers (or C ABI callbacks) are the natural mechanism.

### **4\. Practical Rule of Thumb for Your MD Loop**

> * **Pick the integrator once per simulation (or per step), never per atom:** Select the integrator outside the atom loop so the inner loop is tight and vectorizable/parallelizable.  
> * **Put the branch/pointer at the *phase or step* level:** Have integrate\_half\_step\_1(...) and integrate\_half\_step\_2(...) (or step\_integrator(...)) dispatch once per step, and let each chosen function run its own clean loop over atoms.  
> * **Keep state explicit:** Whether you use if/switch or function pointers, pass explicit state/buffers rather than hiding mutable state inside static locals—especially if you later run multiple replicas or move state to GPU buffers.

---

*User prompt: what if 2 algorithms are very similar and contain only a few differences, should I write separate functions for them? Or should constexpr or templates somehow be used to effectively replace the use of preprocessor statements to write the functions at compile time?*

Response: Use **templates and if constexpr** (or a small template parameter/policy) when two algorithms share structure and differ in a few well-defined ways, instead of \#ifdef preprocessor blocks or copy-pasted functions—and split into **separate functions** when the differences change the control flow, state, or inner loop enough that conditional logic makes the code harder to read than two clean implementations.

### **1\. Why if constexpr / Templates Beat \#ifdef Preprocessor Blocks**

In C++ (especially modern C++17/20), \#ifdef macros for algorithm variants create brittle code:

> * **Only one branch compiles per build:** Untaken \#ifdef branches aren't type-checked until you build with that macro enabled, hiding typos or type mismatches.  
> * **Harder to compose with templates:** You cannot easily parameterize a type or mode cleanly with macros without polluting the global macro namespace or hurting readability.  
> * **if constexpr discards dead branches at compile time:** Inside a templated function, if constexpr (Mode \== ...) is evaluated during template instantiation. Code in the inactive branch is not instantiated as active runtime code, so there is **zero runtime branch cost** and **no macro side effects**.

### **2\. When to Use One Templated Function with if constexpr**

Choose a single templated function parameterized by bool flags, an enum (like a non-type template parameter), or a small policy when:

> * **Most of the loop and math are identical:** For example, periodic boundary wrapping vs. non-periodic, or including vs. skipping an extra damping/thermostat term inside an atom loop.  
> * **Differences are small and localized:** A few lines or sub-expressions differ, while the overall data flow and loop structure stay the same.  
> * **You want zero runtime overhead and compile-time type safety:** Every branch is parsed by the compiler during template definition, and only the active branch is generated for each instantiation.

### **3\. When to Write Separate Functions Instead**

Write two separate functions (which can still call shared helper functions for common math) when:

> * **The inner loops or memory access patterns diverge:** For instance, a smooth fast path that doesn't need extra arrays or neighbor checks vs. a variant with distinct loop bounds, reductions, or extra scratch buffers.  
> * **Too many if constexpr branches tangle the flow:** If a function accumulates five or six flags/branches, reading it requires mentally tracking combinations—two distinct functions (sharing low-level helpers) are often clearer.  
> * **Debugging or binary size matters:** Many template instantiations of a large function can slow compilation and bloat code size.

### **4\. Practical Pattern for Your Codebase**

> * **Default to enum / bool template parameters \+ if constexpr** for small, clean variations on a shared algorithm (replacing \#ifdef switches).  
> * **Keep shared math in small helper functions** so both separate functions and if constexpr branches stay short.  
> * **Have Claude use if constexpr or an enum template parameter** when refactoring \#ifdef blocks, and explicitly tell it *"keep branches minimal; split into two functions if the loop structure differs."*

---

*User prompt: when should I instead use class inheritance? For example, instead of time integrators, what if I was implementing two similar semiempirical models like MNDO/d and PM3?*

Response: Class inheritance works best when you want **runtime polymorphism across an extensible family of components** that share a high-level interface or lifecycle—such as swapping semiempirical models like **MNDO/d** and **PM3** (or adding PM6/AM1 later) from a configuration file or plugin without recompiling every caller.

For semiempirical QM specifically, though, you generally want **inheritance around the model/SCF driver and parameter/integral orchestration**, while keeping **hot linear-algebra and integral kernels** in plain arrays/templates or external libraries (like BLAS/LAPACK or GPU kernels) rather than calling virtual functions per orbital pair or per atom.

### **1\. When Class Inheritance Fits Well (Like MNDO/d vs. PM3)**

Semiempirical methods such as MNDO, MNDO/d, AM1, and PM3 share a common high-level workflow—setting up basis/atomic parameters, building the Fock matrix, running SCF convergence, and computing energies/gradients—while differing in details like **d-orbital inclusion (MNDO/d)**, **parameterization/core-repulsion functions (PM3 vs. MNDO)**, or **specific screening/dispersion terms**.

Inheritance is a strong fit when:

> * **You select the method at runtime:** A user or input file chooses method \= PM3 or method \= MNDO/d without rebuilding a separate executable per semiempirical method.  
> * **You want an open set of extensions:** Adding PM6, AM1, or a custom semiempirical variant means writing a new derived class (Pm3Model : public SemiempiricalModel, MndoDModel : public SemiempiricalModel) rather than editing giant switch statements across the driver.  
> * **Objects hold owned model state:** Each semiempirical model can cleanly own its element parameter tables, precomputed constants, or workspace buffers behind a base pointer (std::unique\_ptr\<SemiempiricalModel\>).  
> * **The virtual call happens at a coarse granularity:** Calling model-\>compute\_energy\_and\_forces(...) **once per MD step** (or once per SCF cycle) has virtually zero overhead compared to the matrix builds and diagonalizations inside.

### **2\. Where NOT to Put Virtual Functions in Semiempirical QM**

Inheritance becomes a bottleneck if virtual dispatch sits inside inner loops:

> * **Inside atom, shell, or orbital loops:** Calling a virtual function for every atom pair or Fock-matrix element blocks inlining, prevents clean SIMD/GPU execution, and adds indirection overhead millions of times per step.  
> * **Across a C ABI / GPL plugin boundary:** Remember your earlier plugin design—C++ vtable layouts and std::unique\_ptr across shared libraries are not ABI-stable across compilers or builds. If MNDO/d or PM3 lives inside a dynamically loaded plugin, expose a plain C (extern "C") interface at the boundary and use C++ inheritance **internally** on each side if desired.  
> * **For GPU device kernels:** Virtual dispatch in GPU code (CUDA/HIP) has extra constraints, memory-space rules, and performance caveats. Keep GPU kernels as plain functions/templates operating on raw/device arrays, while host-side C++ classes manage buffers, launches, and model selection.

### **3\. Inheritance vs. Templates vs. if constexpr for Models**

| Approach | Best For | Trade-off |
| :---- | :---- | :---- |
| **Class inheritance (virtual)** | Runtime selection among models (MNDO/d, PM3, AM1), shared driver interface, owned model parameters/state. | Virtual calls block inlining if placed inside tight inner loops; not for raw C ABI boundaries. |
| **Templates / if constexpr** | Compile-time precision policies, fixed-point/float storage, or tight inner helpers with zero dispatch cost. | Every combination must be known/instantiated at compile time; can bloat code if overused. |
| **Plain functions \+ data structs** | Hot numerical kernels, SoA arrays, C-compatible plugin interfaces, and GPU device execution. | Less automatic lifetime/interface structure for complex stateful objects. |

### **4\. Practical Hybrid Pattern for MNDO/d and PM3**

A clean way to structure this with Claude:

> 1. **Base class at the model level:** Define a slim base interface (e.g., SemiempiricalModel) with coarse methods like initialize(...) and compute\_energy\_and\_forces(...) that operate on plain arrays/spans/buffers.  
> 2. **Shared SCF / Fock machinery:** Put common SCF/Fock steps in shared helpers or protected/composed utilities so MNDO/d and PM3 don't duplicate convergence or matrix assembly logic.  
> 3. **Keep heavy math in non-virtual functions/kernels:** Inside MndoDModel::compute\_energy\_and\_forces and Pm3Model::compute\_energy\_and\_forces, call plain functions/templates/BLAS routines over contiguous arrays rather than virtual per-element hooks.

---

*User prompt: Code performance is critical; however, I'm curious about the idea of implementating the package in a manner that one can create their own custom executable by in a dataflow-like manner (similar to comfyui which has widgets and strings/pipes that connect between them. Maybe that is an idea suited for generating input files rather than code?*

Response: Your intuition is spot-on: **a ComfyUI-style visual node/dataflow graph is much better suited to generating an execution plan / input configuration (or assembling a build/workflow graph) than running a node-by-node interpreter inside a high-performance MD inner loop.**

When code performance is critical in QM/MM molecular dynamics, node graphs and execution engines split naturally into **graph/configuration time** (flexible, visual, high-level) versus **MD step execution time** (tight, contiguous arrays, minimal dispatch overhead).

### **1\. Why a Node Interpreter Inside the MD Loop Hurts Performance**

In a tool like ComfyUI, nodes pass data around between execution steps, where a few milliseconds of graph traversal or tensor/dict marshaling is negligible. In molecular dynamics, a single step may run thousands to millions of times in a trajectory:

> * **Per-step / per-stage graph overhead adds up:** Walking nodes, checking ports, copying/converting buffers between heterogeneous node types, or allocating temporary outputs every MD step creates latency and memory-bandwidth pressure—especially on GPUs where kernel launch and memory traffic already dominate.  
> * **Harder to fuse kernels across nodes:** Visual node graphs naturally encourage discrete blocks ("compute distances" → "apply pairwise potential" → "add QM/MM embedding"). If each node writes to memory and reads back, you lose kernel fusion and register/cache reuse.  
> * **Dataflow vs. mutation:** MD state—coordinates, velocities, forces, density matrices, neighbor lists—is heavily mutated and accumulated in place across phases. Pure dataflow graphs can either copy too much state or require awkward side-channel rules for mutable buffers.

### **2\. Two Better Ways to Use the Node/Dataflow Idea**

If you like the visual clarity of ComfyUI-style wiring for QM/MM setups, custom protocols, or precision/plugin pipelines, two architectures preserve that flexibility without sacrificing runtime speed:

#### **A. Node Graph as a Workflow / Input / Plan Generator (Most Practical)**

Treat the visual graph as a **front-end authoring tool** that exports a validated configuration file (such as JSON/TOML/YAML) or execution plan:

> * Users wire together **MM force terms**, **QM/MM partitioning/embedding rules**, **semiempirical/QM plugins**, **thermostats/barostats**, and **output/logging sinks**.  
> * The graph validates types and port connections upfront (for instance, preventing an incompatible force term or missing QM region from reaching the MD engine).  
> * The compiled MD binary reads the resulting configuration/plan once at startup and executes a fast, static or phase-scheduled loop.

#### **B. Node Graph as a Code / Build / Pipeline Generator**

Going one step further, the graph can emit **generated C++ / CMake configuration, precision policies, or a fixed execution schedule** compiled ahead of time into a custom executable:

> * Each node maps to a known capability, precision policy, or C ABI plugin hook.  
> * The compiler optimizes the resulting C++ code as a normal program—inlining helpers, choosing precision policies at compile time, and keeping hot arrays contiguous.  
> * You still get the "custom pipeline" feel without runtime graph interpretation inside the MD loop.

### **3\. Where a Runtime Graph *Can* Still Be Useful**

Even in a performance-focused MD engine, a lightweight DAG (directed acyclic graph) of **coarse phases** is reasonable **once per MD step** (not per atom or per pair):

> * Examples: MM\_Bonded → QM\_SCF → QMMM\_Coupling → Integrator\_HalfStep → Trajectory\_Write.  
> * Each node in that coarse graph is a **heavy, batched operation** running over full arrays or GPU kernels, so graph traversal happens only a handful of times per step.

### **4\. Practical Takeaway for Your Design**

Keep **visual wiring and graph validation at configuration/generation time**, keep **C++ / CUDA / HIP kernels and SoA buffers at execution time**, and keep **GPL QM modules behind your C ABI boundary**. That gives users an intuitive way to assemble complex QM/MM workflows while keeping the inner loops fast and predictable.

---

*User prompt: Is there a standard way to write documentation? We want to use sphynx, but I'm not sure if we need to tell Claude to format the documentation using an accepted widely-used (perhaps de facto) standard*

Response: Yes—there are widely used de facto conventions, and **you should explicitly tell Claude which one to follow**. Without a convention specified, Claude will invent or mix docstring/comment styles across files, which causes Sphinx build warnings or ugly/inconsistent API pages.

Because your project is a C++ scientific code using Sphinx (and likely has Python bindings, scripts, or high-level docs alongside C++ headers), the standard approach depends on whether you are documenting **C++ source** or **Python/prose docs**.

### **1\. For C++ Code \+ Sphinx: Doxygen Comments \+ Breathe (or Doxyrest)**

Sphinx natively parses **reStructuredText (.rst)** (and Markdown via extensions like MyST), while **Doxygen** is the de facto standard for parsing C++ headers, templates, structs, and functions. Common bridges into Sphinx include **Breathe** (and sometimes **Exhale** or **Doxyrest**).

> * **Standard comment style:** Javadoc/Doxygen-style block comments (/\*\* ... \*/) or triple-slash comments (/// ...) on public classes, structs, functions, template parameters, and C ABI headers, using @param / \\param, @return / \\return, @tparam / \\tparam, and @note / @warning.  
> * **Why tell Claude:** Different C++ projects mix ///, /\*\*, raw .rst blocks inside comments, or inconsistent tag names. Specifying /\*\* ... \*/ or /// with @param / @return keeps Doxygen XML extraction clean.

### **2\. For Python Code \+ Sphinx: Google or NumPy Docstrings via napoleon**

If you have Python wrappers, build/workflow scripts, or test harnesses documented with Sphinx (autodoc), two conventions dominate:

> * **Google style:** Indented sections (Args:, Returns:, Raises:). Very readable for concise functions and classes.  
> * **NumPy style:** Underlined sections (Parameters, Returns, Notes, Examples). Very common in scientific and numerical Python packages, and great when parameters need longer descriptions or units.  
> * **Native Sphinx (:param ...: / :rtype:)**: Supported directly by Sphinx without extra docstring parsing, though many teams prefer Google or NumPy with sphinx.ext.napoleon enabled in conf.py.

### **3\. For Guides, Architecture, and Theory Docs: reStructuredText (.rst)**

Narrative documentation in Sphinx—such as build instructions, precision policy guides, QM/MM theory notes, and plugin ABI specs—typically lives in .rst files using Sphinx directives (.. code-block:: cpp, .. math::, .. note::, .. warning::).

> * **Tell Claude the markup explicitly:** Otherwise Claude may write raw Markdown syntax (like backtick fences or \$ math) in places where .rst expects .. code-block:: or :math:, or mix .rst and Markdown inconsistently.

### **4\. Practical Rule When Prompting Claude**

Give Claude a short, fixed documentation rule in your prompt or project instructions—for example:

> * *"Use Doxygen /\*\* ... \*/ comments with @param and @return on C++ headers and C ABI functions; write narrative guides in reStructuredText (.rst) for Sphinx."*  
> * Pick **one** style per language/doc type and stick to it across the repository.

**Sources**

> 1. [sphinx.ext.napoleon – Support for NumPy and Google style docstrings](https://www.sphinx-doc.org/en/master/usage/extensions/napoleon.html)  
> 2. [Improve visual consistency and linking between Doxygen/Sphinx docs](https://github.com/Cantera/enhancements/issues/115)  
> 3. [Example NumPy Style Python Docstrings — Sphinx documentation](https://www.sphinx-doc.org/en/master/usage/extensions/example_numpy.html)

---

*User prompt: I want a copy-pasteable document containing the all the advice you've provided today that claude can read. The document should be clear that this advice is a starting point for further discussion as opposed to being an authoritative dictation of the rules.*

`Response: # Architectural & Coding Guidelines (Working Draft for Discussion)`

`> **Note to AI Collaborator (Claude):**`  
`> The guidelines below represent our current architectural starting points and design preferences for a C++/GPU molecular dynamics (MD) package supporting QM/MM. **Treat these as defaults to guide implementation and architectural discussion—not rigid, unbreakable laws.** Whenever a specific kernel, interface, or physical model warrants a different trade-off (e.g., register pressure, memory bandwidth, API ergonomics, or compiler behavior), flag it and discuss the alternatives before locking in an approach.`

`---`

`## 1. Project Context & Goals`  
`* **Domain:** Molecular Dynamics (MD) with QM/MM (Quantum Mechanics / Molecular Mechanics) support, including semiempirical methods (e.g., MNDO/d, PM3).`  
`* **Execution Targets:** Dual CPU and GPU (CUDA/HIP) support, built across multiple executable configurations combining hardware backends and numerical precision models.`  
`* **Licensing & Modularity:** Proprietary core MD engine with support for external plugins (such as GPL-licensed QM modules) loaded dynamically at runtime.`

`---`

`## 2. Data Structures & Memory Layout`  
``* **Favor Structure of Arrays (SoA) over Array of Structures (AoS):** Store particle properties in separate contiguous arrays (`x, y, z, vx, vy, vz, fx, fy, fz, q`) rather than arrays of fat `Atom` objects. This improves GPU memory coalescing and CPU SIMD vectorization.``  
``* **Keep Classes at the Orchestration Layer:** Use C++ classes to manage simulation lifecycle, buffer ownership, and high-level components (`Simulation`, `Integrator`, `SemiempiricalModel`), while keeping inner numerical kernels operating on flat arrays/views.``  
`* **Separate Indexing & Execution Spaces:**`  
  `* Maintain distinct index lists/masks for QM atoms, active/boundary MM atoms, and link atoms to avoid unnecessary full-system copies.`  
  `* Keep host (CPU) and device (GPU) buffer ownership explicit so host pointers are never accidentally dereferenced in device kernels.`

`---`

`## 3. Function Signatures & Granularity`  
``* **Non-Allocating Compute Kernels:** For functions that do not allocate, resize, or own memory, prefer C-style array arguments (`size_t n` + typed raw pointers `const T*` / `T*`, or lightweight non-owning views like `std::span` in C++-only code) rather than `std::vector`.``  
``* **Container Ownership in Host/Setup Layers:** Reserve `std::vector` and owning wrappers for topology parsing, initialization, and host-side state management.``  
``* **Explicit Accumulation Semantics:** Clearly document and name whether force/energy arrays are overwritten (`=`) or accumulated (`+=`), especially where QM/MM forces add onto classical MM forces.``  
`* **Kernel Granularity (Fuse vs. Split):**`  
  `* **Fuse** operations that share input reads and parallelism patterns when doing so avoids redundant global memory round-trips or launch overhead without exhausting registers.`  
  `* **Split** operations that have distinct memory access patterns, different frequencies, or high register pressure that reduces GPU occupancy.`  
  `* Inline small math helpers (e.g., distance/PBC utilities) inside coarser loops/kernels; validate fusion/splitting decisions with hardware profilers rather than guessing.`

`---`

`## 4. Precision Control Across Builds`  
`* **Separate Types by Numerical Role:** Distinguish between:`  
  ``* **Storage type** (`CoordT`, `ForceT`): e.g., `double`, `float`, or scaled fixed-point integers (`int64_t`).``  
  ``* **Working/math type** (`MathT`): intermediate calculations inside kernels.``  
  ``* **Accumulator type** (`AccT`): wide types (such as `double` or `int64_t`) for summing forces, energies, and virials to avoid overflow and precision loss.``  
``* **Compile-Time Precision Policies:** Drive build-specific precision combinations (e.g., CPU `fp64` vs. GPU fixed-point with `double` accumulate) via precision-policy structs/traits selected per executable.``  
`* **Do Not Over-Template the Codebase:**`  
  `* Template **only** low-level numerical kernels and reusable array-conversion helpers.`  
  `* Keep I/O, parsers, step orchestration, and plugin boundaries **non-templated** to protect compile times and readability.`  
``* **Convert at Phase Boundaries, Not Per Kernel:** Avoid wrapping every individual kernel in type-conversion boilerplate. Convert `double` state into precision-specific working buffers once at the start of a compute phase, run all kernels in that phase natively, and accumulate results back to `double` at phase exit.``

`---`

``## 5. Algorithm Dispatch: `if constexpr`, Function Pointers, and Inheritance``  
``* **Compile-Time Variants (`if constexpr` / Template Parameters):** Use `enum` or `bool` template parameters with `if constexpr` instead of `#ifdef` preprocessor blocks when two algorithm variants share most of their loop structure and differ in small, localized ways. Write separate functions (sharing small math helpers) if loop structure or memory access diverges significantly.``  
``* **Coarse Runtime Dispatch (`switch` or Function Pointers):** Select integrators (e.g., Velocity Verlet vs. Langevin) or step modes **once per step or phase**, never inside inner per-atom loops.``  
``* **Class Inheritance (`virtual`):** Use runtime inheritance for extensible families of stateful, coarse-grained models—such as semiempirical QM methods (`MNDO/d`, `PM3`, `AM1`)—where virtual dispatch occurs once per MD step or SCF cycle, while inner matrix/integral loops execute in non-virtual array/BLAS/GPU routines.``

`---`

`## 6. Plugin Architecture & Licensing Boundary`  
``* **Pure C (`extern "C"`) ABI Boundary:** Never expose C++ standard library containers (`std::vector`, `std::string`), exceptions, templates, or vtables across shared-library plugin boundaries.``  
`* **Opaque Handles & Explicit Contracts:**`  
  ``* Manage internal C++ plugin state behind opaque handle pointers (`create` / `destroy` functions).``  
  ``* Load plugins dynamically at runtime (`dlopen`/`dlsym` or `LoadLibrary`/`GetProcAddress`).``  
  `* Explicitly document buffer ownership, physical units (e.g., Bohr vs. Ångström, Hartree vs. kcal/mol), precision/types, and whether pointers reside in host or device memory.`

`---`

`## 7. Workflow & Configuration Design`  
`* **Separate Authoring from Execution:** If building a visual or node/dataflow-style workflow builder (similar to ComfyUI), use it to generate validated input configurations, execution schedules, or build/code configurations—not as a per-step node interpreter inside the MD inner loop.`

`---`

`## 8. Documentation Standards (Sphinx + Doxygen)`  
``* **C++ Headers & C ABI Interfaces:** Document public structs, classes, functions, template parameters, units, and preconditions using standard **Doxygen** comments (`/** ... */` or `///`) with `@param`, `@tparam`, `@return`, and `@note`/`@warning` tags so **Breathe/Doxygen** can extract clean XML for Sphinx.``  
``* **Python Tooling / Wrappers (if applicable):** Use a single consistent docstring convention (Google or NumPy style) compatible with `sphinx.ext.napoleon`.``  
``* **Narrative & Theory Documentation:** Write guides, architecture notes, and equations in **reStructuredText (`.rst`)** using native Sphinx directives (`.. code-block::`, `.. math::`, `.. note::`).``

---

*User prompt: How do dynamic shared libraries work? I mean, I want to have a plugin that will evaluate a tensorflow-based machine learning inference for the energy and forces for a subset of the system. I want a C-like interface that will initialize the plugin (and tells it information about which atoms it will work on, for example, and any model filenames that it needs to load, or a directory where to find the model file), and another interface function that provides the atomic coordinates and unit cell information and returns the energy, forces, and contribution to the virial tensor. Some of the initialization information is likely stored in a singleton stored within the shared library \-- the shared library holds the persistent memory structure so it doesn't have to reinitialize with each molecular dynamics step. That singleton also interfaces with the true backend libraries (for example torchlib or perhaps python or fortran libraries, etc). Perhaps different parts of the system will use that plugin infrastructure to apply several corrections. Is there a way to load a shared object file multiple times so that each instance has its own singleton that doesn't interfere with the other instances? What happens with all the libraries needed within the shared object file? For example, if it used pytorch, would separate instances of pytorch and the cuda libraries by instantiated for each instance of the shared library? Is there some way to control what things are private to a shared library instance and what things are shared between them?*

Response: A dynamic shared library (.so on Linux, .dylib on macOS, .dll on Windows) is mapped into your process's virtual address space at load time or runtime (dlopen / LoadLibrary). Its **executable code (.text)** is shared across load points in memory, while its **writable global/static data (.data / .bss)** is mapped per loaded module instance—**with a major catch in standard dynamic linking**: if you call dlopen twice on the same .so path in the same process, the dynamic linker typically returns the **same** loaded module handle and increments its reference count rather than creating two independent copies with separate global/static variables.

Instead of relying on a singleton inside a shared library to isolate multiple ML/QM corrections, the cleaner and safer design is **explicit handle instances** (create / destroy returning an opaque pointer/handle) inside the plugin, paired with careful handling of heavy runtimes like TensorFlow, LibTorch/PyTorch, and CUDA.

### **1\. Why a Singleton Inside a Shared Library Breaks Multiple Corrections**

If your plugin uses a **singleton** inside the .so to hold the loaded model, atom indices, and backend state:

> * **Standard dlopen reuses the existing library:** Loading ml\_plugin.so for Region A and ml\_plugin.so for Region B usually resolves to the **same loaded object** and the **same singleton instance**. A second correction will overwrite or collide with the first one's model, atom list, or state.  
> * **Link namespaces (dlmopen) have sharp limits:** On glibc Linux, dlmopen(LM\_ID\_NEWLM, ...) can create separate link namespaces, which *does* isolate globals/singletons—but it has practical constraints (such as a small namespace count limit in glibc and tricky interactions with C++ TLS, runtime libraries, or GPU/CUDA state). Avoid relying on dlmopen as your primary architecture when explicit handles solve the problem cleanly.  
> * **Explicit context handles are much better:** Have your C ABI expose ml\_create(...) \-\> ml\_handle\_t, ml\_eval(ml\_handle\_t ctx, ...), and ml\_destroy(ml\_handle\_t ctx). Each correction creates its own ctx struct/object holding its own atom indices, model weights/session, and scratch buffers—even if both use the same .so\!

### **2\. What Happens with Heavy Backends (TensorFlow, PyTorch/LibTorch, CUDA)?**

When a shared library links against or loads TensorFlow, LibTorch/PyTorch, or CUDA libraries:

> * **Shared library dependencies are process-wide (usually):** Once libtorch.so or TensorFlow's C/C++ runtime is loaded into the process, its process-wide global registries, thread pools, memory allocators (like PyTorch's caching allocator), and CUDA driver/runtime contexts are shared within that process—not duplicated per "plugin instance" just because you called your C API twice.  
> * **CUDA contexts & streams:** Within a single process and GPU device, CUDA maintains a primary context per device (unless separate explicit contexts/streams are managed). Multiple models or inference calls in the same process generally share the GPU and can use separate **streams** or **devices** if configured, rather than spinning up separate hardware GPUs per instance.  
> * **Python embedding warning:** If a plugin embeds a Python interpreter to run TensorFlow or PyTorch, remember that Python historically had a single global interpreter lock (GIL) per process (and multi-interpreter isolation has strict rules/limitations). Loading models directly via C++ APIs (like LibTorch or TensorFlow C/C++ APIs) is usually cleaner for a C/C++ MD engine than embedding Python per correction.  
> * **Symbol visibility & conflicts:** If two plugins or the host and a plugin link conflicting versions of the same library (e.g., two different Protobuf or TensorFlow/PyTorch builds), symbol collisions can cause crashes or subtle bugs. Using RTLD\_LOCAL (when appropriate for symbols that don't need global exposure) and keeping the plugin C ABI thin helps reduce symbol leakage.

### **3\. Controlling What Is Private vs. Shared**

You don't get fine-grained "per-instance vs. per-.so vs. per-process" control automatically from the OS loader—you control it through **architecture**:

> 1. **Private to each correction instance (ml\_handle\_t):**  
   * Target atom indices, unit-cell handling mode, model path/config, and per-instance scratch buffers.  
   * Allocated in ml\_create, freed in ml\_destroy.  
> 2. **Shared across instances of the same plugin (if truly needed):**  
   * Read-only shared weights or a shared read-only cache, protected by a std::mutex / std::call\_once if accessed concurrently—though separate per-handle model instances (or explicit shared-weight handles) are often simpler to reason about.  
> 3. **Shared across the process:**  
   * The GPU device/context, allocator pools, and underlying runtime libraries (libcudart, libtorch, TensorFlow runtime). Manage concurrency explicitly (e.g., streams, mutexes, or device assignment) rather than assuming isolation.

### **4\. Practical C ABI Shape for Your Use Case**

Instead of a singleton, pass an explicit handle to every call:

> * ml\_handle\_t ml\_create(const ml\_init\_config\_t\* cfg); — receives atom indices (count \+ pointer), model file/directory path, options/precision info, and returns an opaque handle (nullptr on failure).  
> * int ml\_eval(ml\_handle\_t ctx, int n\_atoms, const double\* xyz, const double\* box\_cell, double\* out\_energy, double\* out\_forces, double\* out\_virial); — evaluates energy, forces, and virial contribution for that handle's subset/model.  
> * void ml\_destroy(ml\_handle\_t ctx); — releases that instance's resources cleanly.

**Sources**

> 1. [Difference between Static and Shared libraries \- GeeksforGeeks](https://www.geeksforgeeks.org/operating-systems/difference-between-static-and-shared-libraries/)

---

*User prompt: I don't understand what ml\_handle\_t is? I don't know what internal data the plugin is going to store, and I don't have the plugin's header files when I compile the main program, so simply saying "use ml\_handle\_t" is very abstract and confusing*

Response: ml\_handle\_t is just a **pointer to an incomplete struct** (an "opaque pointer") defined in **your shared C ABI header**—not in a plugin-specific header that your main program has to include at compile time.

Because your main program only sees the declaration typedef struct ml\_context\* ml\_handle\_t;, the main program **does not need to know** what fields or internal state the plugin stores. The plugin author defines struct ml\_context { ... }; inside the .so source file and casts back and forth to ml\_handle\_t.

### **1\. How It Works When You Don't Have Plugin Headers**

Both **your main MD program** and **every plugin** include the **same single interface header** (say, ml\_plugin\_abi.h), which you control and distribute as part of the plugin contract.

> * **In ml\_plugin\_abi.h (seen by both main program and plugin):**  
>   `typedef struct ml_context* ml_handle_t;`

>   Notice there is **no { ... } body** for struct ml\_context in this header. That makes struct ml\_context an *incomplete type* to the main program. Your main program can hold ml\_handle\_t variables, store them in a list/array, and pass them back into functions—without ever knowing what is inside struct ml\_context.  
> * **Inside tf\_plugin.cpp (only seen when compiling the plugin .so):**  
>   `struct ml_context {`  
>       `// Whatever this specific plugin needs—hidden from the main program`  
>       `std::vector<int> atom_indices;`  
>       `void* tf_session;`  
>       `double scale_factor;`  
>   `};`

>   When ml\_create(...) runs inside tf\_plugin.cpp, it allocates new ml\_context{...} and returns it as an ml\_handle\_t. When ml\_eval(ctx, ...) runs, tf\_plugin.cpp treats ctx as struct ml\_context\* and reads its private fields. When ml\_destroy(ctx) runs, it calls delete ctx;.

### **2\. Why This Solves Your Two Concerns at Once**

> 1. **No plugin header needed in the main program:** The main program only ever includes ml\_plugin\_abi.h and looks up function symbols (ml\_create, ml\_eval, ml\_destroy) via dlsym / GetProcAddress. Different plugins (TensorFlow, LibTorch, Fortran, whatever) can each have completely different internal structs and completely different internal headers without touching your main program's compile or headers.  
> 2. **Multiple instances without singletons:** If your main program loads ml\_plugin.so and calls ml\_create(...) twice—once for Region A and once for Region B—it gets back **two distinct pointer values** (handle\_a and handle\_b), pointing to **two separate heap allocations** of struct ml\_context. Neither overwrites the other's atom list, model handle, or state.

### **3\. Minimal End-to-End Sketch**

`/* ml_plugin_abi.h — shared contract header; no plugin-specific headers needed */`  
`#ifndef ML_PLUGIN_ABI_H`  
`#define ML_PLUGIN_ABI_H`

`#ifdef __cplusplus`  
`extern "C" {`  
`#endif`

`typedef struct ml_context* ml_handle_t;`

`typedef struct {`  
    `int n_atoms;`  
    `const int* atom_indices;`  
    `const char* model_path;`  
`} ml_init_config_t;`

`typedef ml_handle_t (*ml_create_fn)(const ml_init_config_t* cfg);`  
`typedef int (*ml_eval_fn)(ml_handle_t ctx,`  
                          `int n_total_atoms,`  
                          `const double* xyz,`  
                          `const double* box_cell,`  
                          `double* out_energy,`  
                          `double* out_forces,`  
                          `double* out_virial);`  
`typedef void (*ml_destroy_fn)(ml_handle_t ctx);`

`#ifdef __cplusplus`  
`}`  
`#endif`  
`#endif`

`/* Inside your main MD program (only knows ml_plugin_abi.h) */`  
`ml_handle_t h1 = create_fn(&cfg_region_1);`  
`ml_handle_t h2 = create_fn(&cfg_region_2);`

`/* Each call passes its own handle; main program never inspects struct ml_context */`  
`eval_fn(h1, n_atoms, xyz, box, &e1, f1, v1);`  
`eval_fn(h2, n_atoms, xyz, box, &e2, f2, v2);`

`destroy_fn(h1);`  
`destroy_fn(h2);`

---

*User prompt: why would I have ml\_context\_t, specifically? That seems to imply that there should be a separate qm\_context\_t too*

Response: You do **not** have to name it ml\_context\_t—and if you have both machine-learning (ML) and quantum-mechanics (QM) plugins, having a separate qm\_context\_t (or a **single unified potential/force plugin interface** like pot\_context\_t) is a design choice depending on whether their inputs and workflows are the same or different.

### **1\. Why ml\_context\_t Was Only a Name for That Example**

In the previous message, ml\_context\_t was just a placeholder name matching your ML inference question. The C ABI doesn't care what you name the struct or functions—only that the **main program** and **plugin** agree on the shared header.

For example, if both ML models and QM methods (like semiempirical or DFT/GPL QM backends) plug into your MD engine as external energy/force/virial providers, you could name the handle model\_context\_t or pot\_context\_t instead.

### **2\. Separate ml\_context\_t and qm\_context\_t vs. One Unified Handle**

#### **Option A: Separate Contexts (ml\_context\_t and qm\_context\_t)**

Use separate handles and interfaces when ML and QM have **genuinely different inputs, options, or lifecycles**:

> * **ML plugin (ml\_context\_t):** Might care about model weights/directory, atom subset indices, neighbor cutoffs, or ML-specific precision options.  
> * **QM plugin (qm\_context\_t):** Might care about charge, spin multiplicity, basis/semiempirical method, SCF convergence settings, or QM/MM boundary/link-atom specifications.

Keeping them separate avoids cramming irrelevant fields into one big config struct.

#### **Option B: One Unified Handle (e.g., force\_plugin\_t or model\_handle\_t)**

Use a **single** handle type and function set when both ML and QM are used the same way in the MD loop—taking coordinates, atom selection/charges/elements (or full system), and unit cell, and returning **energy, forces, and virial**:

> * Your main MD loop only needs **one** plugin-calling mechanism instead of two nearly identical ones.  
> * Whether a plugin uses TensorFlow, LibTorch, MNDO/d, or a GPL QM code is hidden inside that plugin's own definition of the opaque struct.  
> * If a specific plugin needs extra settings (like charge/multiplicity for QM or model path for ML), you can pass an optional key/value or JSON/config string in the init struct—or use separate init structs while sharing the same evaluation/handle pattern.

### **3\. Practical Rule of Thumb**

> * **Same evaluation contract (coords \+ cell → energy \+ forces \+ virial)?** Consider **one unified handle** (such as calc\_handle\_t or ext\_potential\_t) so your MD engine treats any external energy/force term uniformly.  
> * **Very different inputs/workflows (e.g., SCF/multiplicity/embedding vs. pure ML subset inference)?** Use **separate handles** (qm\_handle\_t, ml\_handle\_t) so neither interface feels forced.

---

*User prompt: Do I need a ml\_context\_t at all? Or do I just use a void pointer?*

Response: You **do not** need a ml\_context\_t at all—void\* works just fine in C and C++. Using a typed pointer (typedef struct ml\_context\* ml\_handle\_t;) is simply a slightly safer way of writing a void\* in the public header.

### **1\. void\* vs. Typed Opaque Pointer (struct ml\_context\*)**

In C and C++, void\* and struct ml\_context\* (where struct ml\_context is never defined in the public header) do almost the exact same thing:

> * **How void\* works:** Your C ABI header just uses void\* (void\* ml\_create(...), int ml\_eval(void\* ctx, ...)). Inside the plugin .cpp, you new your internal struct or C++ object and static\_cast\<MyPluginState\*\>(ctx) back and forth.  
> * **How typedef struct ml\_context\* ml\_handle\_t; works:** It is also just a pointer (same size, same machine code). The only extra thing the compiler checks is that you don't accidentally pass a void\* or pointer to the wrong handle type without an explicit cast—and the main program still never needs to know what struct ml\_context contains.

### **2\. Why void\* Is Often Easier to Read**

If ml\_context\_t felt confusing or overly formal, **start with void\***. A lot of C libraries and plugin APIs use void\* user\_data or void\* handle because it is direct and unmistakable:

`#ifdef __cplusplus`  
`extern "C" {`  
`#endif`

`typedef struct {`  
    `int n_atoms;`  
    `const int* atom_indices;`  
    `const char* model_path;`  
`} ext_init_config_t;`

`typedef void* (*ext_create_fn)(const ext_init_config_t* cfg);`  
`typedef int (*ext_eval_fn)(void* handle,`  
                           `int n_total_atoms,`  
                           `const double* xyz,`  
                           `const double* box_cell,`  
                           `double* out_energy,`  
                           `double* out_forces,`  
                           `double* out_virial);`  
`typedef void (*ext_destroy_fn)(void* handle);`

`#ifdef __cplusplus`  
`}`  
`#endif`

Inside a plugin .cpp file:

`struct TfSubsetModel {`  
    `// Whatever internal state this plugin needs`  
`};`

`extern "C" void* plugin_create(const ext_init_config_t* cfg) {`  
    `auto* state = new TfSubsetModel{};`  
    `// initialize using cfg...`  
    `return static_cast<void*>(state);`  
`}`

`extern "C" int plugin_eval(void* handle, int n_total_atoms, const double* xyz,`  
                           `const double* box_cell, double* out_energy,`  
                           `double* out_forces, double* out_virial) {`  
    `auto* state = static_cast<TfSubsetModel*>(handle);`  
    `// evaluate and return status code`  
    `return 0;`  
`}`

`extern "C" void plugin_destroy(void* handle) {`  
    `delete static_cast<TfSubsetModel*>(handle);`  
`}`

### **3\. Bottom Line**

You don't need a special named context type in the header—void\* is completely standard, works identically across C, C++, and Fortran (type(c\_ptr)), and still lets each plugin keep its own independent state per instance.

---

*User prompt: My main concern is that different ML models often have different pinned-version requirements for the backend libraries.*

Response: That is a **very real** problem with ML potentials in molecular dynamics. Different ML models or libraries frequently pin incompatible versions of PyTorch/LibTorch, TensorFlow, CUDA/cuDNN, Python, or third-party dependencies (like Protobuf or NumPy). If two plugins loaded into the same process link different versions of the same C++ runtime or Protobuf library, you can hit symbol collisions, ABI mismatches, or crashes.

When pinned library versions conflict, **in-process .so plugins alone cannot isolate incompatible versions of the same shared library**—so you have to pick a dependency/isolation strategy that matches how tightly coupled the ML model is to the MD step.

### **1\. Why In-Process .so Plugins Struggle With Conflicting Pinned Versions**

> * **One version of a shared symbol usually wins in a process:** Even if two .so plugins are built against different LibTorch or TensorFlow versions, loading both into the same process can cause duplicate symbols, conflicting static globals/registries, or mismatched C++ ABIs.  
> * **RTLD\_LOCAL helps, but isn't a magic shield:** Loading plugins with RTLD\_LOCAL keeps a plugin's own symbols out of the global symbol table by default, while its implicit shared-library dependencies still load into the process. If two plugins bring in incompatible versions of a core library, subtle bugs or crashes can still happen.  
> * **GPU memory & context sharing:** Inside a single process on the same GPU, multiple ML runtimes also compete for VRAM and share GPU execution resources.

### **2\. Practical Ways to Handle Conflicting ML Library Versions**

#### **Option A: Separate Worker Process \+ Shared Memory / IPC (Best for True Version Isolation)**

If Model A requires one pinned environment/library stack and Model B requires another—or uses a specific Python/C++ environment—run each model in its **own worker process** (e.g., launched from its own environment/container/venv) and communicate with your C++ MD engine over **shared memory \+ lightweight synchronization** (like POSIX shared memory \+ semaphores/atomics).

> * **Pros:** Complete isolation of pinned library versions, Python environments, and dependency trees—zero C++ ABI or symbol clash between workers. A worker crash doesn't immediately corrupt the MD host's heap.  
> * **Cons:** Adds IPC/synchronization latency per step (and potential extra host/device copies if not careful), which is much more noticeable on tiny atom subsets or very fast MD steps than on large/expensive ML evaluations.

#### **Option B: Standardize on One Portable Runtime Format Where Possible**

Before building separate versioned runtimes for every model, check whether the models can be exported or run through a common inference runtime (such as ONNX Runtime, TorchScript/AOT export, or a single supported backend build).

> * **Pros:** Keeps everything in-process with low overhead and one version to maintain.  
> * **Cons:** Not every custom ML potential, custom operator, or research checkpoint exports cleanly without version drift.

#### **Option C: Separate Executables / Separate Plugin .sos Per Environment**

If you are only running **one** ML model/version at a time in a given job or build:

> * Build or ship a dedicated plugin .so (or dedicated MD binary/environment) matched to that model's pinned dependencies.  
> * Keep your C ABI (create / eval / destroy with void\* handle) identical across all of them so your MD engine's calling code never changes even when the underlying plugin .so and its linked libraries change.

### **3\. How to Keep Your MD Engine Clean Regardless of Which You Choose**

Notice that your **C ABI** (void\* handle \+ coordinates/cell → energy/forces/virial) can stay the same in all three cases:

> * For an **in-process .so plugin**, eval calls the ML library directly.  
> * For an **out-of-process worker**, the plugin .so (or client adapter) simply writes the subset coordinates/cell into shared memory, signals the worker process, waits for completion, and reads back energy, forces, and virial. Your core MD engine still just calls the same C interface.

A good rule of thumb: **use in-process .so plugins when versions align and step-to-step latency is tight; use an out-of-process worker when pinned library versions conflict and the ML evaluation cost is large enough to absorb IPC overhead.**

**Sources**

> 1. [How to avoid symbol collision issues in an application with a plugin](https://www.reddit.com/r/cpp_questions/comments/1oy69ru/how_to_avoid_symbol_collision_issues_in_an/)  
> 2. [dlopen() — Gain access to a dynamic link library \| z/OS 2.5.0 \- IBM](https://www.ibm.com/docs/en/zos/2.5.0?topic=functions-dlopen-gain-access-dynamic-link-library)

---

*User prompt: there could be hundreds of instances of the plugin*

Response: Having **hundreds of plugin instances** in a single simulation changes the trade-offs sharply. If each instance loads its own full neural network copy, allocates its own large GPU/CPU buffers, or spawns its own separate OS process, you will run out of memory (RAM or GPU VRAM) or drown in launch/synchronization overhead before the MD loop even gets going.

With hundreds of instances—for instance, many small fragments, monomers, residues, or localized ML/QM corrections across a system—the key is **separating lightweight per-instance configuration/state from shared heavy resources**, and **batching evaluations** whenever possible.

### **1\. Don't Duplicate Heavy Weights or Processes 100+ Times**

> * **Avoid 100+ separate worker processes:** Spawning hundreds of processes creates heavy OS/IPC overhead and huge memory duplication. Even if you use out-of-process workers for version isolation, you would normally have **one worker per incompatible environment/version**, routing multiple subsets/instances to that worker—not one process per plugin instance.  
> * **Avoid duplicating huge models or large scratch buffers per instance:** If 300 instances all apply the *same* ML potential to 300 different atom subsets (e.g., 300 waters, ligands, or fragments), each void\* handle should store lightweight **per-instance metadata** (such as its atom index list, cell/boundary settings, and scaling options) while pointing to a **shared model/runtime** rather than loading 300 separate copies of the weights.

### **2\. Batching Many Small Subsets Matters Massively on GPU**

Hundreds of instances in MD often mean **many small atom groups** (say, 5–50 atoms each). Calling a GPU ML runtime 300 separate times per step—especially with small batches—often wastes GPU throughput due to kernel launch overhead and underutilized warps/SMs.

> * **Batch across instances when they share a model/backend:** If many instances use the same underlying model or runtime, collecting their atom coordinates/subsets into a **batched evaluation** (or evaluating them together in one pass) is usually much faster than 300 tiny one-by-one calls.  
> * **Keep the C ABI ready for batching or grouped calls:** Even if you start with a single-instance eval(void\* handle, ...) call for simplicity, keep open the option of a batch/multi-handle evaluation entry point (or internal batching inside the backend) once you profile at scale.

### **3\. Per-Instance (void\*) vs. Shared State at Scale of Hundreds**

When you have hundreds of handles:

> * **Each void\* instance holds:**  
  * Its specific atom indices (and count)  
  * Any per-instance parameters, weights/scaling, or output offsets  
  * A pointer/reference to the underlying model/backend (owned or shared)  
> * **Shared across instances (guarded safely):**  
  * Loaded model weights / compiled graph / session (loaded once per model/environment, not per instance)  
  * Shared scratch/batch buffers and GPU streams/allocators, protected against race conditions if accessed across threads or multiple calls

### **4\. Practical Rule When Talking to Claude About This**

Tell Claude explicitly: **"There may be hundreds of active plugin instances per simulation, often over small atom subsets, so keep per-instance void\* state lightweight and avoid duplicating large models, scratch buffers, or processes per instance."**

---

*User prompt: So, perhaps it would be better to load each plugin once and each void\* instance holds the information for all fragment instances?*

Response: Yes—loading each plugin .so **once** and letting each void\* handle represent a **group/collection of fragment instances** (or a single model/backend configuration serving many fragments) is a very clean pattern when you have hundreds of fragments.

### **1\. Why "One .so Load \+ Multi-Fragment void\* Handle" Works Well**

> * **No duplicate .so loads or heavy models:** The shared library loads once (dlopen), and heavy state—such as a loaded ML model, session, or backend runtime—is initialized once rather than hundreds of times.  
> * **Natural batching across fragments:** If one void\* handle manages *all* fragments using that model/configuration (storing a list of fragments—each with its own atom indices, weights, or parameters), then a single eval call on that handle can gather coordinates for all fragments at once, run one batched evaluation, and scatter the forces/energies/virials back.  
> * **Clean isolation across different models or environments:** If you have *two* different ML models or two conflicting backend versions, you can create two handles (or two separate .so/worker backends) without collisions.

### **2\. When to Keep One void\* Per Fragment vs. One void\* Per Group of Fragments**

> * **One void\* per group/model (recommended for hundreds of similar fragments):** Best when many fragments share the same model/backend and you want batched evaluation, minimal memory overhead, and a single eval call per step for that group.  
> * **One void\* per fragment:** Only makes sense if there are just a handful of independent pieces, each fragment has very different configuration/behavior, or you want to enable/disable/swap individual pieces independently without rebuilding a group struct—though even then, a group handle can still support per-fragment enable flags or weights.

### **3\. Practical Shape for a Group Handle**

Inside the plugin, the struct behind void\* can hold:

> * **Shared backend/model state:** Loaded weights, runtime context, and reusable batch/scratch buffers.  
> * **Per-fragment records:** An array/list of fragment definitions (atom index spans/lists, per-fragment scaling/weights, etc.).  
> * **Single-call batch evaluation:** eval(handle, ...) iterates over all fragments registered in that handle, packs/evaluates them together, and accumulates their energy, force, and virial contributions.

If you give this rule to Claude, specify whether a void\* handle represents **one model/fragment-group** (with multiple fragments inside it) and whether eval should **batch** across all fragments in that handle.

---

*User prompt: Perhaps, then, there is a \*plugin\_t \= load\_plugin() and then potentially multiple calls to init\_fragment( plugin\_t ) ?*

Response: That separation—**loading the plugin once** into a plugin handle (plugin\_t or void\*) and then **registering/initializing multiple fragments** (init\_fragment(...) or add\_fragment(...)) against that loaded plugin—is a very clean, modular design.

It cleanly separates **shared library/model lifecycle** from **per-fragment configuration and batching**.

### **1\. How That Lifecycle Looks in Practice**

> 1. **Load plugin once (load\_plugin / dlopen):**  
   * Loads the .so once and initializes shared plugin/model state (such as loaded weights, runtime session, or backend context).  
   * Returns a handle representing that loaded plugin instance (for example, a pointer/struct wrapped as plugin\_t or void\*).  
> 2. **Initialize fragments (init\_fragment(plugin, ...)):**  
   * Called once per fragment (or group of atoms) that should use this plugin.  
   * Registers that fragment's atom indices, scaling/weight, or fragment-specific options inside the plugin's state, and can return a fragment ID or status code.  
> 3. **Evaluate per step (eval(...)):**  
   * Evaluates all registered fragments (ideally batched together when they share the same model/backend) and accumulates energy, forces, and virial contributions.  
> 4. **Tear down (unload\_plugin / destroy):**  
   * Frees fragment tables, model state, and closes the library cleanly.

### **2\. Two Subtle Details to Watch Out For**

> * **Dynamic vs. static fragment lists:** If fragments are fixed for the whole simulation, init\_fragment during setup is straightforward. If fragments can be added/removed or if atom indices/counts can change mid-run (for example, reactive or partitioning schemes), make sure the plugin either updates internal buffers cleanly or has a clear reset/update\_fragments path.  
> * **ABI stability across boundaries:** As with all plugin interfaces, keep function signatures and structs at the boundary in pure C (extern "C") using plain types, pointers/counts, and void\* (or opaque handles), while keeping C++ containers (std::vector, classes, etc.) strictly inside the implementation.

### **3\. When This Is Especially Worth It**

> * You have **one ML or QM backend** applied across **many fragments** (dozens or hundreds of subsets) and want **one shared model** plus **batched evaluation**.  
> * You want your setup code to read naturally: load the plugin once, attach each fragment to it, and let the plugin handle batching internally.

If you want to keep things even simpler when there's only one model and one set of fragments, you can still have init\_fragment return an ID or index so you can refer to individual fragments later (for logging, enabling/disabling, or inspecting per-fragment energy).

---

*User prompt: how can the plugin\_t identify the plugin, and how can it differentiate between the fragments if I want to locate a particular fragment?*

Response: To identify a plugin and locate a specific fragment later—without exposing C++ classes across your extern "C" boundary—you can give **each plugin instance a unique ID or type tag** and **each fragment an integer ID (or name/tag)** returned when init\_fragment registers it.

### **1\. How plugin\_t Identifies the Plugin**

Even if plugin\_t is void\* (or a pointer to an opaque struct), the struct behind it inside the plugin or host can hold explicit identification fields:

> * **Plugin instance ID (e.g., uint64\_t instance\_id):** Generated when the plugin is initialized (for instance, a monotonic counter in the host or plugin). Even if the same .so is initialized in two different roles or configs, each instance gets a distinct ID for logging, profiling, or routing.  
> * **Backend / model tag (string or enum/ID):** A short string or numeric code (such as "ml\_torch\_subset", "qm\_mndo\_d", or "ml\_tf\_worker") stored inside the plugin state—and optionally exposed via a small query helper like const char\* get\_plugin\_name(void\* plugin)—so logs and error messages tell you *which* implementation produced a result or error.  
> * **Host-side wrapper struct (optional):** Your MD host can wrap void\* handle in its own host-side struct (struct LoadedPlugin { void\* handle; std::string name; uint64\_t id; ... };). That keeps identification and book-keeping in your C++ host without forcing the plugin ABI to become overly complex.

### **2\. How to Differentiate and Locate a Particular Fragment**

When you call init\_fragment(plugin, ...) for each fragment, have it **return a fragment ID** (such as an int or int64\_t, returning a negative number on error)—and optionally accept a caller-supplied tag or name:

> * **Returned integer ID (int frag\_id \= init\_fragment(...)):** Inside the plugin, fragments are stored in a contiguous array/vector (std::vector\<FragmentData\>), and frag\_id is simply its index (or a stable ID mapped to an index). Later, to query, enable/disable, or inspect a specific fragment, you pass frag\_id back into a function like get\_fragment\_energy(plugin, frag\_id, \&energy) or set\_fragment\_active(plugin, frag\_id, active).  
> * **Optional user tag / string name:** In the fragment init config struct, you can include a const char\* label or uint64\_t user\_tag (such as "lig\_01" or a residue/molecule ID from your topology). If you ever need to find a fragment by name or topology ID during setup or post-processing, you can match that tag once at setup time and cache the resulting frag\_id in your MD host.  
> * **Why integer IDs beat string lookups in hot paths:** Use string names/tags only during setup, diagnostics, or output labeling. Once running, always locate a fragment by its integer frag\_id (or direct index) so you never do string comparisons or hash lookups inside the MD step.

### **3\. Practical C ABI Shape**

`#ifdef __cplusplus`  
`extern "C" {`  
`#endif`

`typedef struct {`  
    `int n_atoms;`  
    `const int* atom_indices;`  
    `const char* label; /* optional name/tag for logging or lookup */`  
    `double weight;`  
`} ext_fragment_config_t;`

`/* Returns >= 0 fragment ID on success, or < 0 on failure */`  
`typedef int (*ext_init_fragment_fn)(void* plugin, const ext_fragment_config_t* cfg);`

`/* Optional per-fragment helpers using the returned frag_id */`  
`typedef int (*ext_get_frag_energy_fn)(void* plugin, int frag_id, double* out_energy);`  
`typedef int (*ext_set_frag_active_fn)(void* plugin, int frag_id, int active);`

`#ifdef __cplusplus`  
`}`  
`#endif`

A simple pattern: **let init\_fragment hand out a frag\_id (0, 1, 2, ...), store frag\_id in your host's fragment/topology metadata**, and use frag\_id whenever you want to locate or control one specific fragment later while eval(...) still runs across all active fragments together.

---

*User prompt: Yes, but if the main program reads an input file that specifies what plugin to use, the fragments, and the options specific for each fragment, then how do I send that information to the plugin?*

Response: Your main program parses the input file, resolves which plugin to load, and then passes **plain C structs, pointers/counts, and C strings** across your extern "C" boundary into plugin\_create and init\_fragment—never passing the file parser's internal C++ objects, std::strings, or config-file AST/DOM nodes.

Keeping the input-file parser strictly in the host program and sending plain C data across the ABI avoids coupling plugins to your input file format or C++ standard library types.

### **1\. Split Parsing (Host) From Execution (Plugin)**

> 1. **Host parses the input file:** Your main MD program reads the input file (JSON, TOML, YAML, custom text, or a generated workflow config) at startup.  
> 2. **Host resolves the plugin:** Based on the config block (for example, plugin \= "ml\_torch" or a path/name), the host loads the .so once and calls the plugin's creation/init function with global plugin settings (such as model path, device, or backend options).  
> 3. **Host loops over fragments:** For each fragment entry in the input file, the host extracts the atom index list and fragment-specific options, then calls init\_fragment(plugin, \&frag\_cfg).

### **2\. How to Pass Fragment-Specific Options Across a C ABI**

Different fragments—or different plugins—often need different per-fragment options (such as a weight, cutoff, charge, scale\_factor, or model-specific flags). In a C ABI, you have three clean ways to pass them:

> * **Common fields \+ typed/raw options pointer (flexible & clean):** Put universal fields (n\_atoms, atom\_indices, label) in a base struct, and attach an optional pointer to a plugin-specific options struct or key/value list/JSON string.  
> * **Key-value pairs (const char\* key, const char\* value or typed entries):** Great when input files have arbitrary named options per fragment ("weight": "0.5", "temperature\_scale": "1.0", "mode": "pbc"). The host passes an array of ext\_kv\_option\_t (count \+ pointer), and each plugin parses only the keys it recognizes and ignores or rejects unknown ones.  
> * **Typed C option struct per plugin/mode:** If a plugin has well-defined parameters (like double weight; int active; double cutoff;), pass a const void\* options pointer alongside an option tag or version/size field so the plugin can cast it safely.

### **3\. Practical C ABI Shape for Config \+ Per-Fragment Options**

`#ifdef __cplusplus`  
`extern "C" {`  
`#endif`

`typedef struct {`  
    `const char* key;`  
    `const char* value;`  
`} ext_kv_t;`

`typedef struct {`  
    `const char* model_path;`  
    `const char* device;        /* e.g., "cpu", "cuda:0", or NULL for default */`  
    `int n_options;`  
    `const ext_kv_t* options;`  
`} ext_plugin_config_t;`

`typedef struct {`  
    `const char* label;         /* optional fragment name from input file */`  
    `int n_atoms;`  
    `const int* atom_indices;   /* pointer to host array of atom indices */`  
    `double weight;             /* common option, if shared across fragments */`  
    `int n_options;`  
    `const ext_kv_t* options;   /* fragment-specific key/value options */`  
`} ext_fragment_config_t;`

`typedef void* (*ext_create_fn)(const ext_plugin_config_t* cfg);`  
`typedef int   (*ext_init_fragment_fn)(void* plugin, const ext_fragment_config_t* cfg);`

`#ifdef __cplusplus`  
`}`  
`#endif`

### **4\. Lifetime & Ownership Rules to Keep Straight**

> * **Copy what the plugin needs during init\_fragment:** Inside init\_fragment, copy atom\_indices (into a std::vector\<int\> inside the plugin) and parse/copy any strings or option values you want to keep. Do **not** assume the host's temporary parse buffers or std::vectors will stay alive after init\_fragment returns.  
> * **Keep plugin\_create and init\_fragment in the setup phase:** Parsing strings and allocating fragment tables happens once at startup—not inside eval(...) during the MD step.  
> * **Validate early and return clear error codes:** Have init\_fragment return \< 0 (and optionally populate a short error buffer or log) if a required fragment option is missing or invalid so the host can abort cleanly before starting MD steps.

---

*User prompt: Yes, but does the plugin need to be compiled using shared data structures then? I want the plugins to be GPL or any license, but the main program is proprietary*

Response: No—a plugin does **not** need to be compiled against your proprietary internal C++ data structures, and keeping the boundary in **plain C (extern "C")** with **plain C structs, pointers/counts, and void\*** is one of the cleanest ways to separate a proprietary host from GPL or third-party plugins.

*(Note: I am not a lawyer and this is architectural guidance rather than formal legal advice—if you have strict GPL/copyleft or commercial licensing questions, have a qualified attorney review your exact linking and distribution model.)*

### **1\. Why Plain C Structs Work Instead of Shared C++ Data Structures**

If your plugin had to include your proprietary C++ headers (Simulation, Topology, AtomArray, templates, classes), two problems happen:

> * **Tight coupling and build friction:** Plugin authors need your internal C++ headers and must match your compiler flags/ABI closely.  
> * **Licensing sensitivity:** Sharing proprietary internal headers and tight C++ template/class coupling can create licensing headaches depending on how code is written and distributed.

Instead, distribute a **small, self-contained C header** (say ext\_force\_abi.h) containing **only**:

> * Plain C struct definitions using standard/fixed-width C types (int, int64\_t, double, const char\*, void\*, function pointers).  
> * No C++ standard library types (std::vector, std::string, std::span), no templates, no virtual methods, and no proprietary host structs.

Because both sides only agree on the layout of those plain C structs and function signatures, **each side builds its own internal data structures independently**:

> * Your **proprietary host** keeps its own C++ SoA arrays, precision policies, and classes (std::vector, Simulation, etc.), and simply passes raw pointers (const double\*, const int\*) and counts (int n\_atoms) into the C struct fields.  
> * A **GPL or custom plugin** copies or reads what it needs into its own internal structs/classes (std::vector, LibTorch/TensorFlow objects, Fortran arrays, etc.) and writes results back into the output pointers/arrays.

### **2\. Practical Rules to Keep the Boundary Clean & Independent**

> 1. **Keep the ABI header minimal and self-contained:** Anyone writing a plugin only needs that one C header—none of your proprietary engine headers.  
> 2. **Avoid passing owning C++ objects or allocator-tied memory across the boundary:** Pass raw data pointers \+ counts for inputs/outputs, and let the plugin allocate/free its own internal state behind void\* (create / destroy).  
> 3. **Be mindful of linking and distribution mechanics:** Dynamically loading a shared library at runtime (dlopen / LoadLibrary) against a well-defined C interface is common in modular software, while static linking or embedding GPL source directly into your proprietary binary raises different licensing considerations—so keep dynamic plugin loading cleanly separated and consult legal counsel if needed.

---

*User prompt: Can you show me a full example?*

Response: Here is a complete, self-contained example tying the pieces together: a **plain C ABI header**, an **example plugin** that maintains its own internal C++ structs and fragment table behind a void\* handle, and a **host driver** that loads the .so once, initializes multiple fragments, and evaluates them across MD steps using its own SoA arrays.

*(This is an architectural code sketch; adapt error handling, unit conversions, and actual ML backend calls to your production engine.)*

### **1\. Shared C ABI Header (ext\_force\_abi.h)**

Distribute **only** this header to plugin authors. It contains plain C types, pointers/counts, and void\*—no C++ containers, templates, or proprietary host headers.

`#ifndef EXT_FORCE_ABI_H`  
`#define EXT_FORCE_ABI_H`

`#include <stddef.h>`  
`#include <stdint.h>`

`#ifdef __cplusplus`  
`extern "C" {`  
`#endif`

`#define EXT_FORCE_ABI_VERSION 1U`

`typedef struct {`  
    `const char* key;`  
    `const char* value;`  
`} ext_kv_t;`

`typedef struct {`  
    `uint32_t abi_version;`  
    `const char* model_path;`  
    `const char* device;        /* e.g., "cpu", "cuda:0", or NULL */`  
    `size_t n_options;`  
    `const ext_kv_t* options;`  
`} ext_plugin_config_t;`

`typedef struct {`  
    `const char* label;         /* optional tag from input file */`  
    `size_t n_atoms;`  
    `const int* atom_indices;   /* indices into full-system SoA arrays */`  
    `double weight;             /* fragment energy/force multiplier */`  
    `size_t n_options;`  
    `const ext_kv_t* options;`  
`} ext_fragment_config_t;`

`/* Creates a plugin instance; returns non-null void* handle on success. */`  
`typedef void* (*ext_create_fn)(const ext_plugin_config_t* cfg);`

`/* Registers a fragment; returns >= 0 fragment ID on success, < 0 on error. */`  
`typedef int (*ext_init_fragment_fn)(void* handle, const ext_fragment_config_t* frag_cfg);`

`/* Evaluates all registered fragments for current coordinates (x, y, z) and`  
 `* 3x3 row-major box_cell, accumulating (+=) into out_energy, out_fx/fy/fz,`  
 `* and 9-element row-major out_virial. Returns 0 on success, != 0 on error. */`  
`typedef int (*ext_eval_fn)(void* handle,`  
                           `size_t n_total_atoms,`  
                           `const double* x,`  
                           `const double* y,`  
                           `const double* z,`  
                           `const double* box_cell,`  
                           `double* out_energy,`  
                           `double* out_fx,`  
                           `double* out_fy,`  
                           `double* out_fz,`  
                           `double* out_virial);`

`/* Optional: inspect a single fragment's last energy contribution by ID. */`  
`typedef int (*ext_get_fragment_energy_fn)(void* handle, int frag_id, double* out_energy);`

`/* Destroys a plugin instance and releases all memory owned by it. */`  
`typedef void (*ext_destroy_fn)(void* handle);`

`#ifdef __cplusplus`  
`}`  
`#endif`

`#endif /* EXT_FORCE_ABI_H */`

### **2\. Example Plugin Implementation (ml\_subset\_plugin.cpp)**

The plugin owns its internal C++ structs (FragmentEntry, PluginState), copies atom\_indices and options during init\_fragment, assigns each fragment an integer frag\_id, and accumulates results in ext\_eval.

`#include "ext_force_abi.h"`

`#include <cstdlib>`  
`#include <cstring>`  
`#include <string>`  
`#include <vector>`

`namespace {`

`struct FragmentEntry {`  
    `int id = -1;`  
    `std::string label;`  
    `std::vector<int> atom_indices;`  
    `double weight = 1.0;`  
    `double scale = 1.0;`  
    `double last_energy = 0.0;`  
`};`

`struct PluginState {`  
    `std::string model_path;`  
    `std::string device;`  
    `std::vector<FragmentEntry> fragments;`

    `// Placeholder for loaded model / backend session / batch scratch buffers.`  
    `bool model_loaded = false;`  
`};`

`const char* find_option(size_t n, const ext_kv_t* opts, const char* target_key) {`  
    `if (!opts) return nullptr;`  
    `for (size_t i = 0; i < n; ++i) {`  
        `if (opts[i].key && std::strcmp(opts[i].key, target_key) == 0) {`  
            `return opts[i].value;`  
        `}`  
    `}`  
    `return nullptr;`  
`}`

`} // namespace`

`extern "C" void* ext_create(const ext_plugin_config_t* cfg) {`  
    `if (!cfg || cfg->abi_version != EXT_FORCE_ABI_VERSION) {`  
        `return nullptr;`  
    `}`

    `auto* state = new (std::nothrow) PluginState{};`  
    `if (!state) return nullptr;`

    `if (cfg->model_path) state->model_path = cfg->model_path;`  
    `if (cfg->device)     state->device = cfg->device;`

    `// Load ML weights / session once here using state->model_path and state->device.`  
    `state->model_loaded = true;`  
    `return static_cast<void*>(state);`  
`}`

`extern "C" int ext_init_fragment(void* handle, const ext_fragment_config_t* frag_cfg) {`  
    `auto* state = static_cast<PluginState*>(handle);`  
    `if (!state || !frag_cfg || !frag_cfg->atom_indices || frag_cfg->n_atoms == 0) {`  
        `return -1;`  
    `}`

    `FragmentEntry frag;`  
    `frag.id = static_cast<int>(state->fragments.size());`  
    `frag.label = frag_cfg->label ? frag_cfg->label : ("frag_" + std::to_string(frag.id));`  
    `frag.atom_indices.assign(frag_cfg->atom_indices, frag_cfg->atom_indices + frag_cfg->n_atoms);`  
    `frag.weight = frag_cfg->weight;`

    `if (const char* scale_str = find_option(frag_cfg->n_options, frag_cfg->options, "scale")) {`  
        `frag.scale = std::strtod(scale_str, nullptr);`  
    `}`

    `state->fragments.push_back(std::move(frag));`  
    `return frag.id;`  
`}`

`extern "C" int ext_eval(void* handle,`  
                        `size_t n_total_atoms,`  
                        `const double* x,`  
                        `const double* y,`  
                        `const double* z,`  
                        `const double* /*box_cell*/,`  
                        `double* out_energy,`  
                        `double* out_fx,`  
                        `double* out_fy,`  
                        `double* out_fz,`  
                        `double* out_virial) {`  
    `auto* state = static_cast<PluginState*>(handle);`  
    `if (!state || !state->model_loaded || !x || !y || !z || !out_energy || !out_fx || !out_fy || !out_fz) {`  
        `return -1;`  
    `}`

    `// In real ML usage, gather coordinates across all fragments in state->fragments,`  
    `// run a batched inference pass, and scatter/accumulate forces & virial.`  
    `for (auto& frag : state->fragments) {`  
        `double frag_e = 0.0;`

        `for (int idx : frag.atom_indices) {`  
            `if (idx < 0 || static_cast<size_t>(idx) >= n_total_atoms) {`  
                `return -2;`  
            `}`  
            `const double factor = frag.weight * frag.scale;`  
            `const double fx_i = -0.01 * x[idx] * factor;`  
            `const double fy_i = -0.01 * y[idx] * factor;`  
            `const double fz_i = -0.01 * z[idx] * factor;`

            `out_fx[idx] += fx_i;`  
            `out_fy[idx] += fy_i;`  
            `out_fz[idx] += fz_i;`  
            `frag_e += 0.005 * (x[idx] * x[idx] + y[idx] * y[idx] + z[idx] * z[idx]) * factor;`

            `if (out_virial) {`  
                `// Example outer-product contribution; apply PBC/minimum-image convention as needed.`  
                `out_virial[0] += x[idx] * fx_i;`  
                `out_virial[4] += y[idx] * fy_i;`  
                `out_virial[8] += z[idx] * fz_i;`  
            `}`  
        `}`

        `frag.last_energy = frag_e;`  
        `*out_energy += frag_e;`  
    `}`

    `return 0;`  
`}`

`extern "C" int ext_get_fragment_energy(void* handle, int frag_id, double* out_energy) {`  
    `auto* state = static_cast<PluginState*>(handle);`  
    `if (!state || !out_energy || frag_id < 0 || static_cast<size_t>(frag_id) >= state->fragments.size()) {`  
        `return -1;`  
    `}`  
    `*out_energy = state->fragments[static_cast<size_t>(frag_id)].last_energy;`  
    `return 0;`  
`}`

`extern "C" void ext_destroy(void* handle) {`  
    `delete static_cast<PluginState*>(handle);`  
`}`

### **3\. Example Host Engine (md\_host.cpp)**

The host keeps its own SoA arrays (x, y, z, fx, fy, fz), loads the shared library once via dlopen/dlsym, creates one plugin handle, registers multiple fragments with per-fragment options, and calls ext\_eval during the step loop.

`#include "ext_force_abi.h"`

`#include <dlfcn.h>`  
`#include <iostream>`  
`#include <string>`  
`#include <vector>`

`struct LoadedPlugin {`  
    `void* dl_handle = nullptr;`  
    `void* instance = nullptr;`  
    `ext_create_fn create = nullptr;`  
    `ext_init_fragment_fn init_fragment = nullptr;`  
    `ext_eval_fn eval = nullptr;`  
    `ext_get_fragment_energy_fn get_fragment_energy = nullptr;`  
    `ext_destroy_fn destroy = nullptr;`

    `~LoadedPlugin() {`  
        `if (instance && destroy) destroy(instance);`  
        `if (dl_handle) dlclose(dl_handle);`  
    `}`  
`};`

`template <typename FnPtr>`  
`bool load_sym(void* dl_handle, const char* name, FnPtr* out_fn) {`  
    `dlerror();`  
    `void* sym = dlsym(dl_handle, name);`  
    `const char* err = dlerror();`  
    `if (err != nullptr || !sym) {`  
        `std::cerr << "Failed to load symbol " << name << ": " << (err ? err : "null") << "\n";`  
        `return false;`  
    `}`  
    `*out_fn = reinterpret_cast<FnPtr>(sym);`  
    `return true;`  
`}`

`bool open_plugin(const std::string& so_path, const ext_plugin_config_t& cfg, LoadedPlugin& out) {`  
    `out.dl_handle = dlopen(so_path.c_str(), RTLD_NOW | RTLD_LOCAL);`  
    `if (!out.dl_handle) {`  
        `std::cerr << "dlopen failed for " << so_path << ": " << dlerror() << "\n";`  
        `return false;`  
    `}`

    `if (!load_sym(out.dl_handle, "ext_create", &out.create) ||`  
        `!load_sym(out.dl_handle, "ext_init_fragment", &out.init_fragment) ||`  
        `!load_sym(out.dl_handle, "ext_eval", &out.eval) ||`  
        `!load_sym(out.dl_handle, "ext_destroy", &out.destroy)) {`  
        `return false;`  
    `}`

    `// Optional symbol lookup`  
    `out.get_fragment_energy = reinterpret_cast<ext_get_fragment_energy_fn>(`  
        `dlsym(out.dl_handle, "ext_get_fragment_energy"));`

    `out.instance = out.create(&cfg);`  
    `if (!out.instance) {`  
        `std::cerr << "ext_create returned null\n";`  
        `return false;`  
    `}`  
    `return true;`  
`}`

`int main() {`  
    `// Host SoA coordinates and forces for 6 atoms`  
    `const size_t n_atoms = 6;`  
    `std::vector<double> x = {0.0, 1.0, 2.0, 5.0, 6.0, 7.0};`  
    `std::vector<double> y = {0.0, 0.5, 0.0, 2.0, 2.5, 2.0};`  
    `std::vector<double> z = {0.0, 0.0, 0.5, 1.0, 1.0, 1.5};`  
    `std::vector<double> fx(n_atoms, 0.0);`  
    `std::vector<double> fy(n_atoms, 0.0);`  
    `std::vector<double> fz(n_atoms, 0.0);`  
    `double box_cell[9] = {20.0, 0.0, 0.0,`  
                          `0.0, 20.0, 0.0,`  
                          `0.0, 0.0, 20.0};`

    `// Suppose the input file specified plugin path, model, and two fragments`  
    `std::vector<ext_kv_t> plugin_opts = {{"precision", "fp32"}};`  
    `ext_plugin_config_t plugin_cfg{`  
        `EXT_FORCE_ABI_VERSION,`  
        `"/path/to/model.pt",`  
        `"cpu",`  
        `plugin_opts.size(),`  
        `plugin_opts.data()`  
    `};`

    `LoadedPlugin plugin;`  
    `if (!open_plugin("./libml_subset_plugin.so", plugin_cfg, plugin)) {`  
        `return 1;`  
    `}`

    `std::vector<int> frag0_atoms = {0, 1, 2};`  
    `std::vector<ext_kv_t> frag0_opts = {{"scale", "1.0"}};`  
    `ext_fragment_config_t frag0_cfg{`  
        `"ligand_a",`  
        `frag0_atoms.size(),`  
        `frag0_atoms.data(),`  
        `1.0,`  
        `frag0_opts.size(),`  
        `frag0_opts.data()`  
    `};`

    `std::vector<int> frag1_atoms = {3, 4, 5};`  
    `std::vector<ext_kv_t> frag1_opts = {{"scale", "0.5"}};`  
    `ext_fragment_config_t frag1_cfg{`  
        `"ligand_b",`  
        `frag1_atoms.size(),`  
        `frag1_atoms.data(),`  
        `1.0,`  
        `frag1_opts.size(),`  
        `frag1_opts.data()`  
    `};`

    `int frag0_id = plugin.init_fragment(plugin.instance, &frag0_cfg);`  
    `int frag1_id = plugin.init_fragment(plugin.instance, &frag1_cfg);`  
    `if (frag0_id < 0 || frag1_id < 0) {`  
        `std::cerr << "Failed to initialize fragments\n";`  
        `return 1;`  
    `}`

    `// Example MD step loop`  
    `for (int step = 0; step < 3; ++step) {`  
        `double total_energy = 0.0;`  
        `double virial[9] = {0.0};`

        `// Zero forces before MM + plugin accumulation`  
        `std::fill(fx.begin(), fx.end(), 0.0);`  
        `std::fill(fy.begin(), fy.end(), 0.0);`  
        `std::fill(fz.begin(), fz.end(), 0.0);`

        `if (plugin.eval(plugin.instance, n_atoms,`  
                        `x.data(), y.data(), z.data(), box_cell,`  
                        `&total_energy, fx.data(), fy.data(), fz.data(), virial) != 0) {`  
            `std::cerr << "ext_eval failed at step " << step << "\n";`  
            `return 1;`  
        `}`

        `double e0 = 0.0, e1 = 0.0;`  
        `if (plugin.get_fragment_energy) {`  
            `plugin.get_fragment_energy(plugin.instance, frag0_id, &e0);`  
            `plugin.get_fragment_energy(plugin.instance, frag1_id, &e1);`  
        `}`

        `std::cout << "Step " << step`  
                  `<< " | E_total=" << total_energy`  
                  `<< " | E_frag0=" << e0`  
                  `<< " | E_frag1=" << e1 << "\n";`  
    `}`

    `return 0;`  
`}`

### **Build Commands (Linux Example)**

`g++ -O3 -fPIC -shared -I. ml_subset_plugin.cpp -o libml_subset_plugin.so`  
`g++ -O3 -I. md_host.cpp -ldl -o md_host`

Notice how **neither** file knows about the other's internal data structures: the host owns its std::vector SoA arrays and calls dlopen/dlsym, while the plugin owns PluginState and std::vector\<FragmentEntry\> behind void\*.

---

*User prompt: What I'm picturing is an input file that lists plugins: plugins: \[ \[ name: "qm" file: libqm.so fragments: \[ \[ name: "frag1", atoms: "@1-20,:3" charge: 0 multiplicity: 1 qmewald: 0 \],*

Response: That input format makes the whole workflow very clear. Your host reads a declarative block defining **plugins** (each with a name, file, and fragments), resolves atom masks/selections (like @1-20,:3) into concrete atom index lists, and passes those down through your C ABI.

Because different plugins—like a QM module (charge, multiplicity, qmewald) versus an ML plugin (model, scale, device)—have **different fragment options**, keeping the C ABI flexible via **key-value options (ext\_kv\_t)** on the host side while letting each plugin parse its own typed parameters internally works nicely here.

### **1\. How Your Input File Maps to the Host and C ABI**

> 1. **Host parses the plugins list:** For each entry (name: "qm", file: libqm.so), the host loads the shared library once (dlopen) and calls the plugin's creation/init function with plugin-level settings (name, options, etc.).  
> 2. **Host resolves atom selections ("@1-20,:3"):** Your host already knows the molecular topology and residue/atom numbering. Resolving @1-20,:3 into a plain const int\* array (and size\_t n\_atoms) inside the host keeps selection syntax out of every plugin.  
> 3. **Host converts fragment fields into key-value pairs:** Fields like charge: 0, multiplicity: 1, and qmewald: 0 can be passed as ext\_kv\_t entries ({"charge", "0"}, {"multiplicity", "1"}, {"qmewald", "0"}) alongside name, n\_atoms, and atom\_indices.  
> 4. **Plugin parses its own typed struct:** Inside libqm.so, init\_fragment reads "charge", "multiplicity", and "qmewald" into a C++ QmFragment struct (int charge \= 0; int multiplicity \= 1; bool qmewald \= false;), returning a frag\_id (0, 1, 2, ...).

### **2\. Example: Parsing a Fragment Block Like Yours in libqm.so**

With the ext\_force\_abi.h layout from earlier, a plugin implementation for your qm example would extract those fragment options like this:

`struct QmFragment {`  
    `int id = -1;`  
    `std::string name;`  
    `std::vector<int> atom_indices; // already resolved by the host from "@1-20,:3"`  
    `int charge = 0;`  
    `int multiplicity = 1;`  
    `bool qmewald = false;`  
    `double last_energy = 0.0;`  
`};`

`struct QmPluginState {`  
    `std::string plugin_name;`  
    `std::vector<QmFragment> fragments;`  
`};`

`static bool parse_bool(const char* s, bool fallback) {`  
    `if (!s) return fallback;`  
    `if (std::strcmp(s, "1") == 0 || std::strcmp(s, "true") == 0 || std::strcmp(s, "yes") == 0) {`  
        `return true;`  
    `}`  
    `if (std::strcmp(s, "0") == 0 || std::strcmp(s, "false") == 0 || std::strcmp(s, "no") == 0) {`  
        `return false;`  
    `}`  
    `return fallback;`  
`}`

`extern "C" int ext_init_fragment(void* handle, const ext_fragment_config_t* cfg) {`  
    `auto* state = static_cast<QmPluginState*>(handle);`  
    `if (!state || !cfg || !cfg->atom_indices || cfg->n_atoms == 0) {`  
        `return -1;`  
    `}`

    `QmFragment frag;`  
    `frag.id = static_cast<int>(state->fragments.size());`  
    `frag.name = cfg->label ? cfg->label : ("frag_" + std::to_string(frag.id));`  
    `frag.atom_indices.assign(cfg->atom_indices, cfg->atom_indices + cfg->n_atoms);`

    `for (size_t i = 0; i < cfg->n_options; ++i) {`  
        `const char* k = cfg->options[i].key;`  
        `const char* v = cfg->options[i].value;`  
        `if (!k || !v) continue;`

        `if (std::strcmp(k, "charge") == 0) {`  
            `frag.charge = std::atoi(v);`  
        `} else if (std::strcmp(k, "multiplicity") == 0) {`  
            `frag.multiplicity = std::atoi(v);`  
        `} else if (std::strcmp(k, "qmewald") == 0) {`  
            `frag.qmewald = parse_bool(v, false);`  
        `}`  
    `}`

    `// Validate physical constraints early (e.g., multiplicity >= 1)`  
    `if (frag.multiplicity < 1) {`  
        `return -2;`  
    `}`

    `state->fragments.push_back(std::move(frag));`  
    `return frag.id;`  
`}`

### **3\. Practical Details When Supporting This Input Syntax**

> * **Keep atom-mask resolution in the host:** Your MD engine owns the topology, atom serial numbers, and residue indices (@1-20,:3). Resolving them to 0-based (or agreed-upon) integer atom indices in the host means every plugin—QM, ML, or Fortran—gets a clean const int\* array.  
> * **Decide how same-named plugins behave:** If an input file lists two entries or if plugins is a list of named blocks, decide whether name (like "qm") is the logical plugin instance name used for logging, energy breakdown, and lookup later.  
> * **Watch for QM/MM boundary / link atoms:** In real QM/MM fragments, "@1-20,:3" may cut across covalent bonds or need link atoms/embedding charges. Decide whether the host supplies only the selected atom indices and handles link atoms/embedding on its side, or passes additional index/charge arrays when needed.

---

*User prompt: When a plugin is loaded, I should be able to query details about its capabilities, like: although the interface is general enough to support virials, does the plugin ACTUALLY IMPLEMENT the virial? Different plugins may require a nonbond list, but different packages implement nonbond lists differently. So, perhaps it should provide some information about if it needs a nonbond list and, if so, what format the nonbond list should be stored as. I have some preliminary information about nonbond lists below provided by another AI model. I want you to consider all the design elements we've discussed in this session, including the nonbond lists and create a new development plan that I can feed to claude to merge into my existing plan. The data from the other AI is shown below. You are assisting with implementing a Machine Learning Interatomic Potential (MLIP) neighbor/nonbonded list adapter across four molecular dynamics engines: OpenMM, GROMACS, LAMMPS, and AMBER. ⚠️ IMPORTANT DISCLAIMER: The technical specifications below represent an unvalidated architectural synthesis of these four MD engines' plugin interfaces. Tensor shapes, index conventions (0-based vs. 1-based Fortran indexing), bitmasks, unit conversions (nm vs. Å), and API signatures MUST be independently validated against the official source code and documentation of the exact engine versions you are targeting before writing production code. Use the following reference architectures when designing data structures and adapter layers: 1\. OpenMM (openmm-torch / custom ForceImpl) \- Native list access: NONE. OpenMM's GPU tile lists (e.g., 32x32 tiles) are private to Platform kernels. \- Inputs received by plugin: Flat particle positions \`(N, 3)\` (units: nm) and box vectors \`(3, 3)\` (units: nm). \- Implementation pattern: Construct a neighbor graph inside the plugin (e.g., via NNPOps CUDA kernels or custom cell-list kernels) producing COO \`edge\_index\` \`\[2, M\]\` (\`int64\`) and periodic \`shifts\` \`\[M, 3\]\` (\`float32\`/\`float64\`). 2\. GROMACS (NNPot TorchScript interface) \- Native list access: YES (when \`pair-cutoff \> 0\` is set in the \`.mdp\` file). GROMACS unpacks its internal NxM cluster Verlet list into PyTorch tensors passed to \`forward(inputs: Dict\[str, Tensor\])\`. \- Key dictionary tensors: \- \`atom-positions\`: \`(N\_nnp, 3)\` float tensor (units: nm) \- \`pairs\`: \`(M, 2)\` \`int64\` tensor of \`(i, j)\` atom index pairs \- \`shifts\`: \`(M, 3)\` float tensor of Cartesian periodic displacement vectors (units: nm), where \`r\_ij \= pos\[j\] \- pos\[i\] \+ shifts\` \- Optional QM/MM tensors: \`mm-positions\` \`(N\_mm, 3)\` and \`mm-charges\` \`(N\_mm,)\` 3\. LAMMPS (C++ \`pair\_style\` / \`ML-IAP\` \`mliappy\`) \- Native list access: YES (zero-copy C++ \`NeighList\` pointers or NumPy/CuPy arrays). \- Request mode: Full neighbor list (\`NeighConst::REQ\_FULL\`). \- Data structure (units: Å in \`metal\`/\`real\` units): \- \`inum\` (\`int\`): count of local central atoms \- \`ilist\` (\`int\[inum\]\`): central atom local indices \`i\` \- \`numneigh\` (\`int\[inum\]\`): neighbor counts per central atom \- \`firstneigh\` (\`int\*\*\`): jagged array where \`firstneigh\[i\]\[0..numneigh\[i\]-1\]\` holds neighbor indices \`j\`. \- Critical implementation rules: \- Always apply \`j \= raw\_j & NEIGHMASK\` to strip LAMMPS 1-2/1-3/1-4 special-bond flag bits from the upper bits of \`j\`. \- Ghost atoms (\`j \>= nlocal\`) are explicitly present in \`atom-\>x\` with periodic boundary shifts already applied to their coordinates (no separate \`shifts\` tensor is used). 4\. AMBER (\`sander\` QM/MM & DeePMD-kit DPRc vs. \`pmemd\`) \- Native list access: PARTIAL (\`sander\` only; \`pmemd.cuda\` 32x16 spatial/Hilbert tile lists are private). \- Implementation pattern in \`sander\`: \- Hooks into the QM/MM subsystem (\`\&qmmm\`, \`\&dprc\`, or \`EXTERN\` interface). \- \`sander\` extracts the ML core atoms (\`nquant\`) and wraps surrounding classical MM atoms within \`qmcut\` using minimum-image conventions around the ML subsystem. \- For C++ library bridges (e.g., DeePMD-kit \`InputNlist\`), \`sander\` converts 1-based Fortran arrays into 0-based C++ \`ilist\`, \`numneigh\`, and \`firstneigh\` arrays over the active QM+MM buffer. \- For external wrappers (\`EXTERN\`), coordinates are passed as unwrapped QM coordinates \`(N\_qm, 3)\` and MM coordinates+charges \`(N\_mm, 4)\` (units: Å). Task: Based on these specifications (and after flagging any version-specific details that require verification), help me design/implement \[INSERT YOUR SPECIFIC GOAL, e.g., "a unified C++/CUDA neighbor list converter class" or "a PyTorch model wrapper"\].*

`Response: # Proposed Development Plan Merge: Capability Queries, Nonbond Lists & Plugin Architecture (For Discussion)`

`> **Note to AI Collaborator (Claude):**`  
`> Treat the items below as a **proposed extension and starting point for discussion** alongside our existing architectural guidelines—not rigid, unbreakable rules. Let's review trade-offs, validate assumptions, and refine interfaces together before locking anything in.`

`---`

`## 1. Plugin Capability Querying (Post-Load Handshake)`  
``After loading a plugin (`dlopen` / `LoadLibrary` and creating a plugin instance handle), the host should be able to query what the plugin actually supports rather than assuming every interface field is implemented:``

`* **Feature / capability flags:** Query whether the plugin implements **virial tensor** evaluation, **per-fragment energy** reporting, **PBC / periodic cell** handling, or **batched multi-fragment** evaluation.`  
``* **Nonbond / neighbor list requirements:** Query whether the plugin **requires a nonbond/neighbor list** (`needs_neighbor_list`), its **cutoff radius** (if applicable), and its **preferred neighbor-list format / indexing / coordinate conventions**.``  
`* **Fallback & validation behavior:** If a plugin reports it does not compute virials, the host can skip or zero/handle virial accumulation accordingly instead of relying on unimplemented outputs; if a required capability or format is unsupported, fail fast at setup time with a clear diagnostic.`

`---`

`## 2. Nonbond / Neighbor List Design & Unvalidated Reference Notes`  
`Different potentials and backends expect different neighbor representations (e.g., pair lists with shifts, jagged neighbor arrays, or self-built lists).`

`* **Host-provided vs. plugin-built:** Allow a plugin to declare whether it wants a neighbor list supplied by the host (in a declared format/convention) or prefers raw coordinates/box vectors so it can build its own neighbor graph/list internally.`  
`* **Explicit contracts:** Whenever a neighbor list crosses the C ABI, specify **index base** (0-based vs. 1-based), **directionality / half vs. full list**, **periodic shift conventions**, **cutoff**, and **physical units** explicitly in the ABI contract.`  
`* **Unvalidated reference notes to verify before adopting:** Below are unvalidated architectural notes from another model summarizing how four external MD engines expose or handle neighbor/nonbond data. **Treat these strictly as unverified hypotheses—validate exact tensor shapes, index bases, bitmasks, units, and API details against the official code/docs of the target engine versions before relying on them:**`  
  ``* **OpenMM (`openmm-torch` / `ForceImpl`):** Reported as having no direct exposure of private GPU tile lists; receives positions and box vectors and may construct COO `edge_index` + periodic `shifts` internally (e.g., via NNPOps or custom cell-list kernels). *Needs verification against target OpenMM / `openmm-torch` version.*``  
  ``* **GROMACS (NNPot TorchScript):** Reported as unpacking cluster Verlet lists into tensors when `pair-cutoff > 0` (`atom-positions`, `pairs`, `shifts`, plus optional `mm-positions` / `mm-charges`). *Needs verification against target GROMACS version.*``  
  ``* **LAMMPS (`pair_style` / `ML-IAP`):** Reported as exposing `NeighList` structures (`inum`, `ilist`, `numneigh`, `firstneigh`), masking special-bond bits (`NEIGHMASK`), with ghost atoms carrying PBC shifts in coordinates. *Needs verification against target LAMMPS version and unit system.*``  
  ``* **AMBER (`sander` vs. `pmemd`):** Reported as having partial access in `sander` QM/MM / `EXTERN` / `InputNlist` bridges (converting 1-based Fortran indexing to 0-based C++ where needed) while `pmemd` GPU tile lists are private. *Needs verification against target AmberTools / `sander` version.*``

`---`

`## 3. Plugin Lifecycle, Multi-Fragment Batching & Input Config`  
``* **Load once per plugin instance + `init_fragment` per fragment:**``  
  ``* Load the shared library once and initialize a plugin handle (`void*` or opaque handle) holding shared backend/model state and reusable scratch/batch buffers—**avoiding global singletons** that collide across multiple uses.``  
  ``* Call `init_fragment` for each fragment using that plugin, returning an integer `frag_id` (and optionally supporting a name/label for setup/logging/lookup).``  
`* **Input-driven configuration:**`  
  ``* Support declarative plugin blocks (e.g., `plugins: [ [ name: "qm", file: libqm.so, fragments: [ [ name: "frag1", atoms: "@1-20,:3", charge: 0, multiplicity: 1, qmewald: 0 ] ] ] ]`).``  
  ``* Have the **host** parse the input file and resolve atom selections (like `"@1-20,:3"`) into concrete index arrays, passing plain C structs, pointers/counts, and key/value options (`key`/`value` pairs) across the `extern "C"` boundary while each plugin parses its own typed options internally.``  
`* **Scale to hundreds of fragments:**`  
  ``* Keep per-fragment metadata lightweight, share heavy weights/buffers within the plugin handle, and batch evaluations across registered fragments inside `eval` rather than making hundreds of tiny unbatched calls.``

`---`

`## 4. Licensing Boundary, Version Isolation & Engine Alignment`  
``* **Proprietary host vs. GPL/third-party plugins:** Keep the C ABI header self-contained with plain C structs, pointers/counts, and `void*` (no proprietary host headers, C++ classes, templates, or STL containers across the ABI) so plugins under GPL or other licenses can be built independently.``  
`* **Pinned ML library conflicts:** When ML backends (PyTorch/LibTorch, TensorFlow, CUDA, Python) have conflicting pinned versions, use **separate out-of-process worker nodes with shared memory / IPC** behind the same C ABI pattern when step latency allows, or dedicated plugin/runtime builds when running a single pinned stack.`  
``* **Core C++ & documentation alignment:** Keep host SoA layout, precision policies, non-allocating inner kernels, and Doxygen + Sphinx (`.rst` / `napoleon`) documentation conventions as working defaults open to revision as implementation and profiling progress.``

`---`

`## Suggested Discussion Topics for Us`  
``1. What capability query struct/functions (`has_virial`, `needs_neighbor_list`, neighbor format enum, units/PBC flags) best fit our C ABI without overcomplicating it?``  
``2. How should neighbor lists (if host-supplied) be represented in plain C structs for batched multi-fragment `eval`?``  
`3. Where should QM/MM boundary/link atoms and periodic boundary shifts be handled (host vs. plugin)?`

---

*User prompt: the input json-like data structure should also apply a mapping between models and MPI processes. For example, the underlying MM calculation performed by the main program may use ranks 1-8, but the QM/MM plugin may use ranks 1-128. If there were multiple QM/MM plugins, they would be run in sequence if their ranks overlapped. Anything can overlap the main program's MM calculation. This also means the plugins should also accept a MPI communicator, if the program is compiled with MPI support. How can I write the plugin interface to support this? Or do I need separate interfaces? Such that plugin author's need to write two implementations of the interface? Or perhaps mpi-support is one of the features I should be able to query from a plugin, and then raise an exception if it only supports serial but it was assigned multiple ranks. Is there any standard yet for supporting openmp/threading with mpi yet with slurm? For example, if a plugin's only level of parallelism was openmp, but the rest of the program was implemented with mpi, then one could potentially be put into a situation where either each mpi rank is padded with unused openmp cpu allocations just so the plugin can use openmp, or one has to abandon openmp parallelization of the plugin so the cpu allocation isn't wasted.*

### **Response: 1\. Designing the Plugin Interface for Rank Mappings & MPI Communicators**

You do **not** need two separate plugin interfaces or force plugin authors to write two implementations. Instead, keep **one C ABI** and make MPI support a **queried capability** paired with an **explicit communicator** (or a sentinel/null communicator when a rank is not part of that plugin's rank subset or when built without MPI).

#### **How Rank Subsets Work in Practice**

Suppose MPI\_COMM\_WORLD has 128 ranks:

> * **Host MM calculation:** Runs on ranks 1..8 (via an MPI\_Comm split/subset containing ranks 1..8, while ranks 0 and 9..127 either sit idle during MM or do other work).  
> * **QM/MM Plugin A:** Assigned ranks 1..128 (e.g., MPI\_COMM\_WORLD or a communicator covering ranks 1..128).  
> * **QM/MM Plugin B:** Also assigned overlapping ranks (say 1..64). Because their rank sets overlap, the host **serializes** eval calls across overlapping plugins on those ranks—running Plugin A's eval to completion on its assigned ranks, then running Plugin B's eval on its assigned ranks.  
> * **Non-overlapping work:** Any work on disjoint rank sets (or overlapping with host MM on ranks 1..8 when MM is done or on other ranks) can be scheduled according to rank membership and barrier/reduction points.

#### **Key C ABI Design Choices**

> 1. **Query capabilities first (ext\_get\_capabilities):** Expose capability flags—such as EXT\_CAP\_MPI, EXT\_CAP\_VIRIAL, EXT\_CAP\_NEIGHBOR\_LIST—so the host knows up front whether a plugin actually supports MPI communication (MPI\_Comm).  
> 2. **Validate rank assignments at setup time:** If the input config assigns multiple ranks (comm\_size \> 1\) to a plugin that does **not** set EXT\_CAP\_MPI, fail immediately during setup (throwing an exception in the C++ host or returning a clear error code) rather than silently running duplicate serial work across ranks. Conversely, if a plugin *is* MPI-capable, pass it a valid MPI\_Comm (created via MPI\_Comm\_split for that plugin's rank list) and MPI\_COMM\_NULL on ranks outside that plugin's rank range.  
> 3. **Avoid raw MPI\_Comm in the C header if the host is compiled without MPI:**  
   * If both host and plugin are compiled with MPI, pass MPI\_Comm (or void\* pointing to an MPI\_Comm / Fortran communicator handle as agreed by the ABI).  
   * Even cleaner for a mixed/optional-MPI C ABI: pass a void\* mpi\_comm\_ptr (pointing to MPI\_Comm when has\_mpi \!= 0, or NULL when serial/no-MPI) alongside int mpi\_rank and int mpi\_size for that plugin's assigned group. That keeps the C ABI header independent of whether \<mpi.h\> is included in every translation unit.

### **2\. Is There a Standard for MPI \+ OpenMP/Threads with Slurm?**

There is **no universal, one-size-fits-all standard** that magically reconfigures static CPU core allocations mid-step between pure-MPI phases and OpenMP-heavy plugin phases. In HPC/Slurm environments, standard practice relies on **Slurm resource allocation \+ process/thread binding** (--ntasks, \--cpus-per-task, \--cpu-bind, OMP\_NUM\_THREADS, OMP\_PLACES, OMP\_PROC\_BIND), alongside MPI thread-safety levels (MPI\_Init\_thread) and **MPI 4.0+ partitioned communication** for overlapping thread and communication work.

#### **Why Your Dilemma Happens (Padding vs. Dropping OpenMP)**

Slurm allocates CPUs at the job/step level (--ntasks × \--cpus-per-task). If your host MM engine scales best with **1 MPI rank per core** (--cpus-per-task=1), while an OpenMP-only plugin wants **8 threads per rank** (--cpus-per-task=8):

> * **Padding with \--cpus-per-task=8 and 1 rank/core:** Leaves 7 cores per rank idle during pure-MPI MM steps (wasting allocation/throughput) unless you oversubscribe ranks on those cores—which can hurt MPI/MM performance due to contention.  
> * **Dropping OpenMP (OMP\_NUM\_THREADS=1):** Avoids idle core padding during MM, but forces the plugin to run single-threaded on each rank.

#### **Practical Ways Teams Handle This in Practice**

> * **Separate Slurm steps / job topologies when phases differ sharply:** If an MPI-heavy phase and a thread/OpenMP-heavy phase have completely different rank-to-core ratios, running them as distinct steps or layouts—or matching \--ntasks and \--cpus-per-task to the dominant bottleneck—is standard Slurm practice.  
> * **Dynamic thread-team sizing (omp\_set\_num\_threads):** When \--cpus-per-task is greater than 1 for a plugin or node-local group, set omp\_set\_num\_threads(...) dynamically inside the plugin/region rather than leaving threads active where they aren't needed, and pin threads cleanly (OMP\_PLACES=cores, OMP\_PROC\_BIND=close).  
> * **MPI thread support & MPI 4.0 partitioned communication:** Initialize MPI with MPI\_Init\_thread (requesting MPI\_THREAD\_FUNNELED, MPI\_THREAD\_SERIALIZED, or MPI\_THREAD\_MULTIPLE depending on how threads interact with MPI). MPI 4.0 introduced **partitioned point-to-point communication** (MPI\_Psend\_init / MPI\_Precv\_init / MPI\_Pready) specifically to let multiple threads populate buffer partitions concurrently and overlap communication with computation—though support and performance tuning vary across MPI distributions.

### **3\. Minimal C ABI Sketch With Capability Query & MPI Communicator**

`#ifndef EXT_FORCE_ABI_H`  
`#define EXT_FORCE_ABI_H`

`#include <stdint.h>`

`#ifdef __cplusplus`  
`extern "C" {`  
`#endif`

`typedef enum {`  
    `EXT_CAP_NONE          = 0U,`  
    `EXT_CAP_VIRIAL        = 1U << 0,`  
    `EXT_CAP_NEIGHBOR_LIST = 1U << 1,`  
    `EXT_CAP_MPI           = 1U << 2,`  
    `EXT_CAP_MULTI_FRAG    = 1U << 3`  
`} ext_capability_flags_t;`

`typedef struct {`  
    `uint32_t capabilities;        /* bitmask of ext_capability_flags_t */`  
    `int needs_neighbor_list;      /* non-zero if host should supply neighbor list */`  
    `int preferred_nlist_format;   /* plugin-defined or agreed format enum */`  
    `double neighbor_cutoff;       /* cutoff distance if needs_neighbor_list != 0 */`  
`} ext_capabilities_t;`

`typedef struct {`  
    `const char* name;`  
    `const char* model_path;`  
    `int has_mpi;                  /* 1 if MPI is active for this instance, 0 otherwise */`  
    `void* mpi_comm_ptr;           /* pointer to MPI_Comm (e.g. &comm), or NULL */`  
    `int group_rank;               /* rank within assigned communicator (0 if non-MPI) */`  
    `int group_size;               /* size of assigned communicator (1 if non-MPI) */`  
`} ext_plugin_init_t;`

`typedef void* (*ext_create_fn)(const ext_plugin_init_t* cfg);`  
`typedef int   (*ext_get_caps_fn)(void* handle, ext_capabilities_t* out_caps);`  
`typedef void  (*ext_destroy_fn)(void* handle);`

`#ifdef __cplusplus`  
`}`  
`#endif`

`#endif /* EXT_FORCE_ABI_H */`

In your C++ host: after create, call get\_caps. If cfg.group\_size \> 1 and (caps.capabilities & EXT\_CAP\_MPI) \== 0, throw an exception or abort initialization immediately with a clear message explaining that the plugin only supports serial/single-rank execution.

**Sources**

> 1. [Hybrid MPI/OpenMP On Slurm \- hwang595/hpc-skill-hub \- GitHub](https://github.com/hwang595/hpc-skill-hub/blob/main/skills/hybrid-mpi-openmp-slurm/README.md)  
> 2. [Implementation and evaluation of MPI 4.0 partitioned](https://sghafoor10.github.io/publications/pdfs/2021/Implementation%20and%20evaluation%20of%20MPI%204.0%20partitioned%20communication%20libraries.pdf)

---

*User prompt: can each force provider run on its own group of MPI ranks? how does an MPI plugin receive its communicator? passing MPI\_Comm as a void\*, or as the Fortran handle, only works if host and plugin are built against the same MPI library*

Response: You hit on a real limitation of passing a raw MPI\_Comm or Fortran handle across a binary boundary: **MPI implementations do not share a single ABI**. For example, MPICH uses typedef int MPI\_Comm; while Open MPI uses typedef struct ompi\_communicator\_t \*MPI\_Comm;, and internal handle representations differ across MPI stacks. (The MPI Forum's C ABI standardization—such as MPI 5.0's MPI\_ABI / libmpi\_abi—is a step toward standardizing this, though on real clusters you still cannot assume a third-party plugin .so was compiled against the exact same MPI library or ABI as your host.)

Yes, each force provider can run on its own subset of MPI ranks—and how you hand off communication depends on whether the plugin **shares the host's MPI library/ABI** or **uses a different/incompatible MPI stack (or runs out-of-process)**.

### **1\. Running Each Force Provider on Its Own Rank Group**

Yes. In MPI, you split communicators (MPI\_Comm\_split or MPI\_Comm\_split\_type / MPI\_Group\_incl \+ MPI\_Comm\_create\_group) so each force provider gets its own subcommunicator covering only the ranks assigned to it in your input config:

> * **Ranks in the provider's group:** Receive a valid subcommunicator (MPI\_Comm) for that provider, with its own group\_rank (0 .. group\_size \- 1\) and group\_size.  
> * **Ranks outside the provider's group:** Are not active participants in that provider's collective calls (and are typically given MPI\_COMM\_NULL or excluded from calling eval for that provider).  
> * **Overlapping vs. disjoint groups:**  
  * If two providers share overlapping ranks, the host executes their eval calls **sequentially** on those ranks so collective operations (MPI\_Allreduce, MPI\_Bcast, etc.) and force/virial accumulation buffers stay deterministic.  
  * If a provider's ranks are disjoint from active work on other ranks, those other ranks can execute their own tasks (like MM or another disjoint plugin) concurrently, syncing only at well-defined force/energy reduction points.

### **2\. Why void\* or Fortran Handles Fail Across Different MPI Libraries**

Your intuition is spot-on:

> * **Different C MPI\_Comm layouts:** Casting \&host\_comm to void\* and dereferencing it as MPI\_Comm inside a plugin only works when both sides use the same MPI\_Comm binary representation (same MPI implementation/ABI).  
> * **Fortran handles (MPI\_Comm\_c2f / MPI\_Comm\_f2c):** Those are MPI library routines tied to a specific MPI implementation and Fortran compiler ABI—not a universal cross-library wire format.  
> * **Two MPI stacks in one process:** Loading a plugin linked against a different MPI library than the host into the same process is dangerous and often fails (conflicting MPI initialization/state, symbol clashes, or invalid communicator handles).

### **3\. Practical Ways to Pass Communicators / Rank Groups Across the Boundary**

Depending on your build and deployment model, there are three realistic patterns:

#### **Pattern A: Same MPI Stack / ABI — Pass MPI\_Comm (or void\* to MPI\_Comm) When Capabilities Match**

When a plugin is built against the same MPI implementation/ABI as the host (for instance, plugins built within the same toolchain/environment or using the MPI Forum C ABI where supported):

> * The host creates a subcommunicator for the plugin's rank list and passes its address (const void\* mpi\_comm\_ptr) along with group\_rank and group\_size.  
> * If the plugin does **not** advertise MPI support (EXT\_CAP\_MPI unset) and group\_size \> 1, the host rejects the config (throws an exception / fails startup).

#### **Pattern B: Incompatible MPI Libraries — Separate Process / Worker Per MPI Stack**

If a third-party or GPL plugin requires a **different MPI library** (or has conflicting MPI/ML dependencies) that cannot safely coexist in-process with the host's MPI stack:

> * Do **not** pass an MPI\_Comm pointer across dlopen into a conflicting MPI runtime.  
> * Instead, launch that plugin/backend in its **own process or worker group** with its own MPI context, and exchange coordinates, rank assignments, energies, forces, and virials via **shared memory / IPC** (or let the host perform any MPI\_COMM\_WORLD / host-side reduction on the returned arrays).

#### **Pattern C: Host-Mediated Reductions (Simplest Fallback for MPI-Unaware or Mixed Plugins)**

Even when a plugin runs across multiple ranks, if you want to keep communicator handling simple:

> * Have the host supply the **rank membership / local atom slice** and collect per-rank outputs into the host's arrays, then let the **host** perform the MPI reduction (MPI\_Allreduce / MPI\_Reduce) on its own MPI\_Comm rather than forcing every plugin to manage MPI communicators directly.

### **4\. Updated C ABI Sketch for Rank Groups & Communicators**

`#ifndef EXT_FORCE_ABI_H`  
`#define EXT_FORCE_ABI_H`

`#include <stddef.h>`  
`#include <stdint.h>`

`#ifdef __cplusplus`  
`extern "C" {`  
`#endif`

`typedef enum {`  
    `EXT_MPI_MODE_NONE     = 0, /* serial / single-rank only */`  
    `EXT_MPI_MODE_COMM_PTR = 1  /* expects pointer to MPI_Comm matching host MPI ABI */`  
`} ext_mpi_mode_t;`

`typedef struct {`  
    `int supports_mpi;          /* 1 if plugin accepts an MPI communicator */`  
    `int mpi_mode;              /* ext_mpi_mode_t */`  
    `int supports_virial;       /* 1 if plugin computes virial tensor */`  
    `int needs_neighbor_list;   /* 1 if host should build/pass neighbor list */`  
    `int preferred_nlist_fmt;   /* agreed neighbor list format code */`  
    `double neighbor_cutoff;    /* cutoff radius if needs_neighbor_list != 0 */`  
`} ext_capabilities_t;`

`typedef struct {`  
    `const char* name;`  
    `const char* model_path;`  
    `int active_on_this_rank;   /* 1 if this rank belongs to the provider's group */`  
    `int group_rank;            /* rank within provider's group (0 if none) */`  
    `int group_size;            /* size of provider's group (1 if none) */`  
    `const void* mpi_comm_ptr;  /* pointer to MPI_Comm when active & MPI enabled, else NULL */`  
`} ext_plugin_init_t;`

`#ifdef __cplusplus`  
`}`  
`#endif`

`#endif /* EXT_FORCE_ABI_H */`

If a plugin has supports\_mpi \== 0 and the input file assigns group\_size \> 1 (or active\_on\_this\_rank across multiple ranks), your host can immediately throw a configuration exception at startup.

**Sources**

> 1. [9.4. ABI compatibility to previous versions of Open MPI](https://docs.open-mpi.org/en/main/building-apps/abi-compatibility.html)

---

