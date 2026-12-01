# Architecture & Coding Guidelines — Amber/AmberTools rewrite (working draft)

**Status:** working draft for discussion. Nothing here is decided unless a
section says so.

**Purpose of the rewrite (operator, 2026-11-29):** "The purpose of the rewrite
is to create a fresh code base that better supports GPU acceleration, QM/MM,
machine learning models, and composite systems composed of multiple MM, QM, and
machine learning regions that can interact with each other."

## How to read this document

- **Draft** blocks are the operator's original guidelines, kept word for word
  and only regrouped by topic.
- **Proposal (Gemini)** blocks are another AI model's proposals, supplied by the
  operator on 2026-12-01 for discussion; kept word for word and split by topic.
  Like the notes, they are input to discuss, not decisions.
- **Notes (Claude)** blocks are one reviewer's comments and proposals (Claude's).
  They are not recommendations to adopt: form your own view.
- **❓ Qn** marks an open question. Every open question is also listed in the
  [Open questions register](#open-questions-register) at the end, with its status
  (`OPEN`, `AGREED`, `CONFLICT`, `RESOLVED`, `DEFERRED`; see
  [COORDINATING.md](COORDINATING.md)) and who has answered it.
- **Options with keys** (for example `Q8-A`) are listed under the questions that are
  real choices. Open-ended questions have no options.
- Contributors answer the questions through each round's GitHub form (see the
  [README](../README.md)); their answers are collected in `rounds/<round>/`, not
  written into this document. Between rounds the coordinator records here the
  positions on questions still in `CONFLICT`, the group call's decisions, and the
  outcome of each idea.

The original guidelines carry this note, which applies to the whole document:

> **Note to AI Collaborator (Claude):**
> The guidelines below represent our current architectural starting points and design preferences for a C++/GPU molecular dynamics (MD) package supporting QM/MM. **Treat these as defaults to guide implementation and architectural discussion—not rigid, unbreakable laws.** Whenever a specific kernel, interface, or physical model warrants a different trade-off (e.g., register pressure, memory bandwidth, API ergonomics, or compiler behavior), flag it and discuss the alternatives before locking in an approach.

---

## 1. Project context and goals

**Draft:**

* **Domain:** Molecular Dynamics (MD) with QM/MM (Quantum Mechanics / Molecular Mechanics) support, including semiempirical methods (e.g., MNDO/d, PM3).
* **Execution Targets:** Dual CPU and GPU (CUDA/HIP) support, built across multiple executable configurations combining hardware backends and numerical precision models.
* **Licensing & Modularity:** Proprietary core MD engine with support for external plugins (such as GPL-licensed QM modules) loaded dynamically at runtime.

**Notes (Claude):** The stated purpose goes beyond QM/MM: several MM, QM and ML
regions that interact. Most of the rest of this draft is about kernels and data
layout. The parts that will be hardest to change later sit above that level:
how regions are described and coupled (§2), long-range electrostatics with
embedded regions (§9), and how ML models are connected (§10). These should be
designed before the kernel rules are applied.

- ❓ **Q1 Users and use cases.** Who are the first users, and which three or
  four simulations must the first release run? For example: plain
  biomolecular MD at pmemd.cuda speed, QM/MM free-energy work, ML/MM
  simulations. The answer sets priorities for everything below.
- ❓ **Q2 Scale target.** Single-GPU throughput (like pmemd.cuda), multi-GPU on
  one node, or multi-node domain decomposition? This changes neighbor lists,
  communication, and how regions spread across devices.
  Options (answer with one key, or "Other" in your own words):
  - **Q2-A** Single GPU: maximize throughput on one GPU (like pmemd.cuda).
  - **Q2-B** Several GPUs in one node.
  - **Q2-C** Multi-node domain decomposition (MPI across nodes).
  - **Q2-D** Single GPU first, with data structures designed so that B or C can be added later.

---

## 2. System model: regions and coupling (new section)

**Notes (Claude):** This is the core architectural question for "composite
systems composed of multiple MM, QM, and machine learning regions". Proposal:
describe a simulation as a **region graph**.

- A **region** is a set of atoms with one model (an MM force field, a QM method,
  an ML potential), its precision policy, and the device it runs on.
- A **coupling** is an edge between two regions with a coupling scheme, for
  example:
  - mechanical embedding: the regions see each other only through MM terms;
  - electrostatic embedding: the MM charges enter the QM or ML Hamiltonian;
  - polarizable embedding;
  - additive vs subtractive (ONIOM-style) energy composition.
- A **boundary** is a set of rules for covalent bonds cut between regions:
  link atoms, charge redistribution, which bonded MM terms are kept or
  removed.
- **Force composition** is explicit: who writes which force buffer, in what
  order, and whether each contribution overwrites (`=`) or accumulates (`+=`).
  This extends the draft's accumulation rule (§5) to whole regions.

Open questions:

- ❓ **Q3 Coupling schemes in scope.** Which coupling schemes are required
  (mechanical, electrostatic, polarizable; additive, subtractive)? Which can
  come later?
- ❓ **Q4 Double counting.** Who prevents double counting at boundaries: the
  coupling object, or each region's model?
  Options (answer with one key, or "Other" in your own words):
  - **Q4-A** The coupling object between two regions removes double-counted terms.
  - **Q4-B** Each region's model removes the terms it shares with its neighbours.
  - **Q4-C** A separate boundary component, shared by the couplings, owns all boundary corrections.
- ❓ **Q5 Region ↔ device mapping.** Can two regions run on different devices
  (for example, QM on CPU while MM runs on GPU), and who schedules the overlap?
- ❓ **Q6 Can regions change during a run?** For example, adaptive QM/MM
  where atoms enter or leave the QM region. This decides whether region masks
  are fixed at setup or rebuilt during a run.
  Options (answer with one key, or "Other" in your own words):
  - **Q6-A** Regions are fixed at setup for the whole run.
  - **Q6-B** Regions can change during a run (adaptive QM/MM) from the first release.
  - **Q6-C** Fixed in the first release, with data structures designed so adaptive regions can be added later.

---

## 3. Execution model: backends, streams and scheduling (new section)

**Notes (Claude):**

- Decide how one MD step is scheduled across regions and devices: one CUDA/HIP
  stream per region, or a task graph (CUDA graphs).
- QM and ML work is often much more expensive per atom than MM. Overlapping
  them (MM kernels running while the QM SCF runs on the CPU) can matter more
  than any single kernel optimization.
- ❓ **Q7 Portability layer.** Separate CUDA and HIP code, one source through
  HIP, or a portability layer (Kokkos, SYCL)? This affects every kernel.
  Options (answer with one key, or "Other" in your own words):
  - **Q7-A** Separate CUDA and HIP code.
  - **Q7-B** One source in HIP (compiled for both NVIDIA and AMD).
  - **Q7-C** A portability layer: Kokkos.
  - **Q7-D** A portability layer: SYCL.

---

## 4. Data structures and memory layout

**Draft:**

* **Favor Structure of Arrays (SoA) over Array of Structures (AoS):** Store particle properties in separate contiguous arrays (`x, y, z, vx, vy, vz, fx, fy, fz, q`) rather than arrays of fat `Atom` objects. This improves GPU memory coalescing and CPU SIMD vectorization.
* **Keep Classes at the Orchestration Layer:** Use C++ classes to manage simulation lifecycle, buffer ownership, and high-level components (`Simulation`, `Integrator`, `SemiempiricalModel`), while keeping inner numerical kernels operating on flat arrays/views.
* **Separate Indexing & Execution Spaces:**
  * Maintain distinct index lists/masks for QM atoms, active/boundary MM atoms, and link atoms to avoid unnecessary full-system copies.
  * Keep host (CPU) and device (GPU) buffer ownership explicit so host pointers are never accidentally dereferenced in device kernels.

**Notes (Claude):** Agreed. Two additions:

- Generalize "QM atoms / MM atoms / link atoms" to per-region index lists
  (§2), so a third or fourth region needs no new special case.
- Consider a small typed wrapper for device pointers (for example
  `DevicePtr<T>` vs `HostPtr<T>`), so the compiler catches a host pointer passed
  to a device kernel. That turns the draft's rule into something the compiler
  checks.

---

## 5. Function signatures and granularity

**Draft:**

* **Non-Allocating Compute Kernels:** For functions that do not allocate, resize, or own memory, prefer C-style array arguments (`size_t n` + typed raw pointers `const T*` / `T*`, or lightweight non-owning views like `std::span` in C++-only code) rather than `std::vector`.
* **Container Ownership in Host/Setup Layers:** Reserve `std::vector` and owning wrappers for topology parsing, initialization, and host-side state management.
* **Explicit Accumulation Semantics:** Clearly document and name whether force/energy arrays are overwritten (`=`) or accumulated (`+=`), especially where QM/MM forces add onto classical MM forces.
* **Kernel Granularity (Fuse vs. Split):**
  * **Fuse** operations that share input reads and parallelism patterns when doing so avoids redundant global memory round-trips or launch overhead without exhausting registers.
  * **Split** operations that have distinct memory access patterns, different frequencies, or high register pressure that reduces GPU occupancy.
  * Inline small math helpers (e.g., distance/PBC utilities) inside coarser loops/kernels; validate fusion/splitting decisions with hardware profilers rather than guessing.

**Notes (Claude):** Agreed. Suggestion: make the accumulation rule part of each
function's name or signature (for example `accumulate_forces(...)` vs
`compute_forces(...)`), not only its documentation.

---

## 6. Precision control across builds

**Draft:**

* **Separate Types by Numerical Role:** Distinguish between:
  * **Storage type** (`CoordT`, `ForceT`): e.g., `double`, `float`, or scaled fixed-point integers (`int64_t`).
  * **Working/math type** (`MathT`): intermediate calculations inside kernels.
  * **Accumulator type** (`AccT`): wide types (such as `double` or `int64_t`) for summing forces, energies, and virials to avoid overflow and precision loss.
* **Compile-Time Precision Policies:** Drive build-specific precision combinations (e.g., CPU `fp64` vs. GPU fixed-point with `double` accumulate) via precision-policy structs/traits selected per executable.
* **Do Not Over-Template the Codebase:**
  * Template **only** low-level numerical kernels and reusable array-conversion helpers.
  * Keep I/O, parsers, step orchestration, and plugin boundaries **non-templated** to protect compile times and readability.
* **Convert at Phase Boundaries, Not Per Kernel:** Avoid wrapping every individual kernel in type-conversion boilerplate. Convert `double` state into precision-specific working buffers once at the start of a compute phase, run all kernels in that phase natively, and accumulate results back to `double` at phase exit.

**Notes (Claude):**

- Precision may differ **per region**, not only per executable. ML potentials
  usually run in `float32`; QM SCF needs `float64`; MM may use fixed point.
  The precision policy may have to belong to a region (§2), with conversion at
  the region boundary, which is the draft's "convert at phase boundaries" rule
  applied to regions.
- ❓ **Q8 Determinism.** Should runs be bit-reproducible, as pmemd.cuda's
  fixed-point accumulation gives? Make it an explicit goal or an explicit
  non-goal, because it constrains every reduction.
  Options (answer with one key, or "Other" in your own words):
  - **Q8-A** Determinism is a goal: identical input, build and hardware give bit-identical results.
  - **Q8-B** Determinism is a goal only for a reference build (for example CPU float64 or fixed point); fast builds may differ.
  - **Q8-C** Determinism is a non-goal; results agree within stated tolerances.
- ❓ **Q9 Precision per region or per executable?** If per region, the number
  of compiled combinations grows (see Q16).
  Options (answer with one key, or "Other" in your own words):
  - **Q9-A** Precision is chosen per executable (build).
  - **Q9-B** Precision is chosen per region, at run time or at setup.
  - **Q9-C** Per executable for MM; per region only for QM and ML regions.

---

## 7. Algorithm dispatch: `if constexpr`, function pointers, inheritance

**Draft:**

* **Compile-Time Variants (`if constexpr` / Template Parameters):** Use `enum` or `bool` template parameters with `if constexpr` instead of `#ifdef` preprocessor blocks when two algorithm variants share most of their loop structure and differ in small, localized ways. Write separate functions (sharing small math helpers) if loop structure or memory access diverges significantly.
* **Coarse Runtime Dispatch (`switch` or Function Pointers):** Select integrators (e.g., Velocity Verlet vs. Langevin) or step modes **once per step or phase**, never inside inner per-atom loops.
* **Class Inheritance (`virtual`):** Use runtime inheritance for extensible families of stateful, coarse-grained models—such as semiempirical QM methods (`MNDO/d`, `PM3`, `AM1`)—where virtual dispatch occurs once per MD step or SCF cycle, while inner matrix/integral loops execute in non-virtual array/BLAS/GPU routines.

**Notes (Claude):** Agreed. The region model (§2) is a natural place for the
`virtual` interface: one `Region` or `Model` interface (compute energy and
forces for my atoms, given coupling inputs), with MM, QM and ML implementations
behind it, dispatched once per step.

---

## 8. Plugin architecture and the licensing boundary

**Draft:**

* **Pure C (`extern "C"`) ABI Boundary:** Never expose C++ standard library containers (`std::vector`, `std::string`), exceptions, templates, or vtables across shared-library plugin boundaries.
* **Opaque Handles & Explicit Contracts:**
  * Manage internal C++ plugin state behind opaque handle pointers (`create` / `destroy` functions).
  * Load plugins dynamically at runtime (`dlopen`/`dlsym` or `LoadLibrary`/`GetProcAddress`).
  * Explicitly document buffer ownership, physical units (e.g., Bohr vs. Ångström, Hartree vs. kcal/mol), precision/types, and whether pointers reside in host or device memory.

**Notes (Claude):**

- The plugin interface should carry, from the start:
  - device pointers and the CUDA/HIP **stream** to run on, so a GPU plugin
    never bounces data through the host;
  - an explicit synchronization contract (who waits for whom);
  - error codes and an error-message query (exceptions cannot cross a C
    interface);
  - a version number for the interface, checked at load time.
- ❓ **Q10 Licensing (needs legal advice, not only architecture).** Whether
  loading GPL plugins at run time keeps a proprietary core legally separate is
  disputed. The FSF's position is that plugins sharing data structures with the
  host can form a combined work. Get an answer before relying on this design.
  This note is not legal advice.

**Proposal (Gemini):**

> **1. Plugin Capability Querying (Post-Load Handshake)**
> After loading a plugin (`dlopen` / `LoadLibrary` and creating a plugin instance handle), the host should be able to query what the plugin actually supports rather than assuming every interface field is implemented:
>
> * **Feature / capability flags:** Query whether the plugin implements **virial tensor** evaluation, **per-fragment energy** reporting, **PBC / periodic cell** handling, or **batched multi-fragment** evaluation.
> * **Nonbond / neighbor list requirements:** Query whether the plugin **requires a nonbond/neighbor list** (`needs_neighbor_list`), its **cutoff radius** (if applicable), and its **preferred neighbor-list format / indexing / coordinate conventions**.
> * **Fallback & validation behavior:** If a plugin reports it does not compute virials, the host can skip or zero/handle virial accumulation accordingly instead of relying on unimplemented outputs; if a required capability or format is unsupported, fail fast at setup time with a clear diagnostic.
>
> **3. Plugin Lifecycle, Multi-Fragment Batching & Input Config**
>
> * **Load once per plugin instance + `init_fragment` per fragment:**
>   * Load the shared library once and initialize a plugin handle (`void*` or opaque handle) holding shared backend/model state and reusable scratch/batch buffers—**avoiding global singletons** that collide across multiple uses.
>   * Call `init_fragment` for each fragment using that plugin, returning an integer `frag_id` (and optionally supporting a name/label for setup/logging/lookup).
> * **Input-driven configuration:**
>   * Support declarative plugin blocks (e.g., `plugins: [ [ name: "qm", file: libqm.so, fragments: [ [ name: "frag1", atoms: "@1-20,:3", charge: 0, multiplicity: 1, qmewald: 0 ] ] ] ]`).
>   * Have the **host** parse the input file and resolve atom selections (like `"@1-20,:3"`) into concrete index arrays, passing plain C structs, pointers/counts, and key/value options (`key`/`value` pairs) across the `extern "C"` boundary while each plugin parses its own typed options internally.
> * **Scale to hundreds of fragments:**
>   * Keep per-fragment metadata lightweight, share heavy weights/buffers within the plugin handle, and batch evaluations across registered fragments inside `eval` rather than making hundreds of tiny unbatched calls.
>
> **4. Licensing Boundary, Version Isolation & Engine Alignment**
>
> * **Proprietary host vs. GPL/third-party plugins:** Keep the C ABI header self-contained with plain C structs, pointers/counts, and `void*` (no proprietary host headers, C++ classes, templates, or STL containers across the ABI) so plugins under GPL or other licenses can be built independently.
> * **Pinned ML library conflicts:** When ML backends (PyTorch/LibTorch, TensorFlow, CUDA, Python) have conflicting pinned versions, use **separate out-of-process worker nodes with shared memory / IPC** behind the same C ABI pattern when step latency allows, or dedicated plugin/runtime builds when running a single pinned stack.
> * **Core C++ & documentation alignment:** Keep host SoA layout, precision policies, non-allocating inner kernels, and Doxygen + Sphinx (`.rst` / `napoleon`) documentation conventions as working defaults open to revision as implementation and profiling progress.

**Notes (Claude) on the Gemini proposal:**

- **Capabilities complement the interface version** (above): the version says
  which functions exist; the capabilities say which optional outputs a plugin
  fills (virial, per-fragment energies, periodic cells, batching). One way to
  keep this small: a single struct the plugin fills once at load, whose first
  field is its own size, so later versions can add fields without breaking old
  plugins.
- **Fragments fit the region graph (§2):** one plugin instance per model, one
  fragment per region using it, `frag_id` as the region's handle. Batching many
  fragments in one `eval` call ties into who schedules the work (Q5).
- **Missing capabilities:** a host fallback is only safe where one is defined;
  for example, no virial means no constant-pressure run with that plugin, so the
  host should refuse such a run at setup rather than silently use a zero virial.
- **Selections resolved by the host:** `"@1-20,:3"` is Amber mask syntax; the
  host owning it keeps one selection language for every plugin (and depends on
  Q13's input decision).
- **Out-of-process workers** cost a copy and a synchronization each step, and
  lose zero-copy GPU passing (§10) unless device memory is shared between
  processes (CUDA IPC). They also change how many executables are needed (Q16).
- **Licensing:** a self-contained C header makes separate builds possible; it
  does not by itself settle Q10.
- ❓ **Q18 Capability query.** How does the host learn what a plugin supports?
  Options (answer with one key, or "Other" in your own words):
  - **Q18-A** One versioned struct of capability fields, filled by the plugin once at load.
  - **Q18-B** A query function the host calls by name (key → value), for any capability.
  - **Q18-C** A fixed struct for the core capabilities plus a key/value query for extensions.
- ❓ **Q19 Conflicting ML runtime versions.** When two ML backends need
  different pinned versions of PyTorch, TensorFlow, CUDA or Python, how do they
  run in one simulation?
  Options (answer with one key, or "Other" in your own words):
  - **Q19-A** Out-of-process workers (shared memory / IPC) behind the same plugin interface.
  - **Q19-B** One build per pinned stack; a simulation uses only plugins from that stack.
  - **Q19-C** Both, chosen per plugin (in-process by default, a worker when versions conflict).

---

## 9. Long-range electrostatics with embedded regions (new section)

**Notes (Claude):** How PME (Ewald summation) interacts with QM charges, ML
charges or a polarizable region is one of the hardest couplings between physics
and architecture. It affects the data layout (which charges PME sees, and when
they are updated within a step) and the step schedule.

- ❓ **Q11 QM/ML regions under PME.** Do QM or ML regions take part in PME
  (QM/MM-Ewald, as sander does), use a cutoff, or both as options?
  Options (answer with one key, or "Other" in your own words):
  - **Q11-A** QM and ML regions take part in PME (Ewald embedding, as in sander's QM/MM-Ewald).
  - **Q11-B** QM and ML regions see MM charges only within a cutoff.
  - **Q11-C** Both, as an option chosen per run.

---

## 10. Machine-learning model integration (new section)

**Notes (Claude):**

- **Inference runtime:** LibTorch/TorchScript, an ahead-of-time compiled model,
  or JAX/XLA. Running Python inside the MD loop is usually too slow for
  production.
- **Zero-copy data passing** on the GPU (for example through DLPack), on the
  engine's stream (§8).
- **Neighbor lists:** whether the ML model builds its own or uses the engine's
  list in a shared format.
- **Precision:** usually `float32` (see §6).
- ❓ **Q12 Which ML model families come first** (MACE, DeePMD/qdpi, ANI/AIMNet,
  others), and through which runtime?

**Proposal (Gemini):**

> **2. Nonbond / Neighbor List Design & Unvalidated Reference Notes**
> Different potentials and backends expect different neighbor representations (e.g., pair lists with shifts, jagged neighbor arrays, or self-built lists).
>
> * **Host-provided vs. plugin-built:** Allow a plugin to declare whether it wants a neighbor list supplied by the host (in a declared format/convention) or prefers raw coordinates/box vectors so it can build its own neighbor graph/list internally.
> * **Explicit contracts:** Whenever a neighbor list crosses the C ABI, specify **index base** (0-based vs. 1-based), **directionality / half vs. full list**, **periodic shift conventions**, **cutoff**, and **physical units** explicitly in the ABI contract.
> * **Unvalidated reference notes to verify before adopting:** Below are unvalidated architectural notes from another model summarizing how four external MD engines expose or handle neighbor/nonbond data. **Treat these strictly as unverified hypotheses—validate exact tensor shapes, index bases, bitmasks, units, and API details against the official code/docs of the target engine versions before relying on them:**
>   * **OpenMM (`openmm-torch` / `ForceImpl`):** Reported as having no direct exposure of private GPU tile lists; receives positions and box vectors and may construct COO `edge_index` + periodic `shifts` internally (e.g., via NNPOps or custom cell-list kernels). *Needs verification against target OpenMM / `openmm-torch` version.*
>   * **GROMACS (NNPot TorchScript):** Reported as unpacking cluster Verlet lists into tensors when `pair-cutoff > 0` (`atom-positions`, `pairs`, `shifts`, plus optional `mm-positions` / `mm-charges`). *Needs verification against target GROMACS version.*
>   * **LAMMPS (`pair_style` / `ML-IAP`):** Reported as exposing `NeighList` structures (`inum`, `ilist`, `numneigh`, `firstneigh`), masking special-bond bits (`NEIGHMASK`), with ghost atoms carrying PBC shifts in coordinates. *Needs verification against target LAMMPS version and unit system.*
>   * **AMBER (`sander` vs. `pmemd`):** Reported as having partial access in `sander` QM/MM / `EXTERN` / `InputNlist` bridges (converting 1-based Fortran indexing to 0-based C++ where needed) while `pmemd` GPU tile lists are private. *Needs verification against target AmberTools / `sander` version.*

**Notes (Claude) on the Gemini proposal:**

- This sharpens the neighbor-list bullet above. The four engine notes are
  unverified and stay marked so; they belong with the prior art (§17) once
  someone checks them against the engines' code.
- **One index base inside the engine** (0-based), converted only at file input
  and output, removes a class of plugin bugs; the contract then states it once.
- Who handles QM/MM link atoms and periodic images interacts with Q4 (double
  counting at boundaries): if the host places link atoms and images, every
  plugin sees the same boundary.
- ❓ **Q20 Neighbor lists across the plugin interface.**
  Options (answer with one key, or "Other" in your own words):
  - **Q20-A** The host always supplies one documented neighbor-list format.
  - **Q20-B** Plugins always build their own lists from positions and the periodic box.
  - **Q20-C** Each plugin declares which it wants: the host's list (in the documented format) or positions and box.
- ❓ **Q21 Link atoms and periodic images.** Who places QM/MM link atoms and
  supplies periodic images or shifts to a plugin?
  Options (answer with one key, or "Other" in your own words):
  - **Q21-A** The host (the coupling or boundary component of §2) places link atoms and supplies images or shifts.
  - **Q21-B** Each plugin handles its own link atoms and periodic images.
  - **Q21-C** The host by default; a plugin may declare that it handles them itself.

---

## 11. Input, output and compatibility (new section)

**Notes (Claude):** One of the biggest scope decisions, and the one users will
notice most.

- ❓ **Q13 Existing Amber files.** Read parm7/prmtop, rst7/inpcrd and NetCDF
  trajectories as they are? Keep the mdin namelist input, or design a new
  input format (with a converter)?
  Options (answer with one key, or "Other" in your own words):
  - **Q13-A** Read existing Amber files (parm7, rst7, NetCDF) and keep the mdin namelist input.
  - **Q13-B** Read existing Amber files; new input format, with a converter from mdin.
  - **Q13-C** New file formats only, with converters from the existing Amber formats.
- ❓ **Q14 Ecosystem.** What must keep working with ParmEd, AmberTools and
  ffpopt?
- **Units:** one internal unit system, converted only at input/output and at
  plugin boundaries. The draft mentions units only for plugins (§8).

---

## 12. Workflow, configuration and scripting

**Draft:**

* **Separate Authoring from Execution:** If building a visual or node/dataflow-style workflow builder (similar to ComfyUI), use it to generate validated input configurations, execution schedules, or build/code configurations—not as a per-step node interpreter inside the MD inner loop.

**Notes (Claude):** Agreed.

- ❓ **Q15 A Python API?** An OpenMM-style scripting interface would shape the
  orchestration layer (§4), so decide early whether there is one and how much
  it controls.
  Options (answer with one key, or "Other" in your own words):
  - **Q15-A** A full Python API that can drive a simulation step by step (OpenMM-style).
  - **Q15-B** Thin Python bindings for setup and analysis only; the engine runs from an input file.
  - **Q15-C** No Python API in the first release; designed so one can be added.

---

## 13. Correctness, testing and reproducibility (new section)

**Notes (Claude):**

- Keep a **CPU `float64` reference implementation** as the oracle that every
  other backend and precision policy is tested against, with stated tolerances
  per policy.
- **Regression against today's Amber:** the same energy terms as sander and
  pmemd, to stated digits, on a standard test set of systems.
- **Finite-difference force checks** for every new model and coupling scheme.
- **Energy conservation (NVE drift)** as a long-run test per precision policy.

---

## 14. Build, portability and CI (new section)

**Notes (Claude):**

- Build system: CMake is the usual choice for CUDA/HIP C++ projects.
- ❓ **Q16 Executable matrix.** How many executables (backend × precision ×
  plugin set)? Each one multiplies the build and test matrix. Per-region
  precision (Q9) would multiply it further.
- CI needs GPU runners (NVIDIA, and AMD if HIP is a target) to run the
  reference comparisons in §13.

---

## 15. Cross-cutting concerns (new section)

**Notes (Claude):**

- **Checkpoint and restart:** exact restart (bitwise, if Q8 says determinism
  is a goal) across all regions, including QM wavefunction guesses and
  ML model state.
- **Error handling:** one error model across GPU kernels, plugins (error codes,
  §8) and the orchestration layer.
- **Logging and profiling hooks:** per-region timing from the start, because
  choosing between overlap and fusion (§3, §5) needs measurements.

---

## 16. Documentation standards

**Draft:**

* **C++ Headers & C ABI Interfaces:** Document public structs, classes, functions, template parameters, units, and preconditions using standard **Doxygen** comments (`/** ... */` or `///`) with `@param`, `@tparam`, `@return`, and `@note`/`@warning` tags so **Breathe/Doxygen** can extract clean XML for Sphinx.
* **Python Tooling / Wrappers (if applicable):** Use a single consistent docstring convention (Google or NumPy style) compatible with `sphinx.ext.napoleon`.
* **Narrative & Theory Documentation:** Write guides, architecture notes, and equations in **reStructuredText (`.rst`)** using native Sphinx directives (`.. code-block::`, `.. math::`, `.. note::`).

**Notes (Claude):** Agreed. Suggestion: every public function documents its
units and its accumulation semantics (§5) as required fields, not optional
notes.

---

## 17. Prior art worth studying (new section)

**Notes (Claude):** For specific design choices, not to copy wholesale:

- **OpenMM:** plugin model, platform abstraction, Python API.
- **LAMMPS:** the ML-IAP and KOKKOS packages (ML coupling, portability layer).
- **GROMACS:** GPU task scheduling, fixed-point reductions.
- **CP2K and sander's QM/MM:** embedding schemes, QM/MM-Ewald.
- **DeePMD's LAMMPS interface and OpenMM-Torch:** how ML models connect to an
  MD engine.
- **pmemd.cuda:** fixed-point accumulation and determinism (the baseline the
  rewrite will be measured against).

---

## 18. Proposed phased roadmap (new section)

**Notes (Claude):** A thin end-to-end slice first, each phase proving one part
of the architecture before the next builds on it:

1. **MM only:** plain MD with PME on one GPU, matching pmemd energies and
   throughput on the regression set (§13).
2. **One QM region:** one semiempirical method, electrostatic embedding.
3. **One ML region:** one model family through one runtime (§10).
4. **Composites:** several regions with the coupling schemes chosen in Q3.

- ❓ **Q17 Roadmap.** Is this phase order right, and what is the first
  milestone's acceptance test?

---

## Additional comments and ideas

Contributors' comments and ideas for the next round come from the last box of each
round's form, not from this document. After each round the coordinator collects them
in the round's `SYNTHESIS.md`, and the group call decides what happens to each one (a new
question, a proposed edit, or "considered, no action"); `MEETING.md` records it.

_No entries yet._

---

## Open questions register

| Id | Question | Section | Status | Answered by |
|----|----------|---------|--------|-------------|
| Q1 | Who are the first users, and which simulations must the first release run? | §1 | OPEN | |
| Q2 | Scale target: single GPU, multi-GPU, or multi-node? | §1 | OPEN | |
| Q3 | Which coupling schemes are required first? | §2 | OPEN | |
| Q4 | Who prevents double counting at boundaries? | §2 | OPEN | |
| Q5 | Can regions run on different devices, and who schedules the overlap? | §2 | OPEN | |
| Q6 | Can regions change during a run (adaptive QM/MM)? | §2 | OPEN | |
| Q7 | Portability layer: CUDA+HIP, HIP only, Kokkos, or SYCL? | §3 | OPEN | |
| Q8 | Determinism: goal or non-goal? | §6 | OPEN | |
| Q9 | Precision per region or per executable? | §6 | OPEN | |
| Q10 | Licensing of runtime-loaded GPL plugins (legal advice) | §8 | OPEN | |
| Q11 | QM/ML regions under PME, cutoff, or both? | §9 | OPEN | |
| Q12 | Which ML model families and runtime come first? | §10 | OPEN | |
| Q13 | Existing Amber file formats and mdin input? | §11 | OPEN | |
| Q14 | What must keep working with ParmEd, AmberTools, ffpopt? | §11 | OPEN | |
| Q15 | A Python API, and how much does it control? | §12 | OPEN | |
| Q16 | How many executables (backend × precision × plugins)? | §14 | OPEN | |
| Q17 | Is the phase order right; what is milestone 1's acceptance test? | §18 | OPEN | |
| Q18 | Capability query: struct, key/value query, or both? | §8 | OPEN | |
| Q19 | Conflicting ML runtime versions: workers, separate builds, or both? | §8 | OPEN | |
| Q20 | Neighbor lists across the plugin interface: host, plugin, or declared? | §10 | OPEN | |
| Q21 | Who places link atoms and periodic images: host, plugin, or declared? | §10 | OPEN | |
