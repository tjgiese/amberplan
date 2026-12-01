# Architecture & Coding Guidelines — Amber/AmberTools rewrite (working draft)

**Status:** working draft for discussion. Nothing here is decided unless a
section says so.

**Purpose of the rewrite (operator, 2026-11-29):** "The purpose of the rewrite
is to create a fresh code base that better supports GPU acceleration, QM/MM,
machine learning models, and composite systems composed of multiple MM, QM, and
machine learning regions that can interact with each other."

## How to read this document

- **Draft** blocks are the operator's original guidelines, kept word for word
  and only regrouped by topic. The undated ones were written by Gemini, at the
  operator's request, as a summary of a design session (prompt 14 in
  `docs/sources/gemini-session-1-prompts.md`); the operator's own words are the
  prompts and the dated "Draft (operator, ...)" blocks. Where an undated Draft
  rule was later changed, a **Decided** line below it says so.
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

## 0. One design in layers (Claude's synthesis)

**Notes (Claude):** A proposal that ties the draft, the review notes and the
Gemini proposal into one picture. It is a starting point to argue with, not a
decision; each layer names the questions that decide it.

1. **Topology (read-only, shared).** Atoms, parameters, exclusions, molecule
   definitions, read from parm7 (Q13). One copy in memory, however many
   replicas use it (§4a, Q22).
2. **Hamiltonian.** The topology plus a set of force providers (internal MM
   kernels, PME, QM and ML plugins), each acting on a region (§2) with a
   weight. Weights that depend on λ, and declared parameter overrides, express
   alchemical and Hamiltonian-replica changes without copying the topology
   (Q3, Q4, Q23).
3. **State (one per replica).** Positions, velocities, box, forces and the
   replica's control values (temperature, λ, pressure), in the SoA layout of
   §4; cheap to snapshot and restore for Monte Carlo moves (Q22, Q24).
4. **Force providers behind one interface.** Internal kernels and external
   plugins answer the same calls (energy and forces, energy only, energies per
   region) and report what they support (Q18, Q26). Neighbor lists come from
   the host or are built by the provider (Q20).
5. **Ensemble layer.** Integrators, thermostats, barostats, Monte Carlo moves,
   replica exchange and λ schedules. It reads states and energies and never
   reaches into a provider's internals (Q25).
6. **Scheduler.** Maps replicas and providers onto devices and processes (one
   replica per GPU over MPI, or many replicas batched on one GPU), gives each
   provider its group of MPI ranks, and orders each step's work (§3, Q2, Q5,
   Q24, Q27).

What this buys: multisander-style and pmemd-style free-energy runs become two
configurations of the same layers (§4a, Q23), and a plugin needs to know nothing
about replicas or λ beyond the coordinates and weights it is given.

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
  - **Decided (operator, 2026-11-30):** Amber developers. Pure MM, QM/MM, ML/MM, and pure-ML simulations.
- ❓ **Q2 Scale target.** Single-GPU throughput (like pmemd.cuda), multi-GPU on
  one node, or multi-node domain decomposition? This changes neighbor lists,
  communication, and how regions spread across devices.
  Options (answer with one key, or "Other" in your own words):
  - **Q2-A** Single GPU: maximize throughput on one GPU (like pmemd.cuda).
  - **Q2-B** Several GPUs in one node.
  - **Q2-C** Multi-node domain decomposition (MPI across nodes).
  - **Q2-D** Single GPU first, with data structures designed so that B or C can be added later.
  - **Decided (operator, 2026-11-30):** Q2-C, multi-node domain decomposition (MPI across nodes). CPU implementation initially; data structures designed so that several GPUs or nodes can be added later.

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
  - **Decided (operator, 2026-11-30):** Electrostatic embedding. Additive, but allow the flexibility to implement ONIOM.
- ❓ **Q4 Several QM regions and polarizable force fields.** (Reworded
  2026-12-01 from the operator's explanation; the earlier wording, "who
  prevents double counting at boundaries", was dropped as awkward.) With
  electrostatic embedding (Q3) and the long-range routes of Q11, one QM region
  in fixed-charge MM needs one QM calculation per step. When there are several
  QM regions, or a polarizable force field, the pieces polarize each other:
  how should they exchange that response? Explained on
  [design page 4](design/04-multiple-qm-regions.md).
  Options (answer with one key, or "Other" in your own words):
  - **Q4-A** Each region is polarized by a fixed-charge analogue of the others (fitted charges, induced dipoles), iterated to self-consistency.
  - **Q4-B** Regions interact through exact atomic-orbital integrals (unclear between ab initio and semiempirical methods).
  - **Q4-C** QM plugins return Fock and overlap matrices for a given density; a coordinator runs one SCF over a block-diagonal super matrix.
  - **Q4-D** Subtractive layers (ONIOM).
  - **Q4-E** Several of these, chosen per run, with the plugin's capability layers reported through Q18.
  - Operator's explanation, 2026-12-01 (verbatim, typos as written): "When doing electrostatic embedding, the QM region solves for the electronic configuration in the presence of an external electrostatic potential. In a traditional QM/MM calculation, it computes the self-interaction of the QM region and the interaction with the external potential represented by MM point charges. It returns the energy, the force of the QM atoms, and the forces of the nearby explicit point charges. Different methods could be implemented for the long-range contribution to the external potential. One way to do it is to have the main program calculate a surrounding surface layer of point charges that are chosen to represent the potential from the distant (and periodic) potential. Another way to do it is via the composite ewald method, which acts like a normal QM/MM electrostatic embedding scheme, but it also provides a FFT grid of "ambient potentials" that can look-up the value of the external potential at any point in space by using cardinal B-spline interpolation. If the QM region was an ab initio method, one would incorporate the long-range electrostatic potential integrating it on a molecular quadrature grid -- like a DFT calculation -- but unlike a DFT calculation, it contributes a static perturbation to the core hamiltonian matrix. Furthermore, when calculating the forces, the QM method must evaluate the QM charge density on a new grid using Cardinal B-splines. The composite ewald method can transform that FFT grid of QM charge density into force corrections applied to the MM atoms. I'd say the real question here is: what to do if there are multiple QM regions? What to do if there's a polarizable force field? One option is to polarize each QM region by a fixed charge analoge of the other QM (or polarizable MM) fragments. Other strategies would require the QM regions to explicitly interact with each other via "exact" atomic orbital integrals (which isn't entirely clear when one QM method is ab initio and the other is semiempirical). Another idea is to have an interface to the QM regions that literally return the Fock/Hamiltonian and overlap matrices when given a density matrix, so that a separate plugin can run a single SCF procedure in which the various QM regions correspond to block diagonals of a "super matrix" for the entire system. There are other possibilities as well. And maybe there are very different strategies that people might be interested in, like ONIOM."
- ❓ **Q5 Region ↔ device mapping.** Can two regions run on different devices
  (for example, QM on CPU while MM runs on GPU), and who schedules the overlap?
  - **Decided (operator, 2026-11-30):** If everything can run on the GPU, then run everything on the GPU. The things on the CPU are the things that can't run on the GPU, or that the input file told to run on the CPU.
- ❓ **Q6 Can regions change during a run?** For example, adaptive QM/MM
  where atoms enter or leave the QM region. This decides whether region masks
  are fixed at setup or rebuilt during a run.
  Options (answer with one key, or "Other" in your own words):
  - **Q6-A** Regions are fixed at setup for the whole run.
  - **Q6-B** Regions can change during a run (adaptive QM/MM) from the first release.
  - **Q6-C** Fixed in the first release, with data structures designed so adaptive regions can be added later.
  - **Decided (operator, 2026-11-30):** Q6-A: regions are fixed at setup for the whole run.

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

**Decided (operator, 2026-12-01):** parallelism starts with MPI ("We will use MPI to start with"); the OpenMP-inside-plugins question is settled for now.
  - **Decided (operator, 2026-11-30):** Q7-A: separate CUDA and HIP code.

**Proposal (Gemini): MPI rank groups for plugins** (supplied by the operator on
2026-12-01; the code part is kept in
[examples/gemini-abi-sketch.md](examples/gemini-abi-sketch.md), sketch 2):

> **1. Designing the Plugin Interface for Rank Mappings & MPI Communicators**
> You do not need two separate plugin interfaces or force plugin authors to write two implementations. Instead, keep one C ABI and make MPI support a queried capability paired with an explicit communicator (or a sentinel/null communicator when a rank is not part of that plugin's rank subset or when built without MPI).
>
> **How Rank Subsets Work in Practice**
> Suppose MPI_COMM_WORLD has 128 ranks:
>
> Host MM calculation: Runs on ranks 1..8 (via an MPI_Comm split/subset containing ranks 1..8, while ranks 0 and 9..127 either sit idle during MM or do other work).
>
> QM/MM Plugin A: Assigned ranks 1..128 (e.g., MPI_COMM_WORLD or a communicator covering ranks 1..128).
>
> QM/MM Plugin B: Also assigned overlapping ranks (say 1..64). Because their rank sets overlap, the host serializes eval calls across overlapping plugins on those ranks—running Plugin A's eval to completion on its assigned ranks, then running Plugin B's eval on its assigned ranks.
>
> Non-overlapping work: Any work on disjoint rank sets (or overlapping with host MM on ranks 1..8 when MM is done or on other ranks) can be scheduled according to rank membership and barrier/reduction points.
>
> **Key C ABI Design Choices**
> Query capabilities first (ext_get_capabilities):
> Expose capability flags—such as EXT_CAP_MPI, EXT_CAP_VIRIAL, EXT_CAP_NEIGHBOR_LIST—so the host knows up front whether a plugin actually supports MPI communication (MPI_Comm).
>
> Validate rank assignments at setup time:
> If the input config assigns multiple ranks (comm_size > 1) to a plugin that does not set EXT_CAP_MPI, fail immediately during setup (throwing an exception in the C++ host or returning a clear error code) rather than silently running duplicate serial work across ranks. Conversely, if a plugin is MPI-capable, pass it a valid MPI_Comm (created via MPI_Comm_split for that plugin's rank list) and MPI_COMM_NULL on ranks outside that plugin's rank range.
>
> Avoid raw MPI_Comm in the C header if the host is compiled without MPI:
>
> If both host and plugin are compiled with MPI, pass MPI_Comm (or void* pointing to an MPI_Comm / Fortran communicator handle as agreed by the ABI).
>
> Even cleaner for a mixed/optional-MPI C ABI: pass a void* mpi_comm_ptr (pointing to MPI_Comm when has_mpi != 0, or NULL when serial/no-MPI) alongside int mpi_rank and int mpi_size for that plugin's assigned group. That keeps the C ABI header independent of whether <mpi.h> is included in every translation unit.

**Notes (Claude) on the MPI proposal:**

- **One interface, MPI as a capability** fits Q18; the sketch's bitmask plus
  a struct is one form of Q18-A or Q18-C.
- **Moving data between rank groups costs every step.** If MM runs on 8 ranks
  and a plugin on 128, the host must send coordinates to the plugin's ranks
  and gather forces back, each step. Where the groups are placed relative to
  GPUs and nodes decides whether that is cheap.
- **The same mechanism serves replicas** (Q24): a replica is a rank group, and
  each plugin then gets one communicator per replica.
- **`eval` becomes a collective call:** every rank of a plugin's group must
  call it, ranks outside the group must not, and an error on one rank must
  reach all of them (each returns the same error), or the run hangs. The
  interface has to state this.
- **`void*` to an `MPI_Comm` only works if host and plugin use the same MPI
  library build:** `MPI_Comm` is an integer in some MPI implementations and a
  pointer in others. The Fortran handle (`MPI_Comm_c2f`) is a plain integer in
  the header but has the same restriction. Recent MPI standard work on a
  common ABI may ease this later; until then, the plugin and host must be built
  against the same MPI.
- **Overlapping groups run one after the other** (as Gemini says), so assigning
  overlapping rank sets trades speed for simplicity; the scheduler (§0 layer 6)
  needs the groups at setup to plan each step.
- Gemini's example numbers 128 ranks as 1..128; MPI ranks run 0..127.
- ❓ **Q27 Rank groups.** Can each force provider (the MM part, each plugin)
  run on its own group of MPI ranks?
  Options (answer with one key, or "Other" in your own words):
  - **Q27-A** No: one rank group for the whole simulation; every provider uses all ranks.
  - **Q27-B** Yes: each provider gets its own rank group from the input; the host moves coordinates and forces between groups.
  - **Q27-C** One group in the first release, with data structures designed so per-provider groups can be added.
**Proposal (Gemini), follow-up on rank groups and communicators** (supplied by
the operator on 2026-12-01):

> **1. Running Each Force Provider on Its Own Rank Group**
> Yes. In MPI, you split communicators (MPI_Comm_split or MPI_Comm_split_type / MPI_Group_incl + MPI_Comm_create_group) so each force provider gets its own subcommunicator covering only the ranks assigned to it in your input config:
>
> Ranks in the provider's group: Receive a valid subcommunicator (MPI_Comm) for that provider, with its own group_rank (0 .. group_size - 1) and group_size.
>
> Ranks outside the provider's group: Are not active participants in that provider's collective calls (and are typically given MPI_COMM_NULL or excluded from calling eval for that provider).
>
> Overlapping vs. disjoint groups:
>
> If two providers share overlapping ranks, the host executes their eval calls sequentially on those ranks so collective operations (MPI_Allreduce, MPI_Bcast, etc.) and force/virial accumulation buffers stay deterministic.
>
> If a provider's ranks are disjoint from active work on other ranks, those other ranks can execute their own tasks (like MM or another disjoint plugin) concurrently, syncing only at well-defined force/energy reduction points.
>
> **2. Why void\* or Fortran Handles Fail Across Different MPI Libraries**
> Your intuition is spot-on:
>
> Different C MPI_Comm layouts: Casting &host_comm to void* and dereferencing it as MPI_Comm inside a plugin only works when both sides use the same MPI_Comm binary representation (same MPI implementation/ABI).
>
> Fortran handles (MPI_Comm_c2f / MPI_Comm_f2c): Those are MPI library routines tied to a specific MPI implementation and Fortran compiler ABI—not a universal cross-library wire format.
>
> Two MPI stacks in one process: Loading a plugin linked against a different MPI library than the host into the same process is dangerous and often fails (conflicting MPI initialization/state, symbol clashes, or invalid communicator handles).
>
> **3. Practical Ways to Pass Communicators / Rank Groups Across the Boundary**
> Depending on your build and deployment model, there are three realistic patterns:
>
> Pattern A: Same MPI Stack / ABI — Pass MPI_Comm (or void* to MPI_Comm) When Capabilities Match
> When a plugin is built against the same MPI implementation/ABI as the host (for instance, plugins built within the same toolchain/environment or using the MPI Forum C ABI where supported):
>
> The host creates a subcommunicator for the plugin's rank list and passes its address (const void* mpi_comm_ptr) along with group_rank and group_size.
>
> If the plugin does not advertise MPI support (EXT_CAP_MPI unset) and group_size > 1, the host rejects the config (throws an exception / fails startup).
>
> Pattern B: Incompatible MPI Libraries — Separate Process / Worker Per MPI Stack
> If a third-party or GPL plugin requires a different MPI library (or has conflicting MPI/ML dependencies) that cannot safely coexist in-process with the host's MPI stack:
>
> Do not pass an MPI_Comm pointer across dlopen into a conflicting MPI runtime.
>
> Instead, launch that plugin/backend in its own process or worker group with its own MPI context, and exchange coordinates, rank assignments, energies, forces, and virials via shared memory / IPC (or let the host perform any MPI_COMM_WORLD / host-side reduction on the returned arrays).
>
> Pattern C: Host-Mediated Reductions (Simplest Fallback for MPI-Unaware or Mixed Plugins)
> Even when a plugin runs across multiple ranks, if you want to keep communicator handling simple:
>
> Have the host supply the rank membership / local atom slice and collect per-rank outputs into the host's arrays, then let the host perform the MPI reduction (MPI_Allreduce / MPI_Reduce) on its own MPI_Comm rather than forcing every plugin to manage MPI communicators directly.

**Notes (Claude) on the follow-up:**

- It agrees with the note above that a communicator crosses the interface only
  between builds of the same MPI library, and adds that two MPI libraries in
  one process are unsafe.
- Pattern B is the same worker-process idea as Q19 (conflicting ML library
  versions): one worker mechanism could serve both.
- Pattern C fits only work that splits by atoms with no communication inside
  a step (each rank computes its slice, the host sums). A QM SCF or a message-
  passing ML model communicates inside its own calculation, so it needs
  pattern A or B.
- Running overlapping groups one after the other keeps reductions in a fixed
  order, which matters for Q8 (determinism).
- ❓ **Q28 MPI across the plugin interface.** How does an MPI-parallel plugin
  run alongside the host's MPI?
  Options (answer with one key, or "Other" in your own words):
  - **Q28-A** Same MPI library only: the host passes a communicator (pointer to `MPI_Comm`), the group's rank and size.
  - **Q28-B** A plugin with its own MPI library runs as a separate worker process; data moves through shared memory.
  - **Q28-C** The host does all MPI: plugins compute their rank's share and the host reduces.
  - **Q28-D** A and B, declared per plugin.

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

**Draft (operator, 2026-12-01):**

> Structs and classes should always store their data in c++ containers for memory safety. One should only use raw pointers when passing data through a C-style interface, which is usually limited to the interface between the program and external libraries/plugins and gpu.


---

## 4a. Topologies, replicas and sampling methods (new section)

**Draft (operator, 2026-12-01):**

> One of my main concerns is the datastructure used to hold the parm7 and coordinate data. How do algorithms like monte carlo barostats, temperature and Hamiltonian replica exchange, and alchemical free energy simulations effect the way that we would organize the data. Do we want to store multiple topologies (like how multisander uses MPI to instantiate 2 copies of the system with different Hamiltonians)? Or do we want to store a single topology like pmemd so the common atoms in the two topologies are stored once to avoid recomputation? Or do we want to support both strategies? And how then does this effect the way we design the internal data structures?

**Notes (Claude): what each method needs from the data**

- **Monte Carlo barostat.** Propose a box change, scale the molecules'
  centers, evaluate the energy only, accept or reject. It needs molecule
  definitions in the topology, a cheap snapshot and restore of positions and
  box, an energy-only path through every provider, and neighbor lists and PME
  grids that cope with a changed box. It needs no virial: a plugin without a
  virial (Q18) can still run at constant pressure with a Monte Carlo barostat,
  but not with a virial-based one.
- **Temperature replica exchange.** The replicas share one Hamiltonian and
  differ in temperature. The topology is stored once, each replica has its own
  state, and an exchange swaps temperature labels; no coordinates move.
- **Hamiltonian replica exchange** (including REST2 and umbrella windows). The
  replicas differ in parameters or weights. An exchange needs cross-energies:
  each replica's coordinates evaluated under its neighbour's Hamiltonian. This
  is cheap when the replicas differ in a few weights or terms (evaluate only
  those), and expensive when each replica is a full independent copy.
- **Alchemical free energy (TI, FEP, MBAR).** Needs E(λ) and dE/dλ, and for
  MBAR the energy at every λ of the schedule, often every few steps. Again
  cheapest when the λ-dependent terms are kept apart from the common terms,
  which are computed once.

**Two layouts for an alchemical change**

- **Independent copies (multisander style).** Each end state is a full system
  in its own process (MPI); energies and forces are mixed every step. Simple,
  works for any two Hamiltonians, and each copy looks like an ordinary system
  to its plugins; but it costs twice as much, and the copies' coordinates must
  be kept identical.
- **Shared atoms (pmemd style).** One system: the common atoms are stored and
  evaluated once; the perturbed atoms appear in two regions, A and B, which do
  not interact with each other, weighted by (1−λ) and λ, with softcore terms.
  Fast, but every provider must understand regions, weights and the A–B
  exclusions.

**How the layers of §0 cover both.** In the region graph (§2), region A has
weight (1−λ), region B weight λ, and the common region weight 1. The shared-atom
layout is then one Hamiltonian with weighted regions; the independent-copy
layout is two replicas whose energies the ensemble layer mixes. The Gemini
sketch's per-fragment `weight` and per-fragment energy query
([example](examples/gemini-abi-sketch.md)) point the same way, with one change:
λ-weights change during a run, so they must be passed when the plugin evaluates,
not fixed when a fragment is registered.

**Consequences for the data structures**

- Topology separate from state. The topology does not change during a run,
  except through declared parameter overrides.
- Perturbed atoms of region B are extra atoms with stable indices, so every
  state keeps one SoA layout.
- Per-replica arrays: one state object per replica, or replica-major batched
  arrays (`[replica][atom]`) when many small replicas share a GPU (Q24).
- Energies kept split by provider and region, not only as a total, so
  cross-energies, dE/dλ and MBAR need no extra force evaluations (Q26).
- Neighbor lists belong to a state (coordinates differ between replicas); the
  exclusions they use come from the shared topology.

Open questions:

- ❓ **Q22 Topology and state.** How are topology and state organized when a
  run has several replicas?
  Options (answer with one key, or "Other" in your own words):
  - **Q22-A** One read-only topology shared by all replicas; each replica owns only its state and control values.
  - **Q22-B** Each replica owns a full copy of topology and state (independent systems).
  - **Q22-C** Shared by default; a replica may own a modified copy when its Hamiltonian differs too much for overrides.
- ❓ **Q23 Alchemical layout.** How is an alchemical change represented?
  Options (answer with one key, or "Other" in your own words):
  - **Q23-A** Shared atoms (pmemd style): one system, common atoms once, weighted regions A and B.
  - **Q23-B** Independent copies (multisander style): one full system per end state, mixed every step.
  - **Q23-C** Both, chosen per run.
- ❓ **Q24 Replicas and devices.** Where do replicas run?
  Options (answer with one key, or "Other" in your own words):
  - **Q24-A** One replica per process or GPU; exchanges over MPI.
  - **Q24-B** Many replicas batched in one process on one GPU.
  - **Q24-C** Both, chosen per run.
- ❓ **Q25 Sampling methods.** Which sampling methods must the first release
  support, and which can come later (Monte Carlo barostat, virial-based
  barostat, temperature and Hamiltonian replica exchange, REST2, TI, FEP/MBAR,
  umbrella sampling, constant pH, others)?
- ❓ **Q26 Energy-only and per-region energies.** Must every force provider
  give energy-only evaluation and energies per region?
  Options (answer with one key, or "Other" in your own words):
  - **Q26-A** Required of every provider, internal or plugin.
  - **Q26-B** Optional capabilities; a method that needs them refuses, at setup, a provider without them.
  - **Q26-C** Required of internal providers, optional for plugins.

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
  - **Decided (operator, 2026-11-30):** Q8-B: bit-for-bit reproducibility only for a reference build (for example CPU double precision, or fixed point); fast builds may differ within stated tolerances.
- ❓ **Q9 Precision per region or per executable?** If per region, the number
  of compiled combinations grows (see Q16).
  Options (answer with one key, or "Other" in your own words):
  - **Q9-A** Precision is chosen per executable (build).
  - **Q9-B** Precision is chosen per region, at run time or at setup.
  - **Q9-C** Per executable for MM; per region only for QM and ML regions.
  - **Decided (operator, 2026-11-30):** Precision is per executable for MM. The main program doesn't know the precision details of the plugins. The CPU code uses double precision, and the plugin interface uses double precision.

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

**Decided (operator, 2026-12-01): containers on both sides, plain C only at the boundary (Q29).**
The operator questioned the first bullet above (Gemini's wording, from the
session summary):

> "amberplan . Plugin interface: lifecycle, fragments, capabilities says that operator guidelines are: Never expose C++ standard library containers (std::vector, std::string), exceptions, templates, or vtables across shared-library plugin boundaries.  Perhaps that guideline was premature or misinterpretted -- SHOULD the interfaces avoid the standard library containers? Or no? What is the best way to write the interface? The containers allow for better memory management and nested lists, and I think it would adhere more closely to the nonbond list interface that lammps uses."

After the reviewer's answer (Claude's, summarised in the rule below), the
operator asked for the architecture to be changed accordingly: "My previous
prompt was meant for you to modify the architecutre and update the
docs/design files appropriately".

The rule as adopted (the reviewer's proposal; explained with code on
[design page 2](design/02-plugin-interface.md#how-data-crosses-the-boundary-decided)):

1. Plain C at the binary boundary: functions, C structs, fixed-width
   integers, floating point, pointer-plus-count pairs. No standard-library
   types, exceptions, templates or vtables cross it. (The first Draft bullet
   stands in that narrower sense.)
2. C++ containers on both sides. The engine passes `.data()`/`.size()` views;
   a header-only C++ wrapper (`amber_plugin.hpp`), compiled into each plugin,
   turns them back into `std::span`/`std::vector`.
3. Nested lists (neighbor lists, fragment atom lists) cross as offsets plus
   indices (CSR), which carries the same information as a LAMMPS per-atom
   neighbor list.
4. Whoever allocates frees: inputs are views valid during the call; outputs go
   into engine-owned buffers; plugin-sized results come with a `release` call.
5. Errors as return codes plus a last-error text; the wrapper converts
   exceptions on the plugin side, the engine converts back on its side.
6. One interface version, checked at load, carried by the wrapper too.

Reasons (Claude's): a `std::vector`/`std::string` layout depends on the
compiler and standard library that built it, so an ML plugin built against its
own pinned stack (§10, Q19) could not safely share one with the engine; memory
freed by the other side's allocator breaks once runtimes differ; a small C
header keeps the licence boundary (Q10) and lets Fortran or Python implement a
plugin.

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
  - **Decided (operator, 2026-11-30):** Don't distribute the GPL code. The main program can't extract internal information from the plugins beyond what the public interface provides, so we don't really know what the plugin data structures look like.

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
- **Gemini's code sketch** ([examples/gemini-abi-sketch.md](examples/gemini-abi-sketch.md),
  kept as ideas, not a template). It shows the create / `init_fragment` /
  `eval` / destroy lifecycle, host-resolved index arrays, key/value options,
  forces accumulated (`+=`) into the host's SoA arrays, and optional functions
  found by symbol lookup. Compared with this document it leaves out: device
  pointers and streams; a capability query (Q18); an error-message query; units
  stated in the header; precision (it is `double` only; §6, Q9); atom indices as
  32-bit `int`, which caps system size; weights that change during a run (Q23);
  energy-only and per-region energies in one call (Q26); several replicas'
  coordinates in one call (Q24); thread safety; and the virial convention under
  periodic boundaries. (A small point: `init_fragment` returns `frag.id` after
  `std::move(frag)`; it works because the id is an `int`, but reads as a
  use-after-move.)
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
  - **Decided (operator, 2026-11-30):** Q11-C: both, as an option chosen per run. We should also support the composite Ewald method. We should also support an effective COSMO-like surface that projects the long-range potential onto a series of point charges around the QM molecule, because this would support most external QM packages.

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
  - **Decided (operator, 2026-11-30):** Let's start with PyTorch. There might need to be different compilations for different ML backend software infrastructure.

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
- Who handles QM/MM link atoms and periodic images: if the host places link
  atoms and images, every plugin sees the same boundary.
- ❓ **Q20 Neighbor lists across the plugin interface.**
  Options (answer with one key, or "Other" in your own words):
  - **Q20-A** The host always supplies one documented neighbor-list format.
  - **Q20-B** Plugins always build their own lists from positions and the periodic box.
  - **Q20-C** Each plugin declares which it wants: the host's list (in the documented format) or positions and box.
- **Q21 Link atoms and periodic images** (removed from the survey).
  - **Decided (operator, 2026-12-01):** "amberplan: Q21 should be removed. The engine does the link atom assignments, not the QM region. Everyone knows that."
  - Note (Claude's): the engine also hands the plugin the nearby MM charges at
    their nearest periodic positions, as in the one-region picture of design
    page 4; plugins place no link atoms and build no images.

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
  - **Decided (operator, 2026-11-30):** Q13-B: read the existing files; use a new input format, with a converter from mdin. Read existing parm7, rst7, NetCDF, DISANG, and mdin formats, but also support a new JSON format to replace mdin. The input reader detects JSON or mdin formatting and produces an error message if the mdin contains unsupported options.
- ❓ **Q14 Ecosystem.** What must keep working with ParmEd, AmberTools and
  ffpopt?
  - **Decided (operator, 2026-11-30):** Keep unchanged initially; eventually replace tleap and parmchk2.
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
  - **Decided (operator, 2026-11-30):** Definitely Q15-B (thin Python bindings for setup and analysis), but Q15-A (a full Python API) should be optional, not required. Embedding Python can be a pain, and if one normally doesn't use that functionality, then one shouldn't be forced to build the code to add it.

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
  - **Decided (operator, 2026-11-30):** Initially just CPU, but there will likely be different code versions for the various CUDA/HIP precision standards.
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
  - **Decided (operator, 2026-11-30):** We should focus on a CPU implementation of each of these steps first. Only then should we try to optimize with GPUs, but we should keep the eventual GPU implementation in mind when designing the CPU code.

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
| Q1 | Who are the first users, and which simulations must the first release run? | §1 | RESOLVED | operator (2026-11-30) |
| Q2 | Scale target: single GPU, multi-GPU, or multi-node? | §1 | RESOLVED | operator (2026-11-30) |
| Q3 | Which coupling schemes are required first? | §2 | RESOLVED | operator (2026-11-30) |
| Q4 | Several QM regions / polarizable FF: how do regions polarize each other? | §2 | OPEN (reworded 2026-12-01) | |
| Q5 | Can regions run on different devices, and who schedules the overlap? | §2 | RESOLVED | operator (2026-11-30) |
| Q6 | Can regions change during a run (adaptive QM/MM)? | §2 | RESOLVED | operator (2026-11-30) |
| Q7 | Portability layer: CUDA+HIP, HIP only, Kokkos, or SYCL? | §3 | RESOLVED | operator (2026-11-30) |
| Q8 | Determinism: goal or non-goal? | §6 | RESOLVED | operator (2026-11-30) |
| Q9 | Precision per region or per executable? | §6 | RESOLVED | operator (2026-11-30) |
| Q10 | Licensing of runtime-loaded GPL plugins (legal advice) | §8 | RESOLVED | operator (2026-11-30) |
| Q11 | QM/ML regions under PME, cutoff, or both? | §9 | RESOLVED | operator (2026-11-30) |
| Q12 | Which ML model families and runtime come first? | §10 | RESOLVED | operator (2026-11-30) |
| Q13 | Existing Amber file formats and mdin input? | §11 | RESOLVED | operator (2026-11-30) |
| Q14 | What must keep working with ParmEd, AmberTools, ffpopt? | §11 | RESOLVED | operator (2026-11-30) |
| Q15 | A Python API, and how much does it control? | §12 | RESOLVED | operator (2026-11-30) |
| Q16 | How many executables (backend × precision × plugins)? | §14 | RESOLVED | operator (2026-11-30) |
| Q17 | Is the phase order right; what is milestone 1's acceptance test? | §18 | RESOLVED | operator (2026-11-30) |
| Q18 | Capability query: struct, key/value query, or both? | §8 | OPEN | |
| Q19 | Conflicting ML runtime versions: workers, separate builds, or both? | §8 | OPEN | |
| Q20 | Neighbor lists across the plugin interface: host, plugin, or declared? | §10 | OPEN | |
| Q21 | Who places link atoms and periodic images: host, plugin, or declared? | §10 | RESOLVED (the engine) | operator (2026-12-01) |
| Q22 | Topology and state with several replicas: shared, copied, or both? | §4a | OPEN | |
| Q23 | Alchemical layout: shared atoms, independent copies, or both? | §4a | OPEN | |
| Q24 | Replicas: one per process/GPU, batched on one GPU, or both? | §4a | OPEN | |
| Q25 | Which sampling methods first, which later? | §4a | OPEN | |
| Q26 | Energy-only and per-region energies: required or optional? | §4a | OPEN | |
| Q27 | Rank groups per force provider? | §3 | OPEN | |
| Q28 | How an MPI-parallel plugin runs alongside the host's MPI | §3 | OPEN | |
| Q29 | Containers across the plugin boundary? | §8 | RESOLVED | operator (2026-12-01) |
