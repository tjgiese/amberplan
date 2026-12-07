# 5. Plugins: the interface, MPI, and library versions

> **Incomplete: not ready for discussion.** This page is a draft placeholder
> (marked 2026-12-07). It keeps its material in one place until the page is
> rewritten in the current page form ([how the pages are written](HOW_TO_WRITE.md)).
> Its contents are unfinished and may disagree with pages 1–3.

> **Old page numbers.** This page has not yet been rewritten for the new
> page order ([page 1, the development order](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps)).
> Page numbers in its text are the old ones: old page 3 is now
> [page 4](04-files-input-python.md), old page 4 is
> [kept as a source](earlier/README.md), and old page 7 is now
> [page 9](09-qm-ml-regions.md). The links point to the right files.
>
> Sections 3, 7 and 8 are now on [page 3](03-parallelization.md) ([D3.4](03-parallelization.md#d34-what-each-rank-receives),
> [D3.3](03-parallelization.md#d33-tasks-that-share-ranks) and [D3.9](03-parallelization.md#d39-handing-a-tasks-communicator-to-a-force-provider) there) and will be removed from this page when it is rewritten.

> **Draft (2026-12-02), new page format.** Merged on 2026-12-02 from three
> earlier pages: the plugin interface, MPI rank groups, and ML library
> versions. Builds on [page 2 (data structures)](02-data-structures.md) and
> [old page 4 (multiple systems, QM/MM, input)](earlier/old-04-input-file-format.md). The
> user-facing side of MPI (groups, tasks, virtual rank ranges in the input)
> is on page 4; this page covers what happens underneath.

This page asks how QM and ML codes plug into the engine, how that fits the
data structures, the MPI broadcast and the multi-system runs of pages 2 and
4, how plugins use MPI ranks, and what happens when two plugins need
different versions of the same libraries.

1. [How data crosses the boundary](#1-how-data-crosses-the-boundary-decided) (decided)
2. [Plugin instances and fragments in a run with several systems](#2-plugin-instances-and-fragments)
3. [Plugins and MPI: what is broadcast, what is created](#3-plugins-and-mpi-what-is-broadcast-what-is-created)
4. [A step with a QM task](#4-a-step-with-a-qm-task)
5. [Trial evaluations and the plugin's own state](#5-trial-evaluations-and-the-plugins-own-state)
6. [How a plugin reports what it supports](#6-how-a-plugin-reports-what-it-supports)
7. [Tasks that share ranks](#7-tasks-that-share-ranks)
8. [Handing a communicator to a plugin](#8-handing-a-communicator-to-a-plugin)
9. [ML codes that need different library versions](#9-ml-codes-that-need-different-library-versions)

Each option has **Benefits**, **Limitations** and **Performance** lists, and
each decision ends with a **suggested choice** for discussion. Code samples
are illustrations in modern C++ (C++20) on both sides. Data is held in
standard containers. Raw pointers and MPI handles appear only in the plain-C
interface between engine and plugin, and at MPI. `new` never appears.

## Introduction

The engine is proprietary. QM and ML codes should be distributable
separately, under any licence (GPL included), and "inserted" into the engine
at run time. That makes them **plugins**: separately compiled shared
libraries (`libdftb.so`, `libmace.so`) that the engine loads while it runs.
The engine and a plugin may be built by different people, with different
compilers, against different library stacks (a pinned libtorch, a vendor QM
library), so they can only talk through a plain C interface.

Earlier discussion settled that interface and proposed one plugin instance
per plugin type, holding the heavy model state, with many **fragments**
registered into it: a QM code serving two active sites, or one ML model
serving a hundred small molecules, loaded once. Pages 2 and 4 have since
added three things the plugin design has to fit:

- **Several systems per rank** (page 4): many λ windows on one GPU node.
  Each system's Hamiltonian may use the same QM or ML plugin.
- **The MPI broadcast** (page 2): rank 0 reads the input and sends plain data
  to the other ranks. A plugin instance is not plain data: it holds a loaded
  model, GPU memory, and possibly its own MPI processes.
- **Tasks** (page 4): a QM provider may run on its own ranks (30 ranks for
  QM, 2 for MM in one group). The QM code then needs the coordinates on ranks
  that don't integrate them, and its forces must get back to ranks that do.

The original idea for mapping work onto ranks was broader than disjoint
blocks: the MM part might use ranks 0–7 while a QM/MM plugin uses ranks
0–127. Several QM plugins whose ranks overlap run one after another on the
shared ranks, and anything may overlap the MM part. Plugins then need a
communicator. MPI support should be a capability the engine can query, so
that a serial plugin given several ranks is refused at setup instead of
silently repeating the same work on every rank. Two things make this harder
than it looks:
- **A collective call** (a broadcast, a sum) must be made by every rank of its
  communicator, in the same order relative to other collectives. When ranks
  belong to several tasks, the order in which each rank runs its tasks must
  be the same everywhere, or the run hangs (section 7).
- **`MPI_Comm` is not portable between MPI libraries**: it is an integer in
  some implementations and a pointer in others. A communicator can cross the
  plugin interface only when engine and plugin are built against the same MPI
  library (section 8).

Finally, loading a plugin into the engine's process (`dlopen`) is what makes
separately licensed QM and ML codes possible, but it also means a plugin
brings its libraries into the engine's process. ML plugins bring large,
version-pinned ones, and two of them may not be able to share one process
(section 9).

The answer this page proposes for the plugin interface, in one picture:

```mermaid
flowchart TB
    subgraph R0["Rank 0 at setup"]
        PLAN["RunPlan<br/>(plugin specs, fragment specs:<br/>library, options, particle indices,<br/>system, task)"]
    end
    PLAN -->|"MPI_Bcast (page 2):<br/>specs only, plain data"| EVERY["every rank"]
    subgraph TASKQ["QM task (ranks 2–31 of a group)"]
        INST["one plugin instance per<br/>(library, task) per rank<br/>create(task_comm, options)<br/>model loaded once"]
        F1["fragment: system w0.25, ligand"]
        F2["fragment: system w0.75, ligand"]
        INST --- F1 & F2
    end
    EVERY -->|"ranks in the QM task"| INST
    subgraph TASKM["MM task (ranks 0–1)"]
        MM["MM kernels,<br/>state, integrator"]
    end
    MM -->|"each step: coordinates,<br/>embedding charges"| INST
    INST -->|"energies, forces on<br/>QM atoms + embedding charges"| MM
```

Specs are data and are broadcast. Instances are resources and are created on
every rank that needs them. Fragments from all systems a rank holds go into
one instance per plugin library and task.

## 1. How data crosses the boundary (decided)

**Decided (operator, 2026-12-01):** both sides keep their data in C++
containers. Only the thin layer where the two compiled pieces meet is plain
C. A small header-only C++ wrapper, shipped with the interface and compiled
into every plugin, turns the C views back into spans and containers. A
plugin author writes ordinary C++ and never handles the raw pointers.

```mermaid
flowchart LR
    subgraph host["Engine (proprietary)"]
        HV["std::vector xyz, force<br/>(interleaved, page 2)"]
    end
    subgraph abi["C interface: amber_plugin.h"]
        C["pointer + count,<br/>offsets + indices,<br/>error codes"]
    end
    subgraph plug["Plugin (any compiler, any licence)"]
        W["amber_plugin.hpp:<br/>std::span, std::vector"] --> K["plugin's own C++"]
    end
    HV -->|".data(), .size()"| C --> W
```

Why plain C, briefly:
- A `std::vector` or `std::string` is laid out by the standard library that
  compiled it. A plugin built against another library (or another build mode,
  or a prebuilt libtorch with different settings) reads the engine's objects
  as garbage, silently.
- Memory must be freed by the side that allocated it.
- If engine classes crossed the interface, every engine change would force
  every plugin to be rebuilt. A versioned C struct can grow without that.
- Fortran QM codes and Python models (through `ctypes`) can implement a C
  interface, but not a C++ one.

The rules:
1. Functions, C structs, fixed-width integers, `double`, and pointer-plus-count
   pairs cross the boundary. Nothing from the C++ standard library, no
   exceptions, no templates.
2. Coordinates and forces cross as page 2's interleaved arrays: one pointer to
   `x0 y0 z0 x1 ...` and a particle count.
3. Nested lists cross as offsets plus indices (CSR), as on
   [page 6](06-neighbor-lists.md).
4. Whoever allocates frees. Inputs are views valid only during the call.
   Outputs go into engine-owned buffers. A result whose size only the plugin
   knows (a saved state, section 5) comes in a plugin-owned buffer with a
   matching `release` call.
5. Errors are return codes, plus a call that returns the last error's text.
   The wrapper turns exceptions into codes inside the plugin, and the engine
   turns codes back into exceptions.

```c
/* amber_plugin.h: the only file both sides compile against. */
typedef struct { int64_t n; const double* data; } amb_in_f64;
typedef struct { int64_t n; double*       data; } amb_out_f64;
typedef struct { int64_t n; const int64_t* data; } amb_in_i64;
```

```cpp
// Plugin side: amber_plugin.hpp is header-only and compiled INTO the plugin.
namespace amb {
inline std::span<const double> view(amb_in_f64 v) { return {v.data, std::size_t(v.n)}; }
inline std::span<double>       view(amb_out_f64 v) { return {v.data, std::size_t(v.n)}; }
}
```

## 2. Plugin instances and fragments

**The decision:** when several systems on one rank (λ windows, replicas) all
use the same plugin, how many plugin instances exist, and what is a fragment?

A **fragment** is one use of a plugin by one system: page 4's `ProviderUse`
for that plugin, with its selection (QM atoms, an ML molecule), its options
(charge, multiplicity, method settings) and the system it belongs to.

### Option A: one instance per fragment

```cpp
for (auto& use : qm_uses)                       // one per system per QM region
    use.instance = plugin.create(task_comm, use.options);   // model loaded each time
```

**Benefits**
- Each instance is independent; no fragment bookkeeping in the plugin.

**Limitations**
- A model or basis-set data is loaded once per fragment. With twelve λ windows
  sharing one ML model, that's twelve copies.

**Performance**
- Memory: an ML model of hundreds of MB times the number of windows can exceed
  GPU memory.
- No batching: each fragment is a separate call, even when the plugin could
  evaluate many in one.

### Option B: one instance per plugin library and task, fragments registered into it

```c
/* Lifecycle, in the C header. */
int  amb_create(void** handle, MPI_Fint task_comm, const char* options);   /* collective */
int  amb_add_fragment(void* handle, const amb_fragment_spec* spec, int32_t* frag_id);
int  amb_eval(void* handle, const amb_eval_request* req, amb_eval_result* res);  /* collective */
void amb_destroy(void* handle);                                            /* collective */
```

```cpp
// Engine side, on each rank of the task: one instance per plugin library.
std::map<std::string, std::unique_ptr<PluginInstance>> instances;    // key: library
for (const FragmentPlan& f : plan.fragments_for_task(my_task)) {
    auto& inst = instances[f.library];
    if (!inst) inst = std::make_unique<PluginInstance>(f.library, my_task_comm, f.plugin_options);
    f_ids[{f.system, f.provider}] = inst->add_fragment(f);   // copies indices, options
}
```

**Benefits**
- The model is loaded once per rank, whatever the number of systems.
- The plugin sees all its fragments and can batch them (ML) or schedule them
  (QM).
- Fragments from different systems are just more fragments. The plugin
  doesn't need to know about λ windows or replicas.

**Limitations**
- The plugin keeps per-fragment bookkeeping (a table indexed by `frag_id`).
- A fragment's options must be complete in its spec. Settings shared by all
  fragments go in the instance's options.

**Performance**
- One model in memory per rank and task.
- Batching many small fragments in one call is the main speed-up for ML
  plugins on GPUs.

### Suggested choice: option B

**Why:** it keeps the original "one instance, many fragments" design and
extends it naturally to several systems per rank. Instances are per task as
well as per library, because different tasks have different communicators
(section 3), and a plugin instance belongs to exactly one communicator.

## 3. Plugins and MPI: what is broadcast, what is created

**The decision:** page 2's broadcast sends plain data. A plugin instance is a
resource: a loaded library, GPU memory, maybe MPI state of its own. How does
it fit?

Page 2's rules for pointer members already answer this, in two halves:

| Item | Kind | What happens |
|------|------|--------------|
| plugin spec: library name, instance options, task name | plain data in the `RunPlan` | broadcast |
| fragment spec: system, provider, particle indices (resolved from masks by rank 0), charge, multiplicity, method options | plain data in the `RunPlan` | broadcast |
| `PluginInstance` (the `void*` handle, the loaded `.so`) | resource handle | **never broadcast**; every rank of the plugin's task creates its own from the broadcast spec |
| plugin-internal state (SCF guess, ML caches) | owned by the plugin | **never broadcast**; saved through the plugin when a checkpoint needs it (section 5) |

```cpp
struct FragmentPlan {                          // plain data: in the RunPlan, broadcast
    std::string library, task;
    std::size_t system = 0, provider = 0;
    std::vector<std::int64_t> particles;       // real atoms only (page 4: no virtual sites)
    int charge = 0, multiplicity = 1;
    std::vector<std::pair<std::string, std::string>> options;
    template <class F> void visit_members(F&& f) {
        f(library); f(task); f(system); f(provider); f(particles);
        f(charge); f(multiplicity); f(options);
    }
};

class PluginInstance {                         // a resource: created per rank, never sent
public:
    PluginInstance(const std::string& library, const Communicator& task, const Options& opt);
    ~PluginInstance();                         // amb_destroy, then dlclose
    int add_fragment(const FragmentPlan& f);
    void eval(const EvalRequest& req, EvalResult& res);
private:
    std::unique_ptr<void, DlCloser> library_;  // dlopen handle, closed by DlCloser
    void* handle_ = nullptr;                   // plugin's opaque handle: C interface only
};
```

A plugin that computes in parallel receives its task's communicator at
`create` and uses it internally. A plugin that computes serially is created
on a task of one rank. The engine never splits work for the plugin. The
plugin decides how to use the ranks it was given. (A plugin built against a
different MPI library than the engine's is the separate problem of
section 8.)

**Benefits**
- The broadcast stays what page 2 designed: plain data, two MPI calls.
- Creation is the same on every rank, so every rank's plugin state starts
  identical. That's what collective plugins need.

**Limitations**
- `create` is collective on the task communicator: if one rank fails to load
  the library, all ranks must find out. The engine checks the result with an
  `MPI_Allreduce` on the task communicator before going on.

**Performance**
- Loading happens once per rank at setup. Ranks outside the task never load
  the plugin, so MM-only ranks don't pay its memory.

### Suggested choice: specs broadcast, instances created per task, as above

**Why:** it is page 2's rule (data is sent, resources are recreated) applied
to plugins, so there is nothing new to learn. It also puts each plugin
exactly on the ranks the input gave it.

## 4. A step with a QM task

**The decision:** when the QM provider runs on its own task (page 4,
section 8), how do coordinates reach it and forces come back?

The QM code needs:
- the positions of its real atoms (and the link atoms the engine places);
- the positions and charges of the embedding particles, including virtual
  sites such as TIP4P/Ew M sites.

It returns:
- its energy;
- the forces on its atoms;
- the forces on the embedding charges.

```mermaid
sequenceDiagram
    participant MM as MM task (ranks 0–1)<br/>owns the state
    participant G as group communicator
    participant QM as QM task (ranks 2–31)<br/>plugin instance
    MM->>MM: build virtual sites, place link atoms
    MM->>G: broadcast QM inputs (atoms, embedding positions + charges)
    G->>QM: inputs on every QM rank
    par
        MM->>MM: MM forces
    and
        QM->>QM: amb_eval (collective on the task)
    end
    QM->>G: energy and forces (from QM task rank 0)
    G->>MM: received by MM task rank 0
    MM->>MM: sum weighted forces, spread virtual-site forces, integrate
```

### Option A: the whole coordinate array goes to the QM task every step

**Benefits**
- Simple. The QM task can also build its embedding list itself.

**Limitations**
- Sends data the QM code may not use (atoms beyond the embedding cutoff).

**Performance**
- 3n doubles per step: for 100,000 atoms, 2.4 MB. Compared with an ab initio
  QM step that takes seconds, this is negligible.

### Option B: the MM task sends only what the fragment needs

```cpp
struct EvalRequest {                         // engine-owned, one per fragment per step
    int32_t frag_id = 0;
    std::vector<double> qm_xyz;              // real QM atoms + link atoms, interleaved
    std::vector<double> embed_xyz;           // embedding positions, interleaved
    std::vector<double> embed_charge;        // incl. virtual sites (TIP4P M), MM charges
    bool forces = true;                      // false: energy-only (FEP/MBAR)
    int32_t slot = 0;                        // evaluation slot (section 5)
};
struct EvalResult {
    double energy = 0.0;
    std::vector<double> qm_force, embed_force;   // same layouts as the request
};
```

**Benefits**
- The request says exactly what the QM code computes with, which also
  documents the embedding.
- The same request works whether the plugin runs on its own task or on the
  MM ranks (no message then, just a call).

**Limitations**
- The MM task builds the request every step: the embedding list, the link
  atoms, the charges after any redistribution.

**Performance**
- The message is as small as it can be. More importantly, the expensive
  QM-specific preparation (link atoms, charge redistribution) is done once,
  on the MM side, rather than duplicated on every QM rank.
- MM forces and the QM call run at the same time on different ranks, so the
  step takes as long as the slower task.

### Suggested choice: option B

**Why:** the request type is the natural unit of the plugin interface anyway:
it is what `amb_eval` receives. Building it on the MM side keeps link-atom
placement and charge handling in the engine, where it was decided they
belong ([page 9](09-qm-ml-regions.md#7-link-atoms-decided)). Plugins see only
atoms and point charges. That is also exactly why TIP4P M sites cause no
trouble: they arrive as embedding charges, never as atoms.

## 5. Trial evaluations and the plugin's own state

**The decision:** Hamiltonian replica exchange and Monte Carlo moves evaluate
a trial in a second evaluation slot, then keep one of the two (page 4,
section 4). A QM plugin keeps state between steps: its SCF density or
orbitals, used as the next starting guess. How does a trial evaluation avoid
overwriting the guess the accepted state needs?

### Option A: the plugin knows nothing; trials overwrite its state

**Benefits**
- No interface support.

**Limitations**
- After a rejected trial, the next SCF starts from the trial's density, which
  belongs to other coordinates or another Hamiltonian.

**Performance**
- More SCF iterations after every rejected trial. That is costly when exchange
  attempts are frequent.

### Option B: evaluation slots in the interface

Each request carries the engine's slot number. The plugin keeps its restart
data per fragment and per slot, and the engine tells it which slot won.

```c
int amb_eval(void* handle, const amb_eval_request* req, amb_eval_result* res); /* req->slot */
int amb_commit(void* handle, int32_t frag_id, int32_t slot);   /* this slot's data is now current */
```

```cpp
const int trial = 1 - slots.current;
qm.eval(make_request(sys, partner, frag, trial), slots.eval[trial]);
if (metropolis_accept(/* ... */)) {
    slots.current = trial;
    qm.commit(frag, trial);                  // plugin keeps the trial's density as the guess
}                                            // rejected: plugin's current slot is untouched
```

**Benefits**
- The plugin's restart data follows the engine's choice exactly.
- Mirrors the engine's own two slots, so there's one concept to learn.

**Limitations**
- Plugins with restart state must store two copies per fragment. A plugin with
  no restart state ignores the slot (and reports it, section 6).

**Performance**
- After a rejected trial, the next SCF starts from the right guess, so it
  converges in its normal number of iterations.
- The memory cost is one extra density per fragment, small next to the QM
  work itself.

### Saving plugin state in checkpoints

The same per-fragment state is what a restart needs. An optional call returns
it as an opaque, plugin-owned byte buffer that the engine stores in its
checkpoint, and gives back at restart.

```c
int  amb_save(void* handle, int32_t frag_id, const uint8_t** bytes, int64_t* n);   /* plugin-owned */
void amb_release(void* handle, const uint8_t* bytes);
int  amb_load(void* handle, int32_t frag_id, const uint8_t* bytes, int64_t n);
```

The engine treats the bytes as opaque: it doesn't interpret them, it only
stores them with the system and returns them to the same plugin.

### Suggested choice: option B, plus optional save/load

**Why:** without slots, every rejected exchange costs a poorly converging SCF.
The slots match the engine's two-evaluation design, and save/load reuses the
same per-fragment state for checkpoints. Both are capabilities, so simple
plugins don't need them.

## 6. How a plugin reports what it supports

**The decision:** how does the engine learn, right after loading, what a
plugin can do, so that an impossible run is refused at setup rather than
producing wrong numbers?

The capabilities that pages 2 and 4 and this page rely on:

| Capability | Why the engine needs to know |
|-----------|------------------------------|
| virial | a virial-based barostat needs it (a Monte Carlo barostat doesn't) |
| periodic box | PME embedding, minimum-image distances |
| energy-only evaluation | FEP/MBAR energies at other λ values |
| per-fragment energies | λ-weighted providers (page 4, section 2) |
| embedding charges and their forces | electrostatic QM/MM embedding |
| MPI-parallel (uses the task communicator) | whether a task of more than one rank makes sense (section 8) |
| batching, maximum fragments per call | how the engine groups fragments |
| evaluation slots | trial evaluations (section 5) |
| save/load state | checkpoints and restarts |
| neighbor list wanted, cutoff | [page 6](06-neighbor-lists.md) |

### Option A: one versioned struct, filled once at load

```c
typedef struct {
    uint32_t struct_size;            /* sizeof as the plugin was compiled */
    uint32_t abi_version;
    uint32_t virial, periodic, energy_only, fragment_energies;
    uint32_t embedding, mpi_parallel, eval_slots, save_state;
    uint32_t max_batch_fragments;    /* 1 = no batching */
    uint32_t wants_neighbor_list;
    double   neighbor_cutoff_angstrom;
} amb_caps;
int amb_get_caps(void* handle, amb_caps* out);
```

```cpp
amb_caps raw{};  raw.struct_size = sizeof raw;
plugin.get_caps(&raw);
const PluginCaps caps = PluginCaps::from(raw);   // fields past raw.struct_size read as "no"
```

**Benefits**
- Every capability has a fixed name and type, checked by the compiler.
- `struct_size` lets new fields be added without breaking built plugins.

**Limitations**
- Each new capability needs a header change and a new interface version.

**Performance**
- Read once at setup.

### Option B: a query by name

```c
int amb_query(void* handle, const char* key, char* value, size_t value_len);
```

**Benefits**
- New keys need no header change; a plugin can report facts the engine
  didn't foresee (supported elements, maximum angular momentum).

**Limitations**
- Typos and value formats are checked only at run time; a misspelled key
  reads as "unknown".

**Performance**
- Read once at setup.

### Option C: the struct for the core, the query for extensions

```cpp
const PluginCaps caps = PluginCaps::from(read_caps_struct(plugin));   // strict, typed
if (run.needs_virial() && !caps.virial)
    throw SetupError("plugin 'dftb' has no virial: use a Monte Carlo barostat");
if (std::string max_l = plugin.query("qm.max_angular_momentum"); !max_l.empty())
    check_basis(basis, std::stoi(max_l));                             // plugin-specific
```

**Benefits**
- The checks every run depends on are strict and typed. Plugin-specific
  facts need no interface change.

**Limitations**
- Two mechanisms; each new capability needs a decision about where it goes.

**Performance**
- Read once at setup.

### Suggested choice: option C

**Why:** the table above is the core: every run's correctness depends on
those answers, so they get the typed struct. Everything plugin-specific goes
through the query. The rule for a missing capability is strict: the engine
refuses the run at setup with a message saying what to change. It never
substitutes a zero, for example a zero virial, which would give a wrong
pressure.

## 7. Tasks that share ranks

**The decision:** may a rank belong to more than one task, and if so, how do
the tasks share it?

The input maps the parts of a calculation onto MPI ranks (page 4). In the
layout originally asked for, the MM task and a QM task overlap, and every
rank that belongs to both must run them in the same order:

```mermaid
flowchart TB
    subgraph G["group 'qmmm' (128 ranks)"]
        direction LR
        R07["ranks 0–7"]
        R8["ranks 8–127"]
    end
    MMT["task 'mm': ranks 0–7"] --- R07
    QMT["task 'qm': ranks 0–127"] --- R07 & R8
    R07 -->|"each step, fixed order:<br/>1. mm  2. qm"| ORD["same order on every rank:<br/>the order of tasks in the input"]
```

### Option A: tasks are disjoint

Each rank belongs to exactly one task: one `MPI_Comm_split` of the group with
one color per rank (page 4, section 8).

**Benefits**
- Simple; no scheduling question.

**Limitations**
- Every task needs its own ranks, so MM ranks sit idle while QM runs, and
  the other way round.

**Performance**
- Tasks run at the same time, so a step takes as long as the slowest task:
  max(MM, QM).
- Uses the most ranks: 8 + 128 = 136 for the example above.

### Option B: tasks may overlap; shared ranks run their tasks in input order

```cpp
// One communicator per task; a rank outside the task gets MPI_COMM_NULL.
std::vector<Communicator> task_comms;
for (const TaskPlan& t : group_plan.tasks) {                 // input order
    const bool member = t.contains(group.rank());
    task_comms.push_back(group.split(member ? 0 : MPI_UNDEFINED, group.rank()));
}

// Each step: run my tasks in input order, the same order on every rank.
for (std::size_t t = 0; t < group_plan.tasks.size(); ++t)
    if (!task_comms[t].is_null())
        run_task(group_plan.tasks[t], task_comms[t], system, eval);
```

**Benefits**
- The original layout works: MM on ranks 0–7, QM on ranks 0–127, a second QM
  plugin on ranks 0–63 running after the first on the shared ranks.
- Disjoint tasks (option A) are a special case of the same code.

**Limitations**
- The order rule must hold everywhere: every rank runs its tasks in the order
  they appear in the input. That's what keeps collectives matched.
- A user can build a layout that is slow without being wrong (see below).

**Performance**
- On shared ranks, tasks run one after the other. In the example, ranks 0–7
  compute MM and then join QM, and the QM collectives wait for them. A step
  costs about MM + QM.
- It uses fewer ranks (128 instead of 136). When MM is small next to QM, the
  extra MM time is a small price for not reserving idle ranks. When they're
  similar, disjoint tasks are faster.

### Suggested choice: option B, with disjoint tasks as the default the converter writes

**Why:** it is the layout originally asked for. It costs only an ordering
rule that the engine enforces itself. Users choose overlap when ranks are
scarce and disjoint tasks when time matters, with the same input format.
Page 4's `TaskPlan` needs no change; the split becomes one call per task
instead of one per group. The fixed task order also keeps reductions in a
fixed order, which helps reproducibility.

## 8. Handing a communicator to a plugin

**The decision:** how does an MPI-parallel plugin get its task communicator,
given that MPI handles are not portable between MPI libraries?

### Option A: same MPI library; pass the communicator as its Fortran handle

```c
/* amber_plugin.h needs no <mpi.h>: MPI_Fint is a plain integer. */
int amb_create(void** handle, int32_t task_comm_f, const char* options);   /* collective */
```

```cpp
// Engine side: the Communicator owns the MPI_Comm; the plugin borrows it.
if (task.size() > 1 && !caps.mpi_parallel)
    throw SetupError("plugin 'qm' is serial but its task has 64 ranks");
plugin.create(MPI_Comm_c2f(task.handle()), options);   // plugin calls MPI_Comm_f2c
```

**Benefits**
- The plugin uses its communicator directly, with no copies.
- The C header stays MPI-free.

**Limitations**
- Valid only if both sides use the same MPI library. A plugin built against
  another MPI fails, possibly in confusing ways. The MPI Forum's standard ABI
  work (MPI 5.0) may remove this limit once implementations ship it.

**Performance**
- None: native MPI inside the plugin.

### Option B: a plugin with its own MPI runs as a separate worker job

```cpp
WorkerPlugin w = WorkerPlugin::launch(worker_command, shm_name);   // its own mpirun
for (int step = 0; step < nsteps; ++step) {
    w.shared().write(request);          // section 4's EvalRequest, in shared memory
    w.signal_and_wait();
    w.shared().read(result);
}
```

**Benefits**
- Any MPI library on either side.
- The same mechanism serves ML codes with conflicting library versions
  (section 9).

**Limitations**
- Launching a second MPI job next to the first depends on the cluster's
  scheduler.
- Errors and shutdown span two processes.

**Performance**
- One copy of the request and result per step through shared memory. For QM
  the copy is negligible. For a fast ML potential on a GPU it can be a real
  cost, unless device memory is shared between the processes.

### Option C: the engine does all MPI; plugins compute a slice

**Benefits**
- Plugins need no MPI at all.

**Limitations**
- Only for work that splits by atoms with no communication inside a step. A
  QM SCF or a message-passing ML model communicates internally, so this
  doesn't cover the plugins that need many ranks.

**Performance**
- Good for embarrassingly parallel per-atom work only.

### Option D: A or B, declared by the plugin

The capability report (section 6) says whether the plugin takes the engine's
communicator (A), must run as a worker (B), or is serial.

**Benefits**
- Plugins built with the engine's MPI run at full speed, and others still
  run.

**Limitations**
- Two paths to maintain, and users should know which mode a plugin uses (the
  engine prints it at setup).

**Performance**
- Each plugin runs at the speed of its own mode.

### Suggested choice: option D, with option A as the normal case

**Why:** most plugins will be built with the engine's MPI, and for them
option A costs nothing. The worker path keeps prebuilt or conflicting
plugins usable, and it's the same mechanism section 9 needs anyway. Option C
is not general enough for the QM codes that motivate MPI in plugins.

## 9. ML codes that need different library versions

**The decision:** how does a run work when two plugins need library stacks
that cannot share one process?

The ML runtime starts with PyTorch (decided), which narrows the problem
without removing it: two models may still need two PyTorch or CUDA versions.

An ML potential is a trained model plus the library that runs it: PyTorch or
its C++ form LibTorch, TensorFlow, JAX, often a specific CUDA version, and
sometimes a Python interpreter. These libraries are large, and a model is
often built and tested against one exact version. One model's plugin may need
LibTorch 2.1 with CUDA 11.8; another may need LibTorch 2.5 with CUDA 12.4.

Loading a plugin with `dlopen` puts it, and the libraries it depends on, into
the engine's own process. Two versions of the same library in one process
usually do not work: on Linux the second plugin's dependency often resolves
to the copy already loaded under the same name, or the two copies clash over
shared global state (one CUDA context per device, one Python interpreter per
process). Loading with `RTLD_LOCAL` keeps a plugin's own symbols private, but
in general does not stop its dependencies from colliding. (This is a general
description of how shared libraries behave; whether a particular pair of
library versions can coexist has to be tested case by case.)

So a simulation with two ML regions, or an ML region plus a QM code with its
own dependencies, may need two library stacks that cannot share a process.

Two ways out have been proposed: run such a plugin as a separate worker
process, behind the same plugin interface, or ship one engine build per
pinned library stack.

| | In-process plugin | Worker process |
|-|-------------------|----------------|
| Library stack | must match the engine and other plugins | its own |
| Per-step cost | a function call | write coordinates, signal, wait, read forces |
| GPU data | pointers on the engine's stream (zero copy) | copied, unless device memory is shared between processes |
| A crash | takes down the run | can be detected and reported |

```mermaid
flowchart LR
    subgraph P1["Engine process"]
        ENG["Engine<br/>step loop"]
        IN["ML plugin A<br/>LibTorch 2.5"]
        PROXY["Worker proxy<br/>(same C interface)"]
    end
    SHM[("Shared memory<br/>coords in,<br/>forces out")]
    subgraph P2["Worker process"]
        WK["ML plugin B<br/>LibTorch 2.1"]
    end
    ENG -->|"eval: pointers"| IN
    ENG -->|"eval: pointers"| PROXY
    PROXY <-->|"copy +<br/>signal"| SHM
    SHM <--> WK
```

To the engine, plugin B looks like any plugin: a proxy implements the same C
interface and forwards the work. Only the proxy knows a second process
exists.

### Option A: out-of-process workers behind the same plugin interface

```cpp
// Engine side: a proxy with the same interface as an in-process plugin.
class WorkerProxy final : public PluginInstanceBase {
public:
    WorkerProxy(const std::string& worker_exe, const FragmentPlans& fragments);
    void eval(const EvalRequest& req, EvalResult& res) override {
        shm_.write(req);                          // section 4's request, serialized
        shm_.post_request();                      // wake the worker
        if (!shm_.wait_reply(timeout_))
            throw PluginError("ML worker did not answer within " + to_string(timeout_));
        shm_.read(res);                           // energy and forces
    }
private:
    SharedSegment shm_;        // owns the mapping; unmaps in its destructor
    Process       worker_;     // owns the child process; stops it in its destructor
    std::chrono::milliseconds timeout_{10000};
};
```

**Benefits**

- Any combination of library versions can run in one simulation.
- Plugins need no change: the worker loads an ordinary plugin library.
- A worker crash can be reported cleanly instead of killing the run.
- The same mechanism can host an MPI-parallel plugin built with another MPI
  library (section 8, option B).

**Limitations**

- A copy and a synchronization every step. For an expensive ML model this
  may be small next to the inference; for a cheap one it may dominate.
- Direct GPU-to-GPU passing (on the engine's stream) is lost, unless device
  memory is shared between processes (CUDA IPC), which brings its own
  constraints.
- Two processes to start, place on the right GPU, and shut down; error
  handling spans both.

**Performance**

- One copy of the request in and the result out per step, plus a wake-up of
  the worker. For a large ML model whose inference takes milliseconds, that is
  small. For a cheap model it can be comparable to the model itself.
- GPU data leaves the device unless CUDA IPC shares device memory between the
  processes.

### Option B: one build per library stack

The engine and its plugins are built together against one fixed stack. A run
may load only plugins from that stack; the engine checks at load.

```cpp
// Each plugin reports the stack it was built against (a capability, section 6).
const std::string engine_stack = "torch-2.5.1+cu124";   // fixed at build time

void check_stack(const LoadedPlugin& p) {
    std::string s = p.capabilities().runtime_stack;      // copied from a C string
    if (!s.empty() && s != engine_stack)
        throw SetupError("plugin '" + p.name() + "' was built for " + s +
                         " but this engine uses " + engine_stack +
                         "; use the matching engine build");
}
```

**Benefits**

- In-process speed: function calls and zero-copy GPU pointers.
- One process to launch, debug and profile.
- Simple to reason about: what is loaded is what was tested together.

**Limitations**

- Two models that need different stacks cannot run in one simulation.
- One engine build per supported stack multiplies the builds to ship and
  test.
- Updating the stack for one model forces every plugin in that build to move
  with it.

**Performance**

- Function-call cost and zero-copy GPU pointers on the engine's stream.

### Option C: both, chosen per plugin

Plugins load in-process by default. When a plugin's stack conflicts with the
engine's or another plugin's, it runs as a worker, either because the input
asks for it or because the engine detects the mismatch at load.

```cpp
for (const PluginSpec& spec : input.plugins()) {
    bool conflict = stack_of(spec.library) != engine_stack;
    if (spec.mode == Mode::Worker || conflict)
        plugins.push_back(make_worker_proxy(spec));     // option A
    else
        plugins.push_back(load_in_process(spec));       // option B
}
// The step loop calls plugins[i].eval(...) the same way for both kinds.
```

**Benefits**: plugins that agree run at full speed; plugins that do not can
still run; the choice is per plugin and invisible to the step loop.

**Limitations**: both mechanisms to build, document and test; detecting a
conflict reliably is not trivial (a stack label must be reported and kept
honest), and a wrong guess shows up as a crash at load or a slow run.

**Performance**

- Agreeing plugins keep in-process speed; only the conflicting one pays the
  worker's per-step copy.

### Suggested choice: option C, in-process by default, workers when stacks conflict

**Why:**
- With PyTorch as the first runtime, most runs will have one stack and load
  everything in-process at full speed.
- The worker path is needed anyway for plugins built with another MPI library
  (section 8), so supporting it for library conflicts adds little.
- The plugin reports its stack as a capability (section 6, the query by name:
  `runtime.stack`), and the engine decides at setup and prints which mode
  each plugin runs in. Because the proxy has the same interface,
  fragments, requests, evaluation slots and capabilities work the same in
  both modes.

## What else it affects

- [Page 2, data structures](02-data-structures.md): coordinates and forces
  cross as the interleaved arrays; plugin specs ride the broadcast; instances
  follow the "resources are recreated" rule.
- [Old page 4, multiple systems, QM/MM and the input](earlier/old-04-input-file-format.md):
  fragments are the `ProviderUse`s of the systems' Hamiltonians; groups,
  tasks and virtual rank ranges are set there, and tasks decide which ranks
  create which instance; tasks may overlap (section 7).
- [Page 6, neighbor lists](06-neighbor-lists.md): the neighbor list crosses
  as offsets plus indices; whether a plugin wants it is a capability.
- [Page 9, QM and ML regions](09-qm-ml-regions.md): each QM region is a
  fragment; mutual polarization between regions shapes what a request holds;
  several QM regions run on separate or overlapping tasks.
- Executables: one build per stack multiplies the build matrix; workers add a
  worker executable per stack instead.
- Precision per region: ML models usually run in `float32`; a worker boundary
  is a natural place to convert, which the guidelines' "convert at phase
  boundaries" rule already suggests.
- ARCHITECTURE §10: zero-copy GPU passing (for example through DLPack) on the
  engine's stream is what an in-process plugin keeps and a worker loses.
- Licensing: a self-contained C header makes separate builds possible.
  Whether a GPL plugin and a proprietary engine form one combined work is a
  legal question, not settled here.
