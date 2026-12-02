# 5. MPI: tasks that share ranks, and plugins with their own MPI

> **Draft (2026-12-02), new page format.** The user-facing side (groups,
> tasks, virtual rank ranges in the input) moved to
> [page 13](13-input-file-format.md). This page covers what happens
> underneath: tasks whose ranks overlap, and plugins that need MPI.

1. [Tasks that share ranks](#1-tasks-that-share-ranks)
2. [Handing a communicator to a plugin](#2-handing-a-communicator-to-a-plugin)

Each option has **Benefits**, **Limitations** and **Performance** lists and
each decision ends with a **suggested choice** for discussion. Code samples
are modern C++ (C++20); MPI handles and raw pointers appear only at the MPI
and plugin C interfaces.

## Introduction

The input maps the parts of a calculation onto MPI ranks (page 13). The
original idea was broader than disjoint blocks: the MM part might use ranks
0–7 while a QM/MM plugin uses ranks 0–127. Several QM plugins whose ranks
overlap run one after another on the shared ranks, and anything may overlap
the MM part. Plugins then need a communicator. MPI support should be a
capability the engine can query, so that a serial plugin given several ranks
is refused at setup instead of silently repeating the same work on every
rank.

Two things make this harder than it looks:
- **A collective call** (a broadcast, a sum) must be made by every rank of its
  communicator, in the same order relative to other collectives. When ranks
  belong to several tasks, the order in which each rank runs its tasks must
  be the same everywhere, or the run hangs.
- **`MPI_Comm` is not portable between MPI libraries**: it is an integer in
  some implementations and a pointer in others. A communicator can cross the
  plugin interface only when engine and plugin are built against the same MPI
  library.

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

## 1. Tasks that share ranks

**The decision:** may a rank belong to more than one task, and if so, how do
the tasks share it?

### Option A: tasks are disjoint

Each rank belongs to exactly one task: one `MPI_Comm_split` of the group with
one color per rank (page 13, section 8).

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
Page 13's `TaskPlan` needs no change; the split becomes one call per task
instead of one per group.

## 2. Handing a communicator to a plugin

**The decision (Q28):** how does an MPI-parallel plugin get its task
communicator, given that MPI handles are not portable between MPI libraries?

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
    w.shared().write(request);          // page 2's EvalRequest, in shared memory
    w.signal_and_wait();
    w.shared().read(result);
}
```

**Benefits**
- Any MPI library on either side.
- The same mechanism serves ML codes with conflicting library versions
  ([page 6](06-ml-library-versions.md)).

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

The capability report (page 2) says whether the plugin takes the engine's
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
plugins usable, and it's the same mechanism page 6 needs anyway. Option C is
not general enough for the QM codes that motivate MPI in plugins.

## What else it affects

- [Page 13](13-input-file-format.md): groups, tasks and virtual rank ranges;
  tasks may overlap (section 1 here).
- [Page 2](02-plugin-interface.md): `amb_create` receives the task
  communicator; MPI mode is a capability; the worker path reuses the
  request and result types.
- [Page 4](04-multiple-qm-regions.md): several QM regions on separate or
  overlapping tasks.
- [Page 6](06-ml-library-versions.md): the worker process for conflicting
  libraries.
- [Page 9](09-precision-and-determinism.md): the fixed task order also keeps
  reductions in a fixed order, which helps reproducibility.
