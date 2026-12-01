# 5. MPI rank groups and MPI-parallel plugins

Survey questions: **Q27** (rank groups per force provider), **Q28** (MPI
across the plugin interface).

## The concern, in the operator's words

> The input JSON-like data structure should also apply a mapping between
> models and MPI processes. For example, the underlying MM calculation
> performed by the main program may use ranks 1–8, but the QM/MM plugin may
> use ranks 1–128. If there were multiple QM/MM plugins, they would be run in
> sequence if their ranks overlapped. Anything can overlap the main program's
> MM calculation. This also means the plugins should also accept an MPI
> communicator, if the program is compiled with MPI support. How can I write
> the plugin interface to support this? Or do I need separate interfaces, such
> that plugin authors need to write two implementations of the interface? Or
> perhaps MPI support is one of the features I should be able to query from a
> plugin, and then raise an exception if it only supports serial but it was
> assigned multiple ranks.

> Can each force provider run on its own group of MPI ranks? How does an MPI
> plugin receive its communicator? Passing `MPI_Comm` as a `void*`, or as the
> Fortran handle, only works if the host and plugin are built against the same
> MPI library.

An MPI communicator is one more thing that crosses the plugin boundary, so
the decided boundary rules on [page 2](02-plugin-interface.md#how-data-crosses-the-boundary-decided)
apply: plain C at the boundary, no C++ types, errors as codes.

## The problem in plain words

On a cluster, a run is many copies of the program working together, one per
CPU core or GPU. Each copy is an **MPI rank**, numbered from 0. Ranks talk
through MPI, the Message Passing Interface. A **communicator** is MPI's handle
for a group of ranks that talk to each other; `MPI_COMM_WORLD` holds all of
them. A **collective** call (a sum over ranks, a broadcast) must be called by
every rank of its communicator, or the run hangs.

The MM part and each QM or ML plugin may scale very differently. MM on a GPU
might run best on 8 ranks; a QM code might want 128. Two questions follow.

- **Q27, rank groups.** Can each **force provider** (the MM part, each
  plugin) run on its own group of ranks? Then each runs at its best size, but
  every step the engine must send coordinates to each group and gather forces
  back, and providers whose groups overlap must run one after the other.
- **Q28, MPI across the interface.** An MPI-parallel plugin needs a
  communicator. A communicator can only be handed across the plugin interface
  when the engine and the plugin are built against the **same MPI library**:
  `MPI_Comm` is an integer in some MPI implementations and a pointer in others.
  Loading two different MPI libraries into one process is unsafe.

A proposal from another AI model (Gemini), supplied by the operator in two
parts, covers both. Its example, renumbered here from 0 because MPI ranks run
0..127 (the proposal wrote 1..128):

| Provider | Ranks | Communicator |
|----------|-------|--------------|
| MM (engine) | 0–7 | split from `MPI_COMM_WORLD` |
| QM/MM plugin A | 0–127 | `MPI_COMM_WORLD` or a copy |
| QM/MM plugin B | 0–63 | split |

Plugins A and B share ranks 0–63, so on those ranks the engine runs A's
evaluation to completion, then B's. Ranks 64–127 are in A only. The proposal
keeps one C interface, with MPI support as a capability the plugin reports
(`EXT_CAP_MPI`); the engine refuses, at setup, a group of more than one rank
for a plugin without it, rather than run duplicate serial work. Ranks outside
a plugin's group get `MPI_COMM_NULL` (MPI's "no communicator") and do not
call its `eval`.

For plugins whose MPI library differs from the engine's, the second part of
the proposal names three patterns: same library, pass the communicator
(**A**); a different library, run the plugin as a separate worker process that
exchanges data through shared memory (**B**); or keep MPI out of plugins and
let the engine do all reductions (**C**). These are the options of Q28.

## The picture

```mermaid
flowchart TB
    subgraph W["MPI_COMM_WORLD: ranks 0–127"]
        subgraph G1["ranks 0–7"]
            MM["MM provider"]
        end
        subgraph G2["ranks 0–63"]
            PB["plugin B"]
        end
        subgraph G3["ranks 0–127"]
            PA["plugin A"]
        end
    end
    X[("coordinates<br/>on ranks 0–7")]
    R[("summed forces<br/>and energies")]
    X -->|"broadcast<br/>each step"| PA & PB
    MM -->|"forces"| R
    PA -->|"1st on shared ranks"| R
    PB -->|"2nd on shared ranks"| R
    R -->|"next step"| X
```

The broadcast and the gather are the cost of separate groups. Where the
groups sit relative to GPUs and nodes decides whether that cost is small.

## Rank groups (Q27)

The code on this page is illustration, simplified to show one idea each. It
is not proposed code. Engine-side objects own their data in C++ containers;
raw pointers appear only where a handle or buffer goes to a plugin.

### Q27-A: one group for the whole simulation

```cpp
// Every provider runs on all ranks; no data moves between groups.
MPI_Comm world = MPI_COMM_WORLD;
mm.setup(world);                       // MM decomposes over all ranks
for (auto& p : plugins) p.setup(world);

for (int step = 0; step < nsteps; ++step) {
    mm.accumulate_forces(state);       // +=
    for (auto& p : plugins) p.accumulate_forces(state);   // all ranks call each
    reduce_forces(world, state);       // one sum over all ranks
    integrate(state);
}
```

**Benefits**

- Simplest: one communicator, no data moved between groups.
- Every provider sees every rank; no scheduling of overlapping groups.

**Limitations**

- Every provider runs at the same rank count; MM may slow down on too many
  ranks, and a QM code may get too few.
- Providers run one after the other on all ranks; nothing overlaps.

### Q27-B: each provider gets its own group from the input

```cpp
struct RankGroup {
    std::vector<int> world_ranks;      // from the input, e.g. 0..63
    MPI_Comm comm = MPI_COMM_NULL;     // MPI_COMM_NULL on ranks outside
    bool contains(int r) const;
};

RankGroup make_group(std::vector<int> ranks) {
    RankGroup g{std::move(ranks)};
    int me; MPI_Comm_rank(MPI_COMM_WORLD, &me);
    int color = g.contains(me) ? 0 : MPI_UNDEFINED;   // outside: no communicator
    MPI_Comm_split(MPI_COMM_WORLD, color, me, &g.comm);
    return g;
}

// Each step: move coordinates to each group, run, gather forces back.
for (Provider& p : providers) {
    if (!p.group.contains(me)) continue;          // must not call a collective eval
    broadcast_coordinates(state, p.group);
    p.accumulate_forces(state);                   // collective within p.group
}
gather_forces(state, providers);                  // fixed order: deterministic
```

**Benefits**

- Each provider runs at the rank count that suits it.
- Disjoint groups can run at the same time, overlapping MM with QM.
- The same mechanism can serve replicas: a replica is a rank group
  (Q24, [page 1](01-topology-replicas-sampling.md)).

**Limitations**

- Coordinates out and forces back every step, between groups.
- Overlapping groups run one after the other on shared ranks; the scheduler
  must know the groups at setup to plan each step.
- `eval` becomes a collective: every rank in a group must call it, ranks
  outside must not, and an error on one rank must reach all of them, or the
  run hangs. The interface has to say so.

### Q27-C: one group first, designed for per-provider groups later

```cpp
// Every provider already carries a RankGroup; in the first release all are WORLD.
struct Provider {
    RankGroup group = RankGroup::world();   // later: from the input
    // ...
};
// The step loop is written as in Q27-B (contains(), broadcast, gather),
// but with one group the broadcast and gather are no-ops.
```

**Benefits**: the first release is as simple to run as Q27-A, while the
interfaces and step loop do not need rewriting when groups arrive.

**Limitations**: code paths for separate groups exist but are not exercised
until later, so their bugs surface later; the "designed for" claim is only as
good as the tests that check it.

## MPI across the plugin interface (Q28)

### Q28-A: same MPI library only; pass the communicator

```c
/* In the shared C header (MPI-free: <mpi.h> is not included here). */
typedef struct {
    int   has_mpi;        /* 1 if this instance runs on a group */
    void* mpi_comm_ptr;   /* points to the group's MPI_Comm; NULL if none */
    int   group_rank;     /* 0 .. group_size-1 */
    int   group_size;
} ext_mpi_t;
```

```cpp
// Engine side: the RankGroup owns the communicator; the plugin borrows it.
ext_mpi_t m{1, &group.comm, group.rank(), group.size()};
if (group.size() > 1 && !caps.mpi)
    throw SetupError("plugin 'qm' is not MPI-capable but was given 64 ranks");
plugin.create_with_mpi(config, &m);   // valid only if both use the same MPI build
```

**Benefits**

- Zero overhead: the plugin uses its communicator directly.
- The C header does not need `<mpi.h>`.

**Limitations**

- Works only when the engine and plugin are built against the same MPI
  library; a binary plugin built with another MPI fails, possibly in
  confusing ways. Recent MPI standard work on a common ABI may ease this
  later.
- Plugin authors must build per MPI library, which multiplies builds (Q16).

### Q28-B: a plugin with its own MPI runs as a separate worker

```cpp
// The engine talks to a worker process through shared memory; the worker
// starts its own MPI job with its own library.
WorkerPlugin w = WorkerPlugin::launch("mpirun -n 64 qm_worker", shm_name);
for (int step = 0; step < nsteps; ++step) {
    w.shared().write_coordinates(state.x, state.y, state.z, state.box);
    w.signal_and_wait();                          // worker computes
    w.shared().accumulate_forces(state.fx, state.fy, state.fz);   // +=
}
```

**Benefits**

- Any MPI library on either side; no shared process state.
- The same worker mechanism can serve ML codes with conflicting library
  versions ([page 6](06-ml-library-versions.md), Q19).

**Limitations**

- A copy and a synchronization every step; GPU-to-GPU passing is lost unless
  device memory is shared between processes.
- Launching and placing a second MPI job alongside the first depends on the
  cluster's scheduler and is not portable.
- Error handling and shutdown span two processes.

### Q28-C: the engine does all MPI; plugins compute their share

```cpp
// Each rank's plugin copy computes forces for its slice of atoms, MPI-free.
AtomSlice mine = slice_for_rank(region, group.rank(), group.size());
std::vector<double> fx(n, 0.0), fy(n, 0.0), fz(n, 0.0);
plugin.eval_slice(handle, mine.size(), mine.indices.data(),
                  state.x.data(), state.y.data(), state.z.data(),
                  &e_local, fx.data(), fy.data(), fz.data());
MPI_Allreduce(MPI_IN_PLACE, fx.data(), n, MPI_DOUBLE, MPI_SUM, group.comm);
// ... likewise fy, fz, e_local; then state.fx[i] += fx[i] ...
```

**Benefits**

- Plugins need no MPI at all; one plugin build works with any engine build.
- The engine controls the order of reductions, which helps determinism (Q8).

**Limitations**

- Works only for work that splits cleanly by atoms with no communication
  inside a step. A QM SCF, or a message-passing ML model, communicates
  inside its own calculation, so it needs A or B.

### Q28-D: A and B, declared per plugin

A plugin's capability report ([page 2](02-plugin-interface.md)) says whether
it can take the engine's communicator (A) or must run as a worker (B).

```cpp
switch (caps.mpi_mode) {
    case MpiMode::SharedLibrary: plugin.create_with_mpi(config, &m);       break;
    case MpiMode::Worker:        plugin = WorkerPlugin::launch(cmd, shm);   break;
    case MpiMode::None:          if (group.size() > 1) throw SetupError(/*...*/);
}
```

**Benefits**: plugins built with the engine's MPI run at full speed; others
still run.

**Limitations**: the engine maintains both paths; users must know which mode
each plugin needs, and the worker's per-step cost may surprise them.

## What else it affects

- [Page 1](01-topology-replicas-sampling.md), **Q24**: replicas over MPI can
  use the same rank groups.
- [Page 2](02-plugin-interface.md), **Q18**: MPI support (and its mode) is a
  capability.
- [Page 6](06-ml-library-versions.md), **Q19**: one worker mechanism could
  serve both conflicting MPI libraries and conflicting ML libraries.
- **Q2** (scale target): a single-GPU first release may need no rank groups.
- **Q5** (regions on different devices): overlapping MM and QM is the same
  scheduling problem.
- **Q8** (determinism): running overlapping groups in a fixed order keeps
  reductions in a fixed order.
- **Q16** (executables): per-MPI plugin builds multiply the build matrix.

## The survey questions

- **Q27** Can each force provider (the MM part, each plugin) run on its own
  group of MPI ranks: no, one group for all; yes, from the input; or one group
  first, designed so per-provider groups can be added?
- **Q28** How should an MPI-parallel plugin run alongside the engine's MPI:
  same MPI library with a communicator passed; a separate worker process with
  shared memory; the engine does all MPI communication; or A and B declared
  per plugin?
