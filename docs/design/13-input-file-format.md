# 13. The input file: systems, rank groups and tasks

> **Draft (2026-12-02).** New page, written from the operator's comments of
> 2026-12-02 (`docs/sources/operator-session-2026-12-02.md`). It overlaps with
> [page 5 (MPI rank groups)](05-mpi-rank-groups.md) and
> [page 11 (files, input, Python)](11-files-input-python.md); those pages will
> be folded into this one or trimmed once this draft is agreed.

This page asks how a user describes a run: which systems it contains, how
the MPI ranks are divided among them, and which ranks inside a group do which
part of the work.

1. [Reading the existing Amber inputs](#1-reading-the-existing-amber-inputs)
2. [Several systems in one run, and on one rank](#2-several-systems-in-one-run)
3. [Dividing the ranks into groups](#3-dividing-the-ranks-into-groups)
4. [Assigning ranks inside a group to tasks](#4-assigning-ranks-inside-a-group-to-tasks)
5. [The new input format](#5-the-new-input-format)
6. [Alchemical end states: one topology, or two systems](#6-alchemical-end-states-one-topology-or-two-systems)
7. [What replica exchange and free-energy methods require](#7-what-replica-exchange-and-free-energy-methods-require)

As on [page 0](00-data-structures.md), each option has **Benefits**,
**Limitations** and **Performance** lists and each section ends with a
**suggested choice** for discussion. Code samples are modern C++ (C++20):
data in standard containers, raw pointers and handles only at the MPI C
interface, and no `new`.

## Introduction

Today a run with several systems (λ windows, replicas of a replica exchange)
is described by a **groupfile**: one line per system, each line the command
line of a separate sander or pmemd instance. This follows from how sander and
pmemd are built:

- **One system per process.** Both keep the system in global (module) memory,
  so a process can hold only one. Twelve λ windows need at least twelve MPI
  processes, even on a GPU node with four cores that could hold all twelve.
- **Uniform groups.** pmemd's MPI mode splits the ranks into equal groups,
  one per groupfile line. That fits when every system costs the same. It
  stops fitting when one system is pure MM and another is pure QM: the QM
  system may need hundreds of cores while the MM system scales to about 32.
- **No division inside a system.** When one system mixes a cheap method and
  an expensive one (MM with ab initio QM), all of its ranks run the same code,
  so the MM part runs on the QM part's core count, or the QM part is starved.

In C++ a system is an object (page 0), so these limits are not needed. The
new input format should let the user say:
- which systems exist;
- how many ranks each **group** gets, sizes chosen per group;
- which systems each group holds, several per group if desired;
- inside a group, which ranks do which **task**. For example, in a group of
  6 ranks, ranks 0–1 compute the MM part and ranks 2–5 the semiempirical QM
  part.

The rank numbers inside a group are virtual: "rank 2 of this group" is mapped
onto a real MPI rank when the run starts. The user writes the layout once,
for any machine.

```mermaid
flowchart TB
    W["MPI_COMM_WORLD<br/>(ranks 0–37)"]
    W -->|"split by group"| G0 & G1 & G2
    subgraph G0["group 'windows' (4 ranks)<br/>systems: λ = 0.0, 0.1, ... 1.0 (11 systems)"]
        T0["task 'mm': ranks 0–3"]
    end
    subgraph G1["group 'qmmm' (32 ranks)<br/>system: complex with QM region"]
        T1a["task 'mm': ranks 0–1"]
        T1b["task 'qm': ranks 2–31"]
    end
    subgraph G2["group 'ref' (2 ranks)<br/>system: pure MM reference"]
        T2["task 'mm': ranks 0–1"]
    end
```

## 1. Reading the existing Amber inputs

**The decision (already made, Q13):** read parm7, rst7, NetCDF, DISANG and
mdin unchanged, and add a new input format with a converter from mdin. What
remains is how the groupfile fits in.

### Suggested choice: read groupfiles through the converter

A groupfile becomes a new-format input with one group per line: equal sizes,
one system each, one task using all of the group's ranks. That reproduces
pmemd's behavior exactly. Users then edit the generated input to use what the
groupfile can't express (unequal groups, several systems per group, tasks).

```cpp
// Converter: each groupfile line becomes one group with one system.
RunPlan from_groupfile(const std::vector<std::string>& lines, int world_size) {
    RunPlan plan;
    const int size = world_size / static_cast<int>(lines.size());   // pmemd's rule
    for (const auto& line : lines) {
        const MdinRun run = parse_command_line(line);   // -i, -p, -c, -o ...
        plan.systems.push_back(system_from_mdin(run));
        plan.groups.push_back({.name = run.name, .size = size,
                               .systems = {plan.systems.size() - 1},
                               .tasks = {{"all", 0, size}}});
    }
    return plan;
}
```

**Why:** old inputs keep working with no special code path in the engine. The
engine reads only one plan format, and the converter is the single place
that knows groupfile rules.

## 2. Several systems in one run

**The decision:** can one group (and so one rank) hold more than one system?

### Option A: one system per group (the groupfile model)

**Benefits**
- Simple, and identical to today.

**Limitations**
- Twelve λ windows need at least twelve ranks, even where fewer would do.

**Performance**
- A GPU node with few cores can't run more windows than it has cores, even if
  the GPU has room for all of them. The GPU stays underused.

### Option B: a group holds a list of systems

```cpp
struct GroupPlan {
    std::string name;
    int size = 1;                           // ranks in this group
    std::vector<std::size_t> systems;       // indices into RunPlan::systems
    std::vector<TaskPlan> tasks;            // section 4
};

// On each rank of the group: all of the group's systems, stepped in turn
// (or batched on the GPU), each with its own state and evaluations (page 0).
for (auto& sys : my_group.systems) step(sys);
```

**Benefits**
- Many λ windows on one GPU node with few cores, as the operator described.
- Exchanges between systems of the same group need no MPI messages.

**Limitations**
- The step loop must handle several systems per rank. Page 0's design (no
  global state, one `System` object each) already makes that natural.

**Performance**
- Systems in one group share the group's ranks, so their steps run one after
  another on the CPU, or together in one batch on a GPU. For small systems on
  a GPU, batching fills the device. On CPUs, one system per group is usually
  faster, and the user can still choose that.

### Suggested choice: option B

**Why:** it removes the one-system-per-process limit, which is the main
reason groupfiles exist. It costs nothing when a user asks for one system per
group.

## 3. Dividing the ranks into groups

**The decision:** how are the ranks divided among groups?

### Option A: equal groups (pmemd's rule)

**Benefits**
- Nothing to specify.

**Limitations**
- Wrong whenever systems differ in cost (pure MM next to pure QM).

**Performance**
- The cheap groups finish each step and wait for the expensive one, so many
  ranks sit idle.

### Option B: a size per group, given in the input

```cpp
// Split MPI_COMM_WORLD by group; sizes come from the plan.
Communicator split_into_groups(const RunPlan& plan, const Communicator& world) {
    int color = 0, first = 0;
    for (int g = 0; g < static_cast<int>(plan.groups.size()); ++g) {
        if (world.rank() < first + plan.groups[g].size) { color = g; break; }
        first += plan.groups[g].size;
    }
    return world.split(color, world.rank());   // wraps MPI_Comm_split
}

class Communicator {                           // owns an MPI communicator
public:
    Communicator split(int color, int key) const {
        MPI_Comm out = MPI_COMM_NULL;
        MPI_Comm_split(comm_, color, key, &out);   // C interface
        return Communicator(out);
    }
    int rank() const { int r = 0; MPI_Comm_rank(comm_, &r); return r; }
    ~Communicator() { if (owned_ && comm_ != MPI_COMM_NULL) MPI_Comm_free(&comm_); }
    // move-only: copying would free the same communicator twice
    Communicator(Communicator&& o) noexcept : comm_(std::exchange(o.comm_, MPI_COMM_NULL)),
                                              owned_(o.owned_) {}
    Communicator(const Communicator&) = delete;
private:
    explicit Communicator(MPI_Comm c, bool owned = true) : comm_(c), owned_(owned) {}
    MPI_Comm comm_ = MPI_COMM_NULL;
    bool owned_ = true;
};
```

The input is checked at start-up: the group sizes must add up to the number
of ranks the job was started with, or the run stops with a message naming
both numbers.

**Benefits**
- The user matches ranks to cost: 32 ranks for the QM group, 2 for the MM
  reference.
- Equal groups remain available (the converter writes them).

**Limitations**
- The user must know roughly what each system costs.

**Performance**
- Ranks go where the work is, which is the whole point. Idle time depends on
  how well the user balances the groups.

### Option C: sizes chosen automatically from estimated costs

**Benefits**
- No tuning by the user.

**Limitations**
- Cost models for QM, ML and MM methods on different hardware are hard to get
  right. A wrong estimate is worse than a user's choice, because it's hidden.

**Performance**
- Good only as far as the cost model is good.

### Suggested choice: option B, with option C perhaps later as a helper that suggests sizes

**Why:** the user knows the cost of an ab initio QM region far better than any
model we could ship. Explicit sizes are predictable and easy to check. An
automatic helper can later write suggested sizes into the input for the user
to accept or change.

## 4. Assigning ranks inside a group to tasks

**The decision:** inside one group, can different ranks do different parts
of the calculation?

This matters most when a system mixes a cheap method and an expensive one. MM
for a solvated protein may scale to about 32 ranks, while an ab initio QM
region in the same system can use hundreds. If all of the group's ranks must
run every part, either the MM part runs on far more ranks than it can use, or
the QM part gets far fewer than it needs.

### Option A: every rank of the group runs every part

**Benefits**
- Simple: one communicator per group.

**Limitations**
- The group size must suit every part at once, which is impossible when the
  parts scale differently.

**Performance**
- With 200 ranks, the MM part spends most of its time in communication. With
  32 ranks, the QM part runs several times slower than it could.

### Option B: tasks with rank ranges inside the group

The input names the tasks of a group and gives each a range of the group's
virtual ranks. The engine creates one communicator per task (an `MPI_Comm_split`
of the group communicator) and gives each force provider the communicator of
its task.

```cpp
struct TaskPlan {
    std::string name;      // "mm", "qm", ...: which force provider(s) it runs
    int first = 0;         // first virtual rank within the group
    int count = 1;         // number of ranks
};

// On each rank: find my task in my group and make its communicator.
Communicator split_into_tasks(const GroupPlan& g, const Communicator& group) {
    int color = -1;
    for (int t = 0; t < static_cast<int>(g.tasks.size()); ++t)
        if (group.rank() >= g.tasks[t].first &&
            group.rank() <  g.tasks[t].first + g.tasks[t].count) { color = t; break; }
    return group.split(color < 0 ? MPI_UNDEFINED : color, group.rank());
}
```

Each step, the tasks' results meet on the group communicator: the QM task
sends its energy and its forces on QM and link atoms to the MM task, which
integrates. Whether tasks may overlap (one rank in two tasks, running them
one after the other) is a further choice. Page 5 discusses it for rank groups
in general.

**Benefits**
- Each part runs on the number of ranks it scales to.
- The layout is written once, in virtual ranks, so it works on any machine
  with enough ranks.

**Limitations**
- The parts must exchange data across task communicators every step, which is
  a defined interface between force providers. Page 2's plugin interface
  needs to allow it.
- The user chooses the ranges (as in section 3).

**Performance**
- The expensive task gets the ranks it can use, and the cheap task doesn't
  waste ranks on communication.
- The two tasks can run at the same time, so the step takes as long as the
  slower task, not the sum of both, when their work is independent within a
  step (for example MM forces and QM forces from the same coordinates).

### Suggested choice: option B, tasks with virtual rank ranges

**Why:** it is the only option that lets a cheap method and an expensive one
share a system without one of them running at the wrong scale. It also
generalizes cleanly: a group with one task using all of its ranks is exactly
option A.

## 5. The new input format

**The decision (already made, Q13):** a new structured input format (JSON),
with a converter from mdin. Below is what an input with the features of
sections 2–4 could look like. The key names are illustrations, not a
proposal for the final names.

```json
{
  "systems": [
    { "name": "lambda_0.0", "topology": "complex.parm7", "coordinates": "eq.rst7",
      "settings": "md.json", "lambda": 0.0 },
    { "name": "lambda_0.1", "topology": "complex.parm7", "coordinates": "eq.rst7",
      "settings": "md.json", "lambda": 0.1 },
    { "name": "qmmm", "topology": "complex.parm7", "coordinates": "eq.rst7",
      "settings": "qmmm.json" }
  ],
  "groups": [
    { "name": "windows", "size": 4, "systems": ["lambda_0.0", "lambda_0.1"],
      "tasks": [ { "name": "mm", "ranks": [0, 3] } ] },
    { "name": "qmmm", "size": 32, "systems": ["qmmm"],
      "tasks": [ { "name": "mm", "ranks": [0, 1] },
                 { "name": "qm", "ranks": [2, 31] } ] }
  ]
}
```

Two λ windows share the topology file. Because page 0 shares one read-only
topology between systems, the engine reads it once.

```cpp
struct RunPlan {                       // what the JSON input becomes
    std::vector<SystemPlan> systems;
    std::vector<GroupPlan>  groups;
    template <class F> void visit_members(F&& f) { f(systems); f(groups); }   // page 0, section 4
};
```

**Benefits**
- One file describes the whole run, which today takes a groupfile plus one
  mdin per line.
- Nested structure (systems, groups, tasks) is natural in JSON and awkward in
  Fortran namelists.

**Limitations**
- A second format to document, next to mdin (the converter keeps the old one
  working).

**Performance**
- Read once at start-up by rank 0 and broadcast as a `RunPlan`
  (page 0, section 4). It has no effect on the speed of the run.

### Suggested choice: the structure above (systems, groups with sizes, tasks with rank ranges), names to be settled

**Why:** it expresses everything the groupfile can and the three things it
can't: several systems per rank, unequal groups, and different rank counts
for different parts of one system. The groupfile converter writes the same
structure, so the engine has one code path.

## 6. Alchemical end states: one topology, or two systems

**The decision:** how does one topology express two alchemical end states,
and how do we get the multisander style (independent copies) as well?

Our suggestion is to **design the topology for the pmemd style, and get the
multisander style from it.** The pmemd style is one topology with common
atoms, a region A that is present at λ = 0, and a region B that is present at
λ = 1, plus softcore settings. It is the hard case: every kernel must know
region membership and weights. Once the kernels do, the multisander style
needs no new kernel support. It is just two systems, each with an ordinary
topology, whose energies and forces the ensemble layer mixes. Both use the
same `Topology` and `State` types ([page 0](00-data-structures.md), section 1).

```mermaid
flowchart LR
    subgraph P["pmemd style: one system"]
        T1["Topology<br/>common + region A + region B<br/>+ softcore settings"] --> K1["kernels accumulate<br/>per region"]
    end
    subgraph S["multisander style: two systems"]
        TA["Topology A"] --> KA["kernels"]
        TB["Topology B"] --> KB["kernels"]
        KA & KB --> MIX["ensemble layer mixes<br/>E and F with λ"]
    end
```

```cpp
// In the topology: how each region depends on λ (fixed for the run).
struct Region {
    std::vector<int> atoms;
    enum class Lambda { none, one_minus, linear } dependence = Lambda::none;
    bool softcore = false;
};

// In the state: the current λ (differs per system, swapped in exchanges).
// Kernels accumulate per region; the weights come from state.lambda.
struct RegionEnergies { double common = 0, a = 0, b = 0, softcore_dlambda = 0; };

double total_energy(const RegionEnergies& e, double lambda) {
    return e.common + (1 - lambda) * e.a + lambda * e.b;
}
double dE_dlambda(const RegionEnergies& e) { return e.b - e.a + e.softcore_dlambda; }
```

**Benefits**
- One topology format and one set of kernels cover both styles. The
  multisander style also covers end states that differ in their model, for
  example QM in one end state only.
- No global state: a rank holds as many systems as the input asks for.

**Limitations**
- Every kernel, plugins included, must accumulate energies per region and
  apply the λ weights and softcore. This is the cost of the pmemd style, paid
  once.

**Performance**
- In the pmemd style the common atoms (usually over 99%) are computed once, so
  an alchemical step costs little more than plain MD.
- Per-region accumulation is cheap when region membership is a small integer
  per atom, precomputed in the topology, rather than a test inside the loop.
- In the multisander style the common atoms are computed twice. It is the
  general fallback, not the fast path.

### Suggested choice: the pmemd-style topology, with the multisander style as two systems

**Why:** regions and weights must be in the kernels from the start, because
retrofitting them later would touch every kernel. Once they are there, the
multisander style follows with no extra kernel work.

## 7. What replica exchange and free-energy methods require

This section is a checklist, not a choice. It lists what the methods need
from the data structures and from every force provider. In the input, these methods
are systems in groups (sections 2–4) plus an exchange or mixing rule.

| Method | Needs | Implication for the data structures |
|--------|-------|-------------------------------------|
| Hamiltonian replica exchange, Monte Carlo moves (barostat, others) | energies **and** forces of both candidates: the accepted one continues with its own forces | two sets of energy and force arrays per system; the algorithm selects one, with no recomputation |
| TI | dE/dλ every step | region energies plus the softcore derivative (section 6) |
| FEP, MBAR | energies at other λ values, no forces | an **energy-only** path in every force provider; region energies recombined, softcore terms re-evaluated |
| Temperature replica exchange | exchanges swap temperatures | temperature is state (page 0, section 1) |

```cpp
// Compute energies and forces for both candidates, then keep the chosen one.
struct Evaluation {
    double energy = 0.0;
    std::vector<double> force;              // 3 * natom
};

struct System {
    std::shared_ptr<const Topology> topology;
    State state;
    std::array<Evaluation, 2> eval;         // [current, trial]
    int current = 0;                        // which slot holds the live forces
};

// Hamiltonian exchange attempt for system s with a partner's parameters:
// evaluate the trial into the spare slot, then accept or keep the old one.
void attempt(System& s, const Topology& partner, double beta /* , ... */) {
    Evaluation& trial = s.eval[1 - s.current];
    evaluate(partner, s.state, trial);      // energy and forces
    if (metropolis_accept(beta, s.eval[s.current].energy, trial.energy /* , ... */))
        s.current = 1 - s.current;          // the trial's forces become live
    // rejected: the old slot is still valid; nothing is recomputed
}
```

**Performance notes**
- Two evaluation slots double the force-array memory (3n doubles per slot),
  which is small next to neighbor lists and PME grids. Swapping a slot index
  costs nothing, whichever way the exchange goes.
- The energy-only path matters for FEP and MBAR, where energies at many λ
  values are needed every few steps. Skipping force accumulation saves a large
  share of a nonbonded kernel's time.

## What else it affects

- [Page 0, data structures](00-data-structures.md): systems are objects
  sharing a read-only topology, so a rank can hold several; the `RunPlan` is
  broadcast with the member visitor.
- [Page 2, plugin interface](02-plugin-interface.md): a force provider receives
  its task's communicator, and providers in different tasks exchange
  energies and forces each step.
- [Page 5, MPI rank groups](05-mpi-rank-groups.md): groups and tasks here are
  the user-facing side of the rank groups discussed there.
- [Page 11, files, input and Python](11-files-input-python.md): the file
  formats and the Python interface; the input-format part moves here.
