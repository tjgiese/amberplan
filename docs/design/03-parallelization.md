# 3. Parallelization: groups, tasks and the division of work

> **Draft (2026-12-05), written for development step 1** (see
> [page 1, the development order](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps)).
> Written from the outline agreed with the operator
> ([drafts/03-parallelization-outline.md](drafts/03-parallelization-outline.md)).
> It gathers the MPI sections of [old page 4](earlier/old-04-input-file-format.md)
> (sections 7–8) and of [page 5](05-plugins-mpi-and-library-versions.md)
> (sections 3, 7 and 8), and adds what no page discussed yet. It ends with
> the [tentative design](#tentative-design) that the later pages adopt.
>
> **Decided:**
> - Multi-node domain decomposition (MPI across nodes) is the scale target.
>   The CPU version comes first, with GPUs and more nodes added later
>   (operator, 2026-11-30).
> - Parallelism starts with MPI: "We will use MPI to start with" (operator,
>   2026-12-01).

1. [Dividing the ranks into groups](#1-dividing-the-ranks-into-groups)
2. [Dividing a group's ranks among tasks](#2-dividing-a-groups-ranks-among-tasks)
3. [Tasks that share ranks](#3-tasks-that-share-ranks)
4. [What each rank receives](#4-what-each-rank-receives)
5. [Dividing one system's MM work among the ranks of its task](#5-dividing-one-systems-mm-work-among-the-ranks-of-its-task)
6. [Domain decomposition, in outline](#6-domain-decomposition-in-outline)
7. [Work shared by an MM → QM/MM pair](#7-work-shared-by-an-mm--qmmm-pair)
8. [Handing a task's communicator to a force provider](#8-handing-a-tasks-communicator-to-a-force-provider)
9. [Exchanges between groups](#9-exchanges-between-groups)
10. [Sums over ranks, and reproducibility](#10-sums-over-ranks-and-reproducibility)

Then the [tentative design](#tentative-design): the structures above in one
listing.

Each option has **Benefits**, **Limitations** and **Performance** lists, and
each decision ends with a **suggested choice** for discussion. Code samples
are modern C++ (C++20): data in standard [containers](CPP_WORDS.md#container),
[owning pointers](CPP_WORDS.md#owning-pointer) (smart pointers),
[raw pointers](CPP_WORDS.md#raw-pointer) and [handles](CPP_WORDS.md#handle)
only at the MPI and plugin C interfaces, and no manual allocation (`new`).
The samples in sections 1–10 are illustrations, simplified to show one idea.
The tentative design at the bottom is the exception: it is proposed code,
complete enough for the later pages to build on.

**C++ words used on this page,** each defined on the
[C++ words page](CPP_WORDS.md): [const](CPP_WORDS.md#const),
[container](CPP_WORDS.md#container), [handle](CPP_WORDS.md#handle),
[move-only type](CPP_WORDS.md#move-only-type),
[owning pointer](CPP_WORDS.md#owning-pointer), [RAII](CPP_WORDS.md#raii),
[raw pointer](CPP_WORDS.md#raw-pointer), [reference](CPP_WORDS.md#reference),
[serialization](CPP_WORDS.md#serialization), [span](CPP_WORDS.md#span),
[struct and class](CPP_WORDS.md#struct-and-class),
[template](CPP_WORDS.md#template).

## Introduction

### Adopted from earlier pages

- **[Page 1](01-scope-and-roadmap.md):** the phase order, whose first phase
  already includes the MPI broadcast and groups; the acceptance test, whose
  item 3 asks that the same run on different numbers of ranks agree within
  tolerance, so phase 1 already runs one system on several ranks; and the
  use-case table's "Parallel" column, which this page's tentative design must
  serve.
- **[Page 2's tentative design](02-data-structures.md#tentative-design):**
  - a run holds groups, and a group holds one or more systems (section 10);
  - every system points to a shared, read-only topology and Hamiltonian, and
    owns its state;
  - how an object is sent with MPI, and what is never sent but built on each
    rank (section 12);
  - global atom ids in the shared data, with local indices and local term
    lists derived on each rank, and the identity mapping first (section 13);
  - `ForceProviderUse::task`, the name of the task that runs a force
    provider. This page defines what a task is.

### What this page decides

A run in this design is one or more systems: λ windows, replicas, a QM/MM
system next to an MM reference. Each system has a Hamiltonian made of force
providers (the MM kernels, a QM plugin, an ML plugin). This page decides how
the MPI ranks of one job are divided among the systems and among the force
providers, what each rank receives at setup, and how the work of one system
is divided among several ranks.

sander and pmemd give one answer to all of this. Each line of a groupfile is
one system on its own set of ranks, the sets have equal sizes, and every rank
of a set computes every part of its system. That answer stops working when a
run mixes a cheap system with an expensive one, when an MM calculation that
scales to 32 ranks shares a system with a QM region that can use hundreds, or
when twelve λ windows should run on a node with four cores.

Two words of this design describe the answer:

**Group.** A set of ranks with its own MPI communicator that steps one or
more systems together. Every rank belongs to exactly one group. Groups run
side by side and talk to each other only for exchanges (section 9). Closest
in sander and pmemd: the ranks that run one line of a groupfile, except that
a group can hold several systems (page 2, section 10).

**Task.** A part of a group's ranks, with its own communicator, that runs some
of the group's force providers. For example, in a QM/MM group of 128 ranks,
task "mm" may be ranks 0–7 and run the MM force provider, while task "qm" is
ranks 8–127 and runs the QM plugin. Every force provider names its task. A
group with one task over all its ranks is the plain case. Closest in sander:
none. An external QM program called through sander's file interface runs as a
separate job, which is the nearest thing.

```mermaid
flowchart TB
    J["the job: all ranks"] --> G1 & G2
    G1["group 'windows': 4 ranks<br/>5 systems: λ = 0, 0.25, 0.5, 0.75, 1"]
    G2["group 'qmmm': 128 ranks<br/>1 system"]
    G1 --> T1["task 'mm': ranks 0–3<br/>the MM force provider,<br/>for each system in turn"]
    G2 --> T2["task 'mm': ranks 0–7<br/>the MM force provider"]
    G2 --> T3["task 'qm': ranks 8–127<br/>the QM plugin"]
    T2 --> W["one system's MM work divided among ranks 0–7:<br/>replicated data first (section 5),<br/>domain decomposition later (section 6)"]
    L["leaders: rank 0 of each group"] -.->|"exchanges (section 9)"| G1 & G2
```

Who talks to whom, and how often:

| Between | What | How often |
|---------|------|-----------|
| rank 0 and the other ranks | the input: topologies, Hamiltonians, states (section 4) | once, at setup |
| the ranks of one task | forces summed (replicated data, section 5) or ghost coordinates and forces (domain decomposition, section 6) | every step |
| the tasks of one group | coordinates to the QM task; its energy and forces back (what exactly: the energy and plugin page) | every step |
| the group leaders | the labels or the states of an exchange (section 9) | every few hundred steps |

Threads inside a rank are not part of the first design (MPI first, as
decided). The data structures keep room for them: there is no global mutable
state, and every evaluation accumulates into its own force array.

What the kinds of simulation need, from page 1's "Parallel" column:
- plain MM: the broadcast, and domain decomposition later;
- several systems per rank: a group holds several systems;
- alchemical changes and PITI: λ windows in groups; the PITI parameter view
  rebuilt on each rank;
- replica exchange and nonequilibrium switching: exchanges between groups;
- QM/MM, ML/MM and several QM regions: a QM or ML task with its own ranks,
  one per region;
- MM → QM/MM: the same ranks for U₀ and U₁, or two groups building the lists
  in tandem (section 7).

## 1. Dividing the ranks into groups

**The decision:** how are the job's ranks divided among the groups?

All three options use an MPI communicator per group, made by splitting the
job's communicator. The design wraps each communicator in a small class that
frees it when it goes away ([RAII](CPP_WORDS.md#raii)) and that can be handed
on but not copied (a [move-only type](CPP_WORDS.md#move-only-type)):

```cpp
class Communicator {                                    // owns one MPI communicator
public:
    Communicator split(int color, int key) const {      // collective on this communicator
        MPI_Comm out = MPI_COMM_NULL;
        MPI_Comm_split(comm_, color, key, &out);        // C interface
        return Communicator(out);                       // MPI_COMM_NULL if color was MPI_UNDEFINED
    }
    int      rank() const { int r = 0; MPI_Comm_rank(comm_, &r); return r; }
    int      size() const { int n = 0; MPI_Comm_size(comm_, &n); return n; }
    bool     is_null() const { return comm_ == MPI_COMM_NULL; }
    MPI_Comm handle() const { return comm_; }           // for MPI calls only
    ~Communicator() { if (owned_ && comm_ != MPI_COMM_NULL) MPI_Comm_free(&comm_); }
    Communicator(Communicator&& o) noexcept
        : comm_(std::exchange(o.comm_, MPI_COMM_NULL)), owned_(o.owned_) {}
    Communicator(const Communicator&) = delete;         // freeing twice would be a bug
private:
    explicit Communicator(MPI_Comm c, bool owned = true) : comm_(c), owned_(owned) {}
    MPI_Comm comm_ = MPI_COMM_NULL;
    bool     owned_ = true;
};
```

A group's systems are stepped one after another on all the group's ranks
(page 2, section 10). Systems that should run side by side, each on its own
ranks, go in separate groups.

### Option A: equal groups (pmemd's rule)

The job's ranks are divided evenly among the groups.

**Benefits**
- Nothing to specify.

**Limitations**
- Wrong whenever the groups differ in cost: an MM system next to a QM/MM one.

**Performance**
- Cheap groups finish each step and wait for the expensive one at every
  exchange.

### Option B: a size per group, given in the input

```cpp
Communicator split_into_groups(const RunPlan& plan, const Communicator& world) {
    int color = 0, first = 0;
    for (int g = 0; g < static_cast<int>(plan.groups.size()); ++g) {
        if (world.rank() < first + plan.groups[g].size) { color = g; break; }
        first += plan.groups[g].size;
    }
    return world.split(color, world.rank());           // groups are contiguous rank ranges
}
```

At start-up the group sizes must add up to the job's rank count, or the run
stops with a message naming both numbers.

**Benefits**
- Ranks match cost: 128 for the QM/MM system, 4 for five MM λ windows.

**Limitations**
- The user must know roughly what each group costs.

**Performance**
- Ranks go where the work is. Idle time depends on how well the groups are
  balanced.

### Option C: sizes chosen automatically from estimated costs

**Benefits**
- No tuning by the user.

**Limitations**
- Cost models for QM, ML and MM methods on different hardware are hard to get
  right, and a wrong hidden estimate is worse than a visible choice.

**Performance**
- Only as good as the cost model.

### Suggested choice: option B; option C perhaps later as a helper that suggests sizes

**Why:** the user knows the cost of an ab initio QM region far better than any
model we could ship. Explicit sizes are predictable and easy to check, and
equal sizes (option A) are one way of filling them in.

## 2. Dividing a group's ranks among tasks

**The decision:** inside one group, can different ranks run different force
providers of the Hamiltonian?

This matters most in QM/MM. MM for a solvated protein may scale to about 32
ranks, while an ab initio QM region in the same system can use hundreds. If
every rank of the group runs every force provider, one of them runs at the
wrong scale.

### Option A: every rank of the group runs every force provider

**Benefits**
- One communicator per group.

**Limitations**
- The group size must suit every force provider at once.

**Performance**
- With 200 ranks the MM part spends most of its time communicating. With 32,
  the QM part runs several times slower than it could.

### Option B: tasks with virtual rank ranges inside the group

The input names the tasks of a group and gives each a range of the group's
**virtual** ranks ("ranks 0–7 of this group"). They are virtual because they
count from the group's first rank, so the same input works however the job's
ranks are numbered. Each `ForceProviderUse` names its task. The engine splits
the group's communicator once per task and gives each force provider its
task's communicator.

```cpp
struct TaskPlan {
    std::string name;      // matches ForceProviderUse::task: "mm", "qm", ...
    int first = 0;         // first virtual rank within the group
    int count = 1;
    bool contains(int group_rank) const {
        return group_rank >= first && group_rank < first + count;
    }
};

Communicator split_into_tasks(const GroupPlan& g, const Communicator& group) {
    int color = MPI_UNDEFINED;                          // ranks in no task get a null communicator
    for (int t = 0; t < static_cast<int>(g.tasks.size()); ++t)
        if (g.tasks[t].contains(group.rank())) { color = t; break; }
    return group.split(color, group.rank());
}
```

Each step the tasks' results meet on the group's communicator. The QM task
sends its energy and the forces on the QM and link atoms to the MM task, which
adds everything up and integrates. What exactly crosses, and in which form, is
the energy and plugin page's question.

**Benefits**
- Each force provider runs at the rank count it scales to.
- The layout is written once, in virtual ranks, for any machine.

**Limitations**
- Force providers in different tasks exchange data every step, through a
  defined interface (the plugin interface must allow it).

**Performance**
- The QM task gets the ranks it can use, and the MM task doesn't waste ranks
  on communication.
- MM and QM forces come from the same coordinates, so the two tasks run at the
  same time. A step then takes as long as the slower task, not the sum.

### Suggested choice: option B, tasks with virtual rank ranges

**Why:** it is the only option that lets a cheap method and an expensive one
share a system without one of them running at the wrong scale. A group with
one task over all its ranks is exactly option A, so the plain case costs
nothing.

## 3. Tasks that share ranks

**The decision:** may a rank belong to more than one task, and if so, how do
the tasks share it?

In the layout originally asked for, the MM task and a QM task overlap, and
every rank that belongs to both must run them in the same order:

```mermaid
flowchart TB
    subgraph G["group 'qmmm' (128 ranks)"]
        direction LR
        R07["ranks 0–7"]
        R8["ranks 8–127"]
    end
    MMT["task 'mm': ranks 0–7"] --- R07
    QMT["task 'qm': ranks 0–127"] --- R07 & R8
    R07 -->|"each step, fixed order:<br/>1. mm  2. qm"| ORD["the same order on every rank:<br/>the order of the tasks in the input"]
```

### Option A: tasks are disjoint

Each rank belongs to exactly one task: one split of the group with one color
per rank (section 2's code).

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
// One communicator per task; a rank outside the task gets a null communicator.
std::vector<Communicator> task_comms;
for (const TaskPlan& t : group_plan.tasks)                     // input order
    task_comms.push_back(group.split(t.contains(group.rank()) ? 0 : MPI_UNDEFINED,
                                     group.rank()));

// Each step: run my tasks in input order, the same order on every rank.
for (std::size_t t = 0; t < group_plan.tasks.size(); ++t)
    if (!task_comms[t].is_null())
        run_task(group_plan.tasks[t], task_comms[t], system);
```

**Benefits**
- The original layout works: MM on ranks 0–7, QM on ranks 0–127, a second QM
  plugin on ranks 0–63 running after the first on the shared ranks.
- Disjoint tasks (option A) are a special case of the same code.

**Limitations**
- The order rule must hold everywhere: every rank runs its tasks in the order
  they appear in the input. That is what keeps the collective MPI calls
  matched.
- A user can build a layout that is slow without being wrong (below).

**Performance**
- On shared ranks, tasks run one after the other. In the example, ranks 0–7
  compute MM and then join QM, and the QM collectives wait for them. A step
  costs about MM + QM.
- It uses fewer ranks (128 instead of 136). When MM is small next to QM, the
  extra MM time is a small price for not reserving idle ranks. When they are
  similar, disjoint tasks are faster.

### Suggested choice: option B, with disjoint tasks as the default the converter writes

**Why:** it is the layout originally asked for, and it costs only an ordering
rule that the engine enforces itself. Users choose overlap when ranks are
scarce and disjoint tasks when time matters, with the same input format. The
split becomes one call per task instead of one per group. The fixed task
order also keeps the sums in a fixed order, which section 10 needs.

## 4. What each rank receives

**The decision:** who reads the input files, and which ranks receive which
objects?

[Page 2, section 12](02-data-structures.md#12-broadcasting-with-mpi) decided
*how* an object is sent: each struct lists its members once, and two MPI calls
send any object ([serialization](CPP_WORDS.md#serialization)). It also decided
what is never sent: the MM Hamiltonian parameters are compiled on every rank,
and views, neighbor lists and plugin instances are built on every rank. What
is left open is *who* receives the rest. The run plan, which says which
groups exist, how large they are and which systems each holds, is small and
goes to every rank first. The question is the large objects: topologies,
Hamiltonians and states.

### Option A: rank 0 reads, and every rank receives everything

```cpp
if (world.rank() == 0) run = read_inputs(input_file);   // the inputs page
broadcast(run, world.handle(), 0);                      // page 2's two calls, on the whole job
```

**Benefits**
- The simplest. Any rank can take any role, and any Hamiltonian is available
  everywhere.

**Limitations**
- Every rank holds every topology and every Hamiltonian, including those of
  other groups' systems. A run with a million-atom complex in one group and a
  ligand in water in another gives the ligand's ranks about 150 MB each of a
  topology they never use (the size estimate of page 2, section 13); with 64
  ranks per node, about 10 GB per node.

**Performance**
- One broadcast at setup; its time hardly matters. The memory is the cost.

### Option B: rank 0 reads; each group receives what its systems use

Rank 0 packs, for each group, the topologies, Hamiltonians and states its
systems use, each shared object once, plus the Hamiltonians its exchanges may
bring (section 9). It sends each group's bytes to the group's leader, which
broadcasts them inside its group.

```cpp
std::vector<std::byte> bytes;
if (world.rank() == 0) {                                 // rank 0 is the leader of group 0
    for (int g = 1; g < n_groups; ++g)
        send_bytes(pack_group(run, plan.groups[g]), leaders, /*to=*/g);
    bytes = pack_group(run, plan.groups[0]);
} else if (group.rank() == 0) {
    bytes = receive_bytes(leaders, /*from=*/0);          // the leaders' communicator (section 9)
}
broadcast_bytes(bytes, group);                           // the size, then the bytes
unpack_group(bytes, run);                                // one shared_ptr per shared object
```

**Benefits**
- Each rank holds only what its group uses; objects shared by the group's
  systems are still held once per rank (page 2's `shared_ptr<const ...>`).
- With one group, it is option A.

**Limitations**
- The plan must list what each group may need. The systems name their
  topology and Hamiltonian already; exchanges of Hamiltonians between groups
  add to the list (section 9).
- Two stages (rank 0 to the leaders, then inside each group) instead of one
  broadcast.

**Performance**
- Setup only. Memory per rank is that of its own group's systems.

### Option C: every rank reads the files itself

**Benefits**
- No broadcast of the input objects.

**Limitations**
- Thousands of ranks opening the same files at once strain a parallel file
  system.
- Every rank must parse identically. A rank that reads a file differently
  (another library version on one node, a file changed during the start) gives
  a silent difference, and a read error on one rank must still stop all ranks.
- Errors must still be reported once, by one rank.
- Page 2's mechanism is needed anyway: states travel for exchanges and
  restarts.

**Performance**
- No setup broadcast, but the file-system load grows with the rank count.

### Plugins: what is sent, what is created

Page 2's rule for resources applies to plugins without change. The plugin's
specification (library name, options, task name) and its fragments (which
system, which particles, charge, multiplicity) are plain data and travel with
the Hamiltonian. The plugin instance (the loaded library and its own
[handle](CPP_WORDS.md#handle)) is never sent: every rank of the plugin's task
creates its own from the specification, and ranks outside the task never load
the plugin. Creation is collective on the task's communicator, so if one rank
fails to load the library, all of them must find out:

```cpp
int ok = try_create(spec, task) ? 1 : 0;                 // every rank of the task
int all_ok = 0;
MPI_Allreduce(&ok, &all_ok, 1, MPI_INT, MPI_MIN, task.handle());
if (all_ok == 0)
    throw SetupError("plugin '" + spec.library + "' failed to start on a rank of task '"
                     + spec.task + "'");
```

The plugin interface itself (what `try_create` calls) is on the energy and
plugin page.

### Suggested choice: option B

**Why:** memory per rank follows what the rank uses, with the same packing
code as page 2. The cost is a list of what each group needs, which the plan
mostly has already, because every system names its topology and Hamiltonian.
Page 2's tentative design changes accordingly: a rank's `Run` holds only the
objects its group uses (see the tentative design below).

## 5. Dividing one system's MM work among the ranks of its task

**The decision:** when the MM task of a group has several ranks, how do they
divide one system's MM work in phase 1?

Page 2, section 13 decided the indices: the shared data uses global atom ids,
and each rank derives local arrays and **local term lists**, the terms this
rank computes, with their atoms as local slots. It also decided that the first
implementation uses the **identity mapping**: every atom is local and owned,
and its local slot equals its global id. What it left open is how several
ranks share the work while the identity mapping holds.

### Option A: one rank per system in phase 1

The MM task of every group has one rank. Parallelism comes only from groups,
from several systems per group, and from tasks.

**Benefits**
- The simplest; no sums over ranks inside a task.

**Limitations**
- Fails the acceptance test's item 3, which compares runs on different rank
  counts.
- One large system cannot use more than one core for its MM part.

**Performance**
- No communication inside the MM task, but a 100,000-atom PME system on one
  core is slow.

### Option B: replicated data: every rank holds every atom and computes a share of the terms

Every rank of the task holds all coordinates (the identity mapping), and
computes its share: a slice of each local term list, and the pairs of its
share of the atoms. The forces are then summed over the task, so every rank
has the total force on every atom, and every rank integrates every atom in
the same way, which keeps the copies identical. sander's parallel MM works
this way.

The share is chosen where page 2 already selects "the terms this rank
computes": in `rebuild_local_terms`. Under the identity mapping it keeps a
slice of each term block; under domain decomposition (section 6) it will keep
the terms the rank owns. The kernels loop over whatever they are given.

```cpp
struct Slice { std::size_t first = 0, count = 0; };

Slice my_slice(std::size_t n, int rank, int size) {     // an even split, fixed at setup
    const std::size_t r = rank, base = n / size, extra = n % size;
    return { r * base + std::min(r, extra), base + (r < extra ? 1 : 0) };
}

// Phase 1: this rank's slice of each term block, atoms as local slots (= global ids).
void rebuild_local_terms(const MmParameters& mm, const Communicator& task, LocalTerms& out) {
    for (std::size_t b = 0; b < mm.blocks.size(); ++b) {
        const std::vector<Bond>& all = mm.blocks[b].terms.bonds;
        const Slice s = my_slice(all.size(), task.rank(), task.size());
        out.blocks[b].bonds.assign(all.begin() + s.first, all.begin() + s.first + s.count);
        // angles, dihedrals, 1-4 pairs: the same
    }
}

// Each step, after the kernels:
sum_over_ranks(std::span(eval.force), task);            // section 10: the same bits on every rank
```

**Benefits**
- No ghosts, no migration, no rule for terms that span ranks.
- Every rank has every coordinate, so SHAKE, the integrator, the output and
  the coordinates for a QM task need no further communication.
- The kernels already take local term lists and local arrays, as page 2
  decided, so domain decomposition later replaces the selection and the
  communication, not the kernels.
- It stays useful afterwards: as the reference that domain decomposition is
  tested against, and for small systems, where domain decomposition does not
  pay.

**Limitations**
- Every rank holds all coordinates and forces: 48 bytes per atom, 48 MB for a
  million atoms. That is small.
- The forces are summed over the task every step: 3n doubles per rank. That
  stops scaling beyond a node or two, which is the limit domain decomposition
  exists to remove.
- The pairs must be divided by their count, not by atoms, or ranks with dense
  regions get more work. How the pair list is built and divided is on the
  neighbor-list page; the reciprocal part of PME is on the PME page.

**Performance**
- On one node the sum goes through shared memory and is fast compared with
  the force calculation; across nodes it is bound by network bandwidth.

### Option C: domain decomposition from phase 1

**Benefits**
- The scale target from the start; no second scheme to write.

**Limitations**
- The hardest part (ghosts, migration, terms spanning ranks, constraints across
  ranks, a distributed FFT) comes before the first working MD.
- Energies are compared with sander's while the communication is also being
  debugged, so an error can come from either.

**Performance**
- The best scaling, but not needed for the phase 1 test systems.

### Suggested choice: option B

**Why:** it meets the acceptance test with the least new code, and it keeps
page 2's interface: the kernels see local term lists from the first day.
Domain decomposition later changes what `rebuild_local_terms` selects, what
what the atom arrays hold (owned atoms plus ghosts), and the communication (ghost
coordinates and forces instead of a sum), not the kernels. Section 6 lists
what that later step must decide.
[Page 2, section 13](02-data-structures.md#13-atom-indices-when-the-atoms-are-divided-among-ranks)
explains why the CPU path, whose QM/MM and ML runs are dominated by the QM or
ML step, keeps every atom on every rank by default, and its option D lets the
MM kernels work on a sorted copy of a region of space without dividing the
atoms.

## 6. Domain decomposition, in outline

**The decision:** none yet. Domain decomposition is built after phase 1. This
section lists the decisions it will need, with a leaning for each, so that
phase 1 does nothing that blocks them.

Under domain decomposition each rank of the MM task owns the atoms in its
region of the box. It also holds **ghost** copies of the atoms near its
boundary, which its neighbors own, and computes the terms assigned to it.
Ghost forces go back to the owners. Atoms move between ranks as they diffuse.

```mermaid
flowchart LR
    A["owned atoms:<br/>coordinates"] --> B["send ghost coordinates<br/>to the neighbors"]
    B --> C["kernels on the<br/>local term lists"]
    C --> D["send ghost forces<br/>back to their owners"]
    D --> E["integrate the<br/>owned atoms"]
    E -->|"most steps"| A
    E -->|"every 10–20 steps"| F["migrate atoms, re-sort,<br/>rebuild the local term lists<br/>and the send lists: one step"]
    F --> A
```

The [example code](../examples/GoogleAI_QMMMexample/README.md) supplied by the
operator does domain decomposition, and both its ideas and its bugs show what
the decisions are:

| Decision | Candidate answers | Leaning | Why |
|----------|-------------------|---------|-----|
| How space is divided | bricks in Cartesian coordinates; bricks in fractional coordinates | fractional | Any triclinic box is handled the same way: a brick is a range of each fractional coordinate, and an atom's brick follows from s = H⁻¹r. The halo width along each cell vector follows exactly from the cutoff and the cell (code below). |
| How ghosts are exchanged | one message to each of 26 neighbors; the [staged halo exchange](METHODS.md#staged-halo-exchange) (6 messages), repeated when the halo is wider than a brick | staged | Fewer, larger messages, and the edges and corners come for free. Repeating a stage handles thin bricks (many ranks, small box). |
| When send lists are rebuilt | every step; cached, and rebuilt together with every re-sort of the local atoms | cached, rebuilt with the re-sort | The example caches its send lists and then re-sorts the atoms, so it sends the wrong atoms. Page 2, section 13: anything indexed by local position is rebuilt with the local order. |
| Which rank computes a term or a pair that spans ranks | the owner of a chosen atom (the first); the [midpoint method](METHODS.md#midpoint-method); a half-shell of neighbor bricks | the owner of the first atom for bonded terms; the midpoint method or the owner rule for pairs, decided with the neighbor-list page | Whatever the rule, each term is computed exactly once, and every rank reaches the same answer from the same data. The example combines a half-shell with a coordinate tie-breaker applied in each rank's own frame, so the two can disagree and some pairs are probably computed on neither rank. |
| Load balance | equal bricks; boundaries that move with the load | equal bricks first | Solvated systems are nearly uniform. Moving boundaries come when a measurement shows the need. |
| PME across ranks | (the PME page) | — | The example sums the whole grid on every rank, which does not scale; the PME page decides the distributed grid and FFT. |
| Constraints across ranks | (the integrators page) | — | A SHAKE group whose atoms sit on two ranks needs a rule, like the bonded terms. |

The halo width in fractional units, for any cell:

```cpp
// Along a: the cutoff (plus the neighbor-list skin) divided by the distance
// between the cell's b–c faces, d_a = V / |b × c|. Likewise along b and c.
double halo_fraction_a(const Box& box, double cutoff_plus_skin) {
    const Vec3 a = column(box, 0), b = column(box, 1), c = column(box, 2);
    const Vec3 bc = cross(b, c);
    return cutoff_plus_skin * norm(bc) / dot(a, bc);   // dot(a, b × c) = V
}
```

**What phase 1 already does so that none of this changes a kernel:**
- the shared data uses global atom ids (page 2, section 13);
- the kernels take local term lists and local arrays (section 5);
- the atom arrays store the owned atoms first, then ghosts, with a count of the
  owned ones; in phase 1 the ghost part is empty;
- the force array covers every held atom, ghosts included;
- `rebuild_local_terms` is the one place that selects the terms a rank
  computes.

## 7. Work shared by an MM → QM/MM pair

**The decision:** when two energies of the same coordinates share most of
their work, as U₀ and U₁ of an MM → QM/MM change do, which ranks compute them,
and how is the shared work divided?

In an MM → QM/MM change the energy is U(λ) = (1 − λ) U₀ + λ U₁, where U₀ is
the MM energy and U₁ the QM/MM energy. With a linear schedule, U₀ and U₁ from
one evaluation give U at every λ, and dU/dλ = U₁ − U₀, at no extra cost. Most
of the work is the same in both: the solvent, the Lennard-Jones pairs, the MM
terms outside the region. [Page 2, section 5](02-data-structures.md#5-where-the-parameters-actually-used-live)
decided where the data lives (one topology, the terms the QM region replaces
in their own block, two charge sets) and showed that the shared block and the
Lennard-Jones pairs are computed once and count for both.

The operator pointed out (2026-12-04) that two systems could also compute the
shared terms once: they only have to agree on how to divide them between
themselves, and a neighbor list built by spatial decomposition could serve
both systems at once ("in tandem"). That gives two options.

### Option A: one system on one group; U₀ and U₁ from one pass

The group has an MM task and a QM task. The MM task computes the shared block
once, plus the terms that differ between U₀ and U₁; the QM task computes the
QM part of U₁. U₀ and U₁ come out as force provider energies of one
evaluation (page 2, section 11).

```cpp
GroupPlan g{ .name = "mm-to-qmmm", .size = 72,
             .tasks = { {"mm", 0, 8},                   // the MM force provider: the shared
                        {"qm", 8, 64} },                // block once, then the differing terms
             .systems = {0} };                          // one system; the QM plugin is on "qm"
// U(λ) = (1 − λ) U₀ + λ U₁ and dU/dλ = U₁ − U₀ for every λ, from one evaluation.
```

**Benefits**
- The shared work is done once because the data says what is shared; there is
  nothing to agree on at run time.
- One neighbor list, built once, serves both energies: this is the operator's
  list "in tandem", with no messages between groups.
- The dynamics of a λ window runs on U(λ), so both energies' forces are needed
  on the same coordinates every step anyway.

**Limitations**
- One group's layout must suit both energies; tasks (section 2) size the MM
  and QM parts separately, so in practice this is rarely a limit.

**Performance**
- With disjoint tasks, a step takes max(MM, QM); the shared terms are computed
  once.

### Option B: two systems in two groups that divide the shared work

Each group holds one system: one for U₀, one for U₁. They divide the shared
terms (for example, each builds half of the neighbor list, by space) and
exchange their partial results every step. Each group adds its own terms.

**Benefits**
- Each group is sized for its own Hamiltonian.
- It matches the groupfile picture users know: one line per end state.

**Limitations**
- In a λ window there is one trajectory, moving on U(λ). Both groups need the
  forces of both energies on the same coordinates every step, so the two
  "systems" must exchange forces on all atoms and keep identical coordinates:
  they are really one system split over two groups.
- Groups otherwise talk only for exchanges (section 9); this adds messages
  between groups every step.

**Performance**
- The shared work is divided, but every step adds a message of about 3n
  doubles between the groups, and a step costs the slower group plus that
  exchange.

### Suggested choice: option A

**Why:** U₀ and U₁ are two energies of one system, not two systems, because
one set of coordinates moves on U(λ). Page 2's data already computes the
shared part once, and the neighbor list built in tandem is exactly what option
A gives: one list, built once (by spatial decomposition, once section 6 is
built), serving both energies. Tasks give each part of the calculation its
own rank count, which is what option B's separate groups were for.

## 8. Handing a task's communicator to a force provider

**The decision:** how does an MPI-parallel plugin get its task's
communicator, given that MPI handles are not portable between MPI libraries?

The MM force provider is part of the engine and uses the task's
`Communicator` directly. A plugin is a separately built library with a plain C
interface (the energy and plugin page), and it may have been built against a
different MPI library than the engine.

### Option A: the same MPI library; the communicator passed as its Fortran handle

```c
/* amber_plugin.h needs no <mpi.h>: MPI_Fint is a plain integer. */
int amb_create(void** handle, int32_t task_comm_f, const char* options);   /* collective */
```

```cpp
// Engine side: the Communicator owns the MPI_Comm; the plugin borrows it.
if (task.size() > 1 && !caps.mpi_parallel)
    throw SetupError("plugin 'qm' is serial but its task has 64 ranks");
plugin.create(MPI_Comm_c2f(task.handle()), options);   // the plugin calls MPI_Comm_f2c
```

**Benefits**
- The plugin uses its communicator directly, with no copies.
- The C header stays free of MPI.

**Limitations**
- Valid only if both sides use the same MPI library. A plugin built against
  another MPI fails, possibly in confusing ways. The MPI Forum's work on a
  standard ABI may remove this limit once implementations ship it.

**Performance**
- None: native MPI inside the plugin.

### Option B: a plugin with its own MPI runs as a separate worker job

```cpp
WorkerPlugin w = WorkerPlugin::launch(worker_command, shm_name);   // its own mpirun
for (int step = 0; step < nsteps; ++step) {
    w.shared().write(request);          // the evaluation request, in shared memory
    w.signal_and_wait();
    w.shared().read(result);
}
```

**Benefits**
- Any MPI library on either side.
- The same mechanism serves ML codes whose libraries conflict with the
  engine's (the energy and plugin page).

**Limitations**
- Launching a second MPI job next to the first depends on the cluster's
  scheduler.
- Errors and shutdown span two processes.

**Performance**
- One copy of the request and the result per step through shared memory. For
  QM the copy is negligible. For a fast ML potential on a GPU it can be a real
  cost, unless device memory is shared between the processes.

### Option C: the engine does all the MPI; plugins compute a slice

**Benefits**
- Plugins need no MPI at all.

**Limitations**
- Only for work that splits by atoms with no communication inside a step. A
  QM SCF or a message-passing ML model communicates internally, so this does
  not cover the plugins that need many ranks.

**Performance**
- Good for embarrassingly parallel per-atom work only.

### Option D: A or B, declared by the plugin

The plugin's capability report (the energy and plugin page) says whether it
takes the engine's communicator (A), must run as a worker (B), or is serial.

**Benefits**
- Plugins built with the engine's MPI run at full speed, and the others still
  run.

**Limitations**
- Two paths to maintain, and users should know which mode a plugin uses (the
  engine prints it at setup).

**Performance**
- Each plugin runs at the speed of its own mode.

### Suggested choice: option D, with option A as the normal case

**Why:** plugins built together with the engine, the normal case on a
cluster, get native MPI with no copies. A plugin that cannot share the
engine's MPI still runs, through the worker path the ML libraries need
anyway. The plugin header itself is on the energy and plugin page.

## 9. Exchanges between groups

**The decision:** when replicas in different groups exchange, what travels,
and on which communicator?

Replica exchange and λ exchange swap replicas from time to time. When the two
replicas are systems of the same group, the swap happens in memory (page 2,
section 10). When they are in different groups, it takes messages. When to
exchange, and how a swap is accepted, is the ensembles page's question. This
section decides what the messages carry, because that decides what each group
must hold (section 4) and which communicators exist.

In both options the group leaders (rank 0 of each group) talk on their own
communicator, and each leader broadcasts the result inside its group:

```cpp
Communicator leaders = world.split(group.rank() == 0 ? 0 : MPI_UNDEFINED, world.rank());
```

The acceptance test needs energies: for temperature exchange, each replica's
energy; for λ exchange, each replica's energy at the partner's λ, which a
linear schedule gives from the force provider energies at no cost, and other
cases from a trial evaluation (page 2, section 11).

### Option A: the states travel

The two groups swap coordinates, velocities and box: 6n + 9 numbers each way.
Each group keeps its Hamiltonian and control values.

**Benefits**
- Each group keeps the Hamiltonian it was given, so section 4's lists stay
  minimal.
- Each group's output follows one λ or one temperature, without sorting
  afterwards.

**Limitations**
- Everything derived from the coordinates is rebuilt after a swap: the
  neighbor list, and under domain decomposition the whole division of atoms
  among the group's ranks.

**Performance**
- About 48 MB each way per swap for a million atoms, every few hundred steps,
  plus the rebuild. Acceptable for small systems; costly for large ones.

### Option B: the labels travel

The states stay where they are. What travels is the label that says which
replica a group now runs: its control values, its target temperature, or which
Hamiltonian it uses.

```cpp
struct ExchangeLabel {                          // a few numbers
    std::vector<double> control;                // λ values (page 2, section 4)
    double        temperature = 300.0;          // K; velocities are rescaled by √(T_new / T_old)
    std::uint32_t hamiltonian = 0;              // index into Run::hamiltonians
    std::uint32_t replica = 0;                  // which replica this label belongs to, for the output
    template <class F> void visit_members(F&& f) { f(control); f(temperature); f(hamiltonian); f(replica); }
};

if (!leaders.is_null()) swap_with(partner, label, leaders);   // packed as in page 2
broadcast(label, group.handle(), 0);                           // page 2's two calls
apply(label, system);                                          // set λ, T, or switch the Hamiltonian
```

**Benefits**
- A few numbers per swap instead of 6n; nothing derived from the coordinates
  is rebuilt (a λ or temperature change leaves the neighbor list and the
  decomposition valid).

**Limitations**
- A group that may switch Hamiltonians must hold every Hamiltonian it may
  receive (section 4's list), or compile it from its recipe when the label
  arrives (one pass over the term lists).
- Each group's output follows a replica through changing λ or temperature;
  output per λ is sorted out afterwards (the ensembles page decides how).

**Performance**
- Tens of bytes per swap, and a velocity rescale for a temperature swap.

### Suggested choice: option B, and option A only where B is impossible

**Why:** the labels are what differ between replicas, so they are what should
move. The states are large, and moving them invalidates everything built from
them. Option A remains for groups whose layouts suit only their own
Hamiltonian, for example a QM/MM Hamiltonian that needs a QM task, which a
group without one cannot take over.

## 10. Sums over ranks, and reproducibility

**The decision:** when ranks add up partial results (forces, energies, the
virial), in what order, and with what number type?

Floating-point addition is not associative: (a + b) + c and a + (b + c) can
differ in the last bits. In MD such differences grow until two trajectories
part ways after some thousands of steps. Page 1's acceptance test, item 3,
asks for two runs of the reference build to give bit-identical trajectories,
and for runs on different numbers of ranks to agree within tolerance. Under
replicated data (section 5) there is a second reason: every rank integrates
every atom, so the summed forces must be bit-identical on every rank, or the
ranks' copies of the coordinates drift apart.

### Option A: `MPI_Allreduce` as it comes

```cpp
MPI_Allreduce(MPI_IN_PLACE, force.data(), static_cast<int>(force.size()),
              MPI_DOUBLE, MPI_SUM, task.handle());
```

**Benefits**
- One call, tuned by the MPI library.

**Limitations**
- The MPI standard recommends, but does not require, that a reduction give
  the same result whenever it is applied to the same arguments in the same
  order. The library may choose its algorithm, and so the order of the
  additions, by message size, rank count and placement; whether every rank
  gets the same bits depends on the library (unverified for the common
  libraries).

**Performance**
- The fastest available.

### Option B: sums in a fixed order, written by us

Each element is summed by exactly one rank, over the partial arrays in rank
order, and then copied to every rank:

```cpp
void sum_over_ranks(std::span<double> v, const Communicator& c) {
    const int p = c.size(), me = c.rank();
    const auto [counts, offsets] = even_segments(v.size(), p);   // segment r is summed by rank r
    std::vector<double> parts(static_cast<std::size_t>(counts[me]) * p);
    std::vector<int> recv_counts(p, counts[me]), recv_offsets(p);
    for (int q = 0; q < p; ++q) recv_offsets[q] = q * counts[me];
    MPI_Alltoallv(v.data(), counts.data(), offsets.data(), MPI_DOUBLE,        // C interface
                  parts.data(), recv_counts.data(), recv_offsets.data(), MPI_DOUBLE, c.handle());
    std::vector<double> seg(counts[me], 0.0);
    for (int q = 0; q < p; ++q)                                  // the fixed order: rank 0, 1, ...
        for (int k = 0; k < counts[me]; ++k) seg[k] += parts[q * counts[me] + k];
    MPI_Allgatherv(seg.data(), counts[me], MPI_DOUBLE,
                   v.data(), counts.data(), offsets.data(), MPI_DOUBLE, c.handle());
}
```

Energies are summed the same way: every rank gathers the p partial energies
and adds them in rank order.

**Benefits**
- Bit-identical from run to run, and identical on every rank of the task.
- Different rank counts add in a different order and agree within tolerance,
  which is what the acceptance test asks.
- The kernels and the number types are unchanged.

**Limitations**
- Our own code in place of a tuned library call.
- The result still depends on the rank count.

**Performance**
- The same data volume as a large `MPI_Allreduce` built from a reduce-scatter
  and an all-gather: about twice the array per rank. A tuned library call may
  still be somewhat faster.

### Option C: fixed-point accumulation

Each contribution is converted to a 64-bit integer (scaled by a fixed power
of 2) and the integers are summed. Integer addition is exact, so the order
does not matter. pmemd's GPU code accumulates forces this way (Le Grand, Götz
and Walker, 2013).

**Benefits**
- The same bits for any order and any rank count, and later for any number of
  GPU threads.
- `MPI_SUM` on integers is exact, so the library's own reduction can be used.

**Limitations**
- The scale fixes both the range and the resolution: a very large force
  overflows, and a very small one is rounded.
- Every contribution in a CPU inner loop pays a multiply and a conversion,
  unless each rank first sums in double, in which case the result again
  depends on the rank count.

**Performance**
- Integer additions are cheap; the conversions cost on CPUs, little on GPUs.

### Suggested choice: option B for phase 1; option C in view for the GPU backends

**Why:** option B gives exactly what the acceptance test asks with doubles
everywhere and no change to the kernels. Option C changes the kernels' number
type, which page 1 asks to keep possible ("fixed-point-ready accumulation")
rather than to adopt now. All sums over ranks go through `sum_over_ranks`, so
option C can replace option B in one place.

## Tentative design

The suggested choices of sections 1–10, added up. This is the design the later
pages adopt; when one of them needs a change here, it changes this section
too. It is proposed code: members, types and ownership are meant; function
bodies are left out except where they state a rule. It completes page 2's
`Group` and `Run`, and uses page 2's types (`System`, `State`, `LocalTerms`,
`MmParameters`, `ForceProviderUse`, `Packer`, `broadcast`) as defined there.

```mermaid
flowchart TB
    W["the job (MPI_COMM_WORLD)"] -->|"split by group (section 1)"| G["this rank's group:<br/>Communicator, systems"]
    W -->|"rank 0 of each group (section 9)"| L["leaders: Communicator"]
    G -->|"one split per task (sections 2, 3)"| T["tasks: one Communicator each,<br/>null where this rank is not a member"]
    T --> MM["task 'mm': replicated data (section 5),<br/>sum_over_ranks (section 10)"]
    T --> QM["task 'qm': the plugin gets the communicator<br/>as a Fortran handle, or runs as a worker (section 8)"]
    R0["rank 0 reads the inputs"] -->|"plan: everyone;<br/>objects: per group (section 4)"| G
```

### The plan: plain data, read by rank 0 and sent to every rank first (sections 1–4, 9)

```cpp
struct TaskPlan {
    std::string name;                     // matches ForceProviderUse::task: "mm", "qm", ...
    int first = 0, count = 1;             // virtual ranks of the group (section 2); tasks may overlap (section 3)
    bool contains(int group_rank) const { return group_rank >= first && group_rank < first + count; }
    template <class F> void visit_members(F&& f) { f(name); f(first); f(count); }
};

struct GroupPlan {
    std::string name;
    int size = 1;                                   // ranks (section 1); the sizes add up to the job's rank count
    std::vector<TaskPlan> tasks;                    // input order = the order shared ranks run them (section 3);
                                                    // one task "mm" over all ranks when the input names none
    std::vector<std::uint32_t> systems;             // indices into RunPlan::systems
    std::vector<std::uint32_t> extra_hamiltonians;  // what its exchanges may bring (sections 4, 9)
    template <class F> void visit_members(F&& f) { f(name); f(size); f(tasks); f(systems); f(extra_hamiltonians); }
};

struct SystemPlan {
    std::uint32_t topology = 0, hamiltonian = 0;    // indices into Run::topologies, Run::hamiltonians
    template <class F> void visit_members(F&& f) { f(topology); f(hamiltonian); }
};   // where the starting state comes from: the inputs page

struct RunPlan {
    std::vector<GroupPlan>  groups;
    std::vector<SystemPlan> systems;
    ExchangePlan            exchanges;              // which groups exchange, and how often: the ensembles page
    template <class F> void visit_members(F&& f) { f(groups); f(systems); f(exchanges); }
};
```

### Communicators (sections 1–3, 9)

```cpp
class Communicator {                                // owns one MPI communicator; move-only (RAII)
public:
    Communicator() = default;                       // null
    static Communicator world();                    // MPI_COMM_WORLD, not owned: never freed
    Communicator split(int color, int key) const;   // MPI_UNDEFINED gives a null communicator
    int      rank() const;
    int      size() const;
    bool     is_null() const;
    MPI_Comm handle() const;                        // for MPI calls only
    Communicator(Communicator&&) noexcept;
    Communicator& operator=(Communicator&&) noexcept;   // frees what it held before
    Communicator(const Communicator&) = delete;
    Communicator& operator=(const Communicator&) = delete;
    ~Communicator();                                // MPI_Comm_free if owned and not null
private:
    MPI_Comm comm_ = MPI_COMM_NULL;
    bool     owned_ = false;
};
```

### Groups and the run: page 2's structures, completed (sections 1–5, 9)

```cpp
struct Group {                                      // page 2, section 10
    std::string name;
    std::size_t index = 0;                          // which RunPlan::groups entry
    std::vector<System> systems;                    // stepped in turn on all the group's ranks (section 1)
    Communicator comm;                              // all the group's ranks (section 1)
    std::vector<Communicator> tasks;                // one per GroupPlan::tasks, in input order;
                                                    // null where this rank is not a member (sections 2, 3)
};

struct Run {                                        // page 2's Run, as each rank holds it
    RunPlan plan;                                   // on every rank
    std::vector<std::shared_ptr<const Topology>>    topologies;    // only those this rank's group uses;
    std::vector<std::shared_ptr<const Hamiltonian>> hamiltonians;  // null elsewhere (section 4)
    Group        group;                             // a rank belongs to exactly one group (section 1)
    Communicator leaders;                           // rank 0 of every group; null elsewhere (section 9)
};

const Communicator& task_comm(const Group& g, const GroupPlan& gp, const ForceProviderUse& u);
    // finds u.task among gp.tasks; a name that matches no task stops the run at setup
```

### Setup, in order (sections 1–5)

```cpp
Run setup(const Communicator& world, const std::string& input) {
    Run run;
    if (world.rank() == 0) run.plan = read_run_plan(input);       // the inputs page
    broadcast(run.plan, world.handle(), 0);                       // page 2, section 12
    check_group_sizes(run.plan, world.size());                    // section 1: the sizes add up
    run.group.index = group_of(run.plan, world.rank());
    run.group.comm  = world.split(static_cast<int>(run.group.index), world.rank());
    for (const TaskPlan& t : run.plan.groups[run.group.index].tasks)   // sections 2, 3
        run.group.tasks.push_back(run.group.comm.split(
            t.contains(run.group.comm.rank()) ? 0 : MPI_UNDEFINED, run.group.comm.rank()));
    run.leaders = world.split(run.group.comm.rank() == 0 ? 0 : MPI_UNDEFINED, world.rank());
    receive_group_objects(run, world);       // section 4: rank 0 → leaders → group; shared objects once
    create_force_providers(run);             // only on each force provider's task; checked collectively (section 4)
    for (System& s : run.group.systems)
        rebuild_local(s, run);               // atom arrays (every atom held), local terms (section 5)
    return run;
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);
    {
        Run run = setup(Communicator::world(), argv[1]);
        run_steps(run);
    }                                        // every communicator is freed here, before MPI_Finalize
    MPI_Finalize();
}
```

### Dividing the MM work and summing over ranks (sections 5, 6, 10)

```cpp
void rebuild_local_terms(const MmParameters& mm, const AtomArrays& atoms, const GlobalToLocal& map,
                         const Communicator& task, LocalTerms& out);
    // page 2, section 13, given this rank's place in the task.
    // Phase 1 (identity mapping): an even slice of each term block (section 5).
    // Domain decomposition: the terms this rank owns, by the rule of section 6.

void   sum_over_ranks(std::span<double> v, const Communicator& c);   // fixed order, the same bits on every rank
double sum_over_ranks(double x, const Communicator& c);              // gather, then add in rank order
    // every sum over ranks goes through these two (section 10); fixed point can replace them later
```

### Plugins and exchanges (sections 4, 8, 9)

```cpp
enum class MpiMode : std::uint8_t {                 // declared by the plugin (section 8)
    Serial,                                         // its task must have one rank
    EngineMpi,                                      // takes the task's communicator as a Fortran handle
    Worker                                          // its own MPI: a separate job, shared memory
};

struct ExchangeLabel {                              // what travels between groups (section 9)
    std::vector<double> control;                    // λ values
    double        temperature = 300.0;              // K
    std::uint32_t hamiltonian = 0;                  // index into Run::hamiltonians
    std::uint32_t replica = 0;                      // for the output
    template <class F> void visit_members(F&& f) { f(control); f(temperature); f(hamiltonian); f(replica); }
};

void swap_labels(Run& run, std::size_t partner_group, ExchangeLabel& label);
    // leaders swap on run.leaders, then broadcast inside the group; when and whether: the ensembles page
```

### Each use case on this design

The rows of page 1's use-case table, "Parallel" column, and what each one
uses:

| Use case | Uses |
|----------|------|
| Plain MM | one group, one task "mm" over all its ranks; replicated data (section 5); domain decomposition later (section 6) |
| Several systems per rank | `Group::systems`, stepped in turn on all the group's ranks |
| Alchemical change of atoms (TI, FEP, MBAR) | one group per λ window, or several windows in one group; λ exchange as labels (section 9) |
| Parameter-interpolated TI (PITI) | the parameter view is derived on each rank from the broadcast path (page 2, section 12); nothing new here |
| Replica exchange, nonequilibrium switching | `Run::leaders`; `ExchangeLabel`; swaps inside a group in memory |
| QM/MM | a `TaskPlan` "qm"; the plugin's communicator by its `MpiMode` (section 8) |
| MM → QM/MM | one group with tasks "mm" and "qm"; U₀ and U₁ from one pass (section 7) |
| ML/MM, pure ML | a `TaskPlan` "ml"; `MpiMode::Worker` when its MPI or libraries differ |
| Several QM regions, ONIOM | one `TaskPlan` per region; overlapping tasks run in input order (section 3) |

### What the later pages fill in

- **The inputs page:** the input syntax for groups, tasks and virtual ranks,
  and where each system's starting state comes from.
- **The energy and plugin page:** the plugin header, the capability report
  that declares `MpiMode`, and what crosses between the MM and QM tasks each
  step.
- **The neighbor-list page:** the pair list in local indices, with image
  shifts, and how its work is divided among the ranks of a task.
- **The PME page:** the reciprocal part across ranks: the distributed grid and
  FFT.
- **The integrators page:** constraints whose atoms sit on two ranks, once
  domain decomposition is built.
- **The QM and ML regions page:** the step schedule of the QM tasks.
- **The ensembles page:** `ExchangePlan`, when exchanges happen, how they are
  accepted, and how the output follows the replicas.

## What else it affects

- [Page 1](01-scope-and-roadmap.md): the use-case table's "Parallel" column is
  answered by the tentative design above; the acceptance test's item 3 is met
  by sections 5 and 10.
- [Page 2](02-data-structures.md): its `Run` now holds only the objects this
  rank's group uses, and one `Group` (section 4); its `Group` gains the
  communicators listed above; `ForceProviderUse::task` is resolved by
  `task_comm`. Page 2 was changed to match.
- [Page 5](05-plugins-mpi-and-library-versions.md): its sections 3, 7 and 8
  are now sections 4, 3 and 8 of this page, and will be removed from page 5
  when it is rewritten.
- [Old page 4](earlier/old-04-input-file-format.md): its sections 7 and 8 are
  now sections 1 and 2 of this page.
- [Page 6, neighbor lists](06-neighbor-lists.md): the neighbor list is built
  in local indices; under replicated data each rank builds the pairs of its
  share.
- [Page 7, PME](07-pme-long-range.md): the reciprocal part needs its own
  division among the ranks, then a distributed FFT.
