# 3. Parallelization: groups, tasks and the division of work

> **Draft (2026-12-05), written for development step 1** (see
> [page 1, the development order](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps));
> **brought into the current page form 2026-12-07.** Written from the
> outline discussed with the operator
> ([drafts/03-parallelization-outline.md](drafts/03-parallelization-outline.md)).
> It gathers the MPI sections of [old page 4](earlier/old-04-input-file-format.md)
> (sections 7–8) and of [page 5](05-plugins-mpi-and-library-versions.md)
> (sections 3, 7 and 8), and adds what no page discussed yet. It ends with
> the [tentative design](#tentative-design) that the later pages adopt.
>
> **Discussion material, not decisions.** The suggested choices below are
> proposals for the planners to discuss; none is approved. The
> [starting assumptions](#starting-assumptions-for-discussion) they rest on
> are listed after the sections, and the
> [tentative design](#tentative-design) names the option suggested for each
> question. Each section compares its question with how GROMACS, LAMMPS and
> sander/pmemd handle it: sander and pmemd as checked in the Amber source,
> GROMACS and LAMMPS as checked in their online documentation, and GROMACS's
> QM/MM and neural-network interfaces also in its source code. Not compared
> yet: LAMMPS in [D3.7](#d37-work-shared-by-an-mm--qmmm-pair), and how LAMMPS
> collects the atoms it sends to a QM code in
> [D3.8](#d38-what-the-qm-ml-and-other-plugin-force-providers-receive) (its
> documentation does not say).

1. [D3.1 Dividing the ranks into groups](#d31-dividing-the-ranks-into-groups)
2. [D3.2 Dividing a group's ranks among tasks](#d32-dividing-a-groups-ranks-among-tasks)
3. [D3.3 Tasks that share ranks](#d33-tasks-that-share-ranks)
4. [D3.4 What each rank receives](#d34-what-each-rank-receives)
5. [D3.5 Dividing one system's MM work among the ranks of its task](#d35-dividing-one-systems-mm-work-among-the-ranks-of-its-task)
6. [D3.6 Domain decomposition, in outline](#d36-domain-decomposition-in-outline)
   (an outline, no options)
7. [D3.7 Work shared by an MM → QM/MM pair](#d37-work-shared-by-an-mm--qmmm-pair)
8. [D3.8 What the QM, ML and other plugin force providers receive](#d38-what-the-qm-ml-and-other-plugin-force-providers-receive)
9. [D3.9 Handing a task's communicator to a force provider](#d39-handing-a-tasks-communicator-to-a-force-provider)
10. [D3.10 Exchanges between groups](#d310-exchanges-between-groups)
11. [D3.11 Sums over ranks, and reproducibility](#d311-sums-over-ranks-and-reproducibility)

Then the [starting assumptions](#starting-assumptions-for-discussion) the
suggestions rest on, and the [tentative design](#tentative-design): the
suggested option of each question, and the structures they give in one
listing.

Each question has a label D<page>.<number>: D3.5 is the fifth question on
this page. Each option has **Benefits**, **Limitations** and **Performance**
lists, and each decision ends with a **suggested choice** for discussion.
Code samples are modern C++ (C++20): data in standard
[containers](CPP_WORDS.md#container),
[owning pointers](CPP_WORDS.md#owning-pointer) (smart pointers),
[raw pointers](CPP_WORDS.md#raw-pointer) and [handles](CPP_WORDS.md#handle)
only at the MPI and plugin C interfaces, and no manual allocation (`new`).
The samples in D3.1–D3.11 are illustrations, simplified to show one idea.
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
[template](CPP_WORDS.md#template), [view](CPP_WORDS.md#view).

## Introduction

**Adopted from earlier pages:**
- [Page 1](01-scope-and-roadmap.md): the phase order
  ([D1.1](01-scope-and-roadmap.md#d11-the-phase-order), the phase order),
  whose first phase already includes the MPI broadcast and groups; the
  acceptance test
  ([D1.2](01-scope-and-roadmap.md#d12-the-first-milestones-acceptance-test),
  the first milestone's acceptance test), whose item 3 asks that the same
  run on different numbers of ranks agree within tolerance, so phase 1
  already runs one system on several ranks; and the use-case table's
  "Parallel" column
  ([D1.3](01-scope-and-roadmap.md#d13-the-development-order-inside-the-first-phases),
  the development order), which this page's tentative design must serve.
- [Page 2's tentative design](02-data-structures.md#tentative-design):
  - a run holds groups, and a group holds one or more systems
    ([D2.10](02-data-structures.md#d210-several-systems-per-rank-and-replicas),
    several systems per rank);
  - every system points to a shared, read-only topology and Hamiltonian,
    and owns its state
    ([D2.1](02-data-structures.md#d21-what-a-system-is), what a system is);
  - how an object is sent with MPI, and what is never sent but built on each
    rank ([D2.12](02-data-structures.md#d212-broadcasting-with-mpi),
    broadcasting with MPI);
  - global atom ids in the shared data; `AtomArrays`, which holds every atom
    of the system on every rank; and `MmWorkspace`, the CPU MM kernels'
    packed, spatially sorted copy of one region of space per rank
    ([D2.13](02-data-structures.md#d213-atom-indices-when-the-atoms-are-divided-among-ranks),
    atom indices when the atoms are divided among ranks, and
    [D2.2](02-data-structures.md#d22-coordinates-velocities-and-forces),
    coordinates, velocities and forces in memory);
  - `ForceProviderUse::task`, the name of the task that runs a force
    provider. This page says what a task is.

### What this page is about

A run in this design is one or more systems: λ windows, replicas, a QM/MM
system next to an MM reference. Each system has a Hamiltonian made of force
providers (the MM kernels, a QM plugin, an ML plugin;
[page 2 explains the word](02-data-structures.md#two-kinds-of-components-parameter-builders-and-force-providers)). This page asks how the MPI ranks of one job are divided among the
systems and among the force providers, what each rank receives at setup, and
how the work of one system is divided among several ranks.

sander and pmemd give one answer to most of this. Each line of a groupfile
is one system on its own set of ranks, and every rank of a set computes
every part of its system, QM/MM included. By default the sets have equal
sizes (sander requires it; pmemd can also take a list of ranks per group,
[D3.1](#d31-dividing-the-ranks-into-groups)). That answer stops working
when a run mixes a cheap system with an expensive one, when an MM
calculation that scales to 32 ranks shares a system with an ab initio QM
region that can use hundreds, or when twelve λ windows should run on a node
with four cores.

Two words of this design describe the answer.

**Group.** A set of ranks with its own MPI communicator that steps one or
more systems together. Every rank belongs to exactly one group. Groups run
side by side and talk to each other only for exchanges
([D3.10](#d310-exchanges-between-groups)). Rank 0 of a group is its
**leader**. Closest in sander and pmemd: the ranks that run one line of a
groupfile, except that a group can hold several systems (D2.10).

**Task.** A part of a group's ranks, with its own communicator, that runs
some of the group's force providers, one after the other. Every force
provider names its task. The plain case is one task over all the group's
ranks that runs every force provider: in QM/MM, the MM force provider and
the QM plugin then use the same ranks and one communicator, one after the
other. A QM task does not need ranks of its own. Tasks are there for the
runs in which one force provider should use fewer ranks, or other ranks,
than another. For example, in a QM/MM group of 128 ranks, task "mm" may be
ranks 0–7 and run the MM force provider, while task "qm" runs the QM plugin
on all 128 ranks (the two tasks overlap,
[D3.3](#d33-tasks-that-share-ranks)) or on ranks 8–127 (they are
disjoint). Closest in sander and pmemd: sander runs its built-in QM/MM on
the communicator of its MM part, which is the plain case; pmemd gives the
reciprocal part of PME to a subset of its ranks, chosen by the program
([D3.2](#d32-dividing-a-groups-ranks-among-tasks) has the details).

```mermaid
flowchart TB
    J["the job: all ranks"] --> G1 & G2
    G1["group 'windows': 4 ranks<br/>5 systems: λ = 0, 0.25, 0.5, 0.75, 1"]
    G2["group 'qmmm': 128 ranks<br/>1 system"]
    G1 --> T1["task 'mm': ranks 0–3<br/>the MM force provider,<br/>for each system in turn"]
    G2 --> T2["task 'mm': ranks 0–7<br/>the MM force provider"]
    G2 --> T3["task 'qm': ranks 0–127<br/>(or 8–127)<br/>the QM plugin"]
    T2 --> W["one system's MM work divided among ranks 0–7:<br/>every atom on every rank, one region per rank (D3.5);<br/>domain decomposition later (D3.6)"]
    L["leaders: rank 0 of each group"] -.->|"exchanges (D3.10)"| G1 & G2
```

Who talks to whom, and how often:

| Between | What | How often |
|---------|------|-----------|
| rank 0 and the other ranks | the input: topologies, Hamiltonians, states ([D3.4](#d34-what-each-rank-receives)) | once, at setup |
| the ranks of one task | forces summed (every atom on every rank, [D3.5](#d35-dividing-one-systems-mm-work-among-the-ranks-of-its-task)), or ghost coordinates and forces (domain decomposition, [D3.6](#d36-domain-decomposition-in-outline)) | every step |
| the tasks of one group | the plugin's request: built from their own copy by the ranks that are also in the MM task (D2.13), and broadcast to the plugin's other ranks, whose coordinates the integrator does not update ([D3.8](#d38-what-the-qm-ml-and-other-plugin-force-providers-receive)); the QM task's energy and forces go back to the MM task (what exactly: the energy and plugin page, [page 5](05-plugins-mpi-and-library-versions.md)) | every step |
| the group leaders | the labels or the states of an exchange (D3.10) | every few hundred steps |

Threads inside a rank are not part of the first design (parallelism starts
with MPI, a [starting assumption](#starting-assumptions-for-discussion)).
The data structures keep room for them: there is no global mutable state,
and every evaluation adds into its own force array.

What the kinds of simulation need, from page 1's "Parallel" column:
- plain MM: the broadcast, and domain decomposition later;
- several systems per rank: a group holds several systems;
- alchemical changes and PITI: λ windows in groups; the PITI parameter view
  rebuilt on each rank;
- replica exchange and nonequilibrium switching: exchanges between groups;
- QM/MM, ML/MM and several QM regions: a QM or ML force provider per region,
  on all of the group's ranks or on a task of its own (it needs no ranks of
  its own: D3.3), receiving its atoms and embedding charges in a request of
  their own, not cut along the ranks' regions
  ([D3.8](#d38-what-the-qm-ml-and-other-plugin-force-providers-receive));
- MM → QM/MM: the same ranks for U₀ and U₁, or two groups building the lists
  in tandem ([D3.7](#d37-work-shared-by-an-mm--qmmm-pair)).

## D3.1 Dividing the ranks into groups

**The decision:** groups may get different numbers of ranks; where and in
what form does the user say how many?

In sander and pmemd terms, this asks how the ranks are divided among the
lines of a groupfile. Today both divide them evenly: each line gets the same
number of ranks (pmemd can also take a processor map file, `-gpes`; see
"How other MD packages do it" below). Equal division is wrong whenever the
groups differ in cost. For example, a job runs the 11 λ windows of a ligand
change in water (about 2,500 atoms) side by side with the 11 windows of the
same change in the protein complex (about 40,000 atoms), one group per
window. Giving each water window 2 ranks and each complex window 16 uses 198
ranks well; equal groups give every window 9, too many for water and too
few for the complex. So the new engine lets each group have its own size,
keeps equal division as the default when nothing is given, and this section
asks how the sizes are written.

**Groups and tasks are two different divisions.** A group runs its own
systems for the whole run, at the same time as the other groups run theirs.
So a rank belongs to exactly one group: the groups of a job never overlap,
and their sizes add up to the job's rank count. Overlap happens one level
down, between the **tasks** inside one group
([D3.2](#d32-dividing-a-groups-ranks-among-tasks),
[D3.3](#d33-tasks-that-share-ranks)). The layout in which the QM plugin
uses all of a group's ranks and the MM force provider a subset of the same
ranks is D3.3's option B, its suggested choice. During the short MM part,
the ranks that only run QM wait. During the long QM evaluation, no rank is
held back for MM alone.

```mermaid
flowchart TB
    J["the job's ranks"] --> GA & GB
    GA["group A: one system<br/>(its own ranks, for the whole run)"]
    GB["group B: another system<br/>(its own ranks, at the same time)"]
    GA --> TQ["task 'qm': all of group A's ranks"]
    GA --> TM["task 'mm': some of the same ranks<br/>(tasks may overlap: D3.3)"]
```

A run with one system, as most QM/MM runs are, has one group holding all
the job's ranks, and this section's question does not arise. It matters
when a job runs several systems side by side, such as λ windows or
replicas, and they cost different amounts. Several systems can also share
all of one group's ranks instead, stepped one after another
([D2.10](02-data-structures.md#d210-several-systems-per-rank-and-replicas)).

**What is settled already.** A new JSON input format replaces mdin, with a
converter from mdin (operator, 2026-11-30;
[page 4](04-files-input-python.md)). Groupfiles are read through that
converter, so existing inputs keep working (page 1 lists "the groupfile
converter" for phase 2): groupfiles remain only as an old input to convert,
and the new format describes the systems, their Hamiltonians and the groups
in one input. A groupfile line has no size, so the converter writes equal
sizes, or pmemd's processor map when one is given. The operator's earliest
description put the rank layout in the input: "the input json-like data
structure should also apply a mapping between models and MPI processes"
(the prompts in `docs/sources/`).

However the sizes are written, the groups are made the same way: an MPI
communicator per group, split from the job's communicator, with groups as
contiguous ranges of ranks. The design wraps each communicator in a small
[class](CPP_WORDS.md#struct-and-class) that frees it when it goes away
([RAII](CPP_WORDS.md#raii)) and that can be handed on but not copied (a
[move-only type](CPP_WORDS.md#move-only-type)):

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
([D2.10](02-data-structures.md#d210-several-systems-per-rank-and-replicas)).
Systems that should run side by side, each on its own ranks, go in separate
groups.

The options differ in where the sizes are written and in what form. None
of them changes the speed of the run: the sizes are fixed at start-up, and
the same sizes run the same way however they were written. So "Performance"
below is about setup and about the cost of a wrong size.

### Option A: an exact size per group, in the input file

```json
"groups": [
  { "name": "water-0",   "size": 2,  "systems": ["water-l0"] },
  { "name": "complex-0", "size": 16, "systems": ["complex-l0"] }
]
```

At start-up the sizes must add up to the job's rank count, or the run stops
with a message naming both numbers.

**Benefits**
- One file describes the whole run, as the operator's first description
  asked.
- What runs is exactly what is written: easy to check.

**Limitations**
- The same study on another machine, or with another rank count, needs an
  edited input.

**Performance**
- A wrong size wastes ranks for the whole run; the message at start-up
  catches only sizes that do not add up.

### Option B: a separate layout file, named on the command line

```text
# layout.txt: one line per group, matched to the input's group names
water-0     2
complex-0  16
```

As pmemd's `-gpes` processor map is: the input file holds the science, the
layout file the machine-dependent part.

**Benefits**
- The input stays the same on every machine; only the small layout file
  changes.

**Limitations**
- A run needs two files, and they must agree on the groups' names.
- A layout file written for one input does not fit another.

**Performance**
- As option A.

### Option C: on the command line

```bash
mpirun -np 198 engine run.json --group-sizes 2x11,16x11
```

As GROMACS's `-multidir` and LAMMPS's `-partition` are given.

**Benefits**
- Nothing to edit for a different machine: the job script carries the
  layout next to its rank count.

**Limitations**
- Readable for a few groups; error-prone for 22, and the order must match
  the input's groups.

**Performance**
- As option A.

### Option D: a weight per group, in the input file

```json
"groups": [
  { "name": "water-0",   "weight": 1, "systems": ["water-l0"] },
  { "name": "complex-0", "weight": 8, "systems": ["complex-l0"] },
  { "name": "qmmm",      "size": 128, "systems": ["qmmm"] }
]
```

Each group's weight is its share of the ranks. At start-up the weights are
scaled to the ranks left after the groups with an exact size, and rounded so
that the sizes add up (2 and 16 on 198 ranks, 1 and 8 on 99); the sizes used
are printed. A weight that scales to less than one rank stops the run with
a message. A group that must have an exact count is given a size, as in
option A. No weights and no sizes means equal weights: equal division.

**Benefits**
- One input, and it runs unchanged on any rank count.
- The user still states what each group costs, which is the point of
  letting sizes differ.

**Limitations**
- The sizes are not written anywhere until the run prints them.
- Rounding can give two groups of equal weight sizes that differ by one
  rank.

**Performance**
- As option A, with the sizes scaled to each machine instead of edited.

### Option E: sizes chosen automatically from estimated costs

```cpp
// Sizes from a cost model: the estimated cost of one step of each group.
std::vector<double> cost;
for (const GroupPlan& g : plan.groups) cost.push_back(estimate_step_cost(g));   // the hard part
const double total = std::accumulate(cost.begin(), cost.end(), 0.0);
for (std::size_t g = 0; g < plan.groups.size(); ++g)
    plan.groups[g].size = std::max(1, static_cast<int>(world.size() * cost[g] / total));
// ... then adjust the sizes so that they add up to world.size()
```

**Benefits**
- No tuning by the user.

**Limitations**
- Cost models for QM, ML and MM methods on different hardware are hard to get
  right, and a wrong hidden estimate is worse than a visible choice.

**Performance**
- Only as good as the cost model.

### How other MD packages do it

- **GROMACS:** `mdrun -multidir` runs n simulations, each in its own
  directory; started on x ranks, with x a multiple of n, it gives each
  simulation x/n ranks: equal division, chosen on the command line.
- **LAMMPS:** `-partition` splits the processes into partitions, and "each
  partition runs its own simulation". Partitions may differ in size:
  `-partition 8x2 4 5` makes eight partitions of 2 processes, one of 4 and
  one of 5, and the sizes must add up to the number of processes (option C:
  sizes on the command line).
- **sander:** `-ng` and a groupfile run several groups; the rank count must
  be a multiple of the number of groups, or sander stops with "the number
  of processors is not a multiple of the number of groups"
  (`AmberTools/src/sander/multisander.F90`, whose header lists different
  group sizes as a to-do item). Equal division, with nothing to write.
- **pmemd:** the same rule by default (`src/pmemd/src/multipmemd.F90`
  checks `mod(worldsize, numgroups)`). With `-gpes <file>`, a processor map
  file lists the ranks of each group, one line per group, so groups can
  differ in size; ranks left over go to the last group when its line is
  blank (`get_cmdline.F90`; `assign_communicator` in `multipmemd.F90`). That
  is option B, with lists of ranks instead of sizes.
- **The operator's unpublished sander.** The operator modified a copy of
  sander for their own research: it connects sander to an ab initio QM/MM
  program of their own and adds group options. The code was never
  released, so what is said about it on this page comes from reading it.
  A groupfile line may carry `-gsize N`, the group's ranks, and
  `-gmmsize M`, how many of them run sander's MM; the rest of the group's
  ranks are seen only by the QM program. Lines without `-gsize` share the
  remaining ranks equally; `-gmmsize` defaults to the group's size and is
  capped by it. The sizes must add up to the job's rank count, or the run
  stops naming both numbers, and a table of every group's total and MM
  ranks is printed. That is option A, written on the input line, with
  option D's rule for the groups left without a size (equal weights).

The contrast: GROMACS and sander divide the ranks evenly. LAMMPS and pmemd's
processor map let groups differ in size, and both keep the layout out of
the physics input: LAMMPS on the command line (option C), pmemd in a
separate map file (option B). None of them chooses sizes for the user
(option E). Option D keeps the layout in the input, as the operator's first
description asked, but in a form that does not depend on the machine. The
operator's unpublished sander already combined exact sizes with equal shares
of the rest; option D generalizes the shares to weights.

Sources: [GROMACS mdrun features](https://manual.gromacs.org/current/user-guide/mdrun-features.html);
[LAMMPS command-line options](https://docs.lammps.org/Run_options.html).

### Suggested choice: option D, with option A's exact sizes allowed; option E perhaps later, as a helper that suggests weights

**Why:** one input describes the whole run, as the operator's first
description asked, and it still runs unchanged on a machine with a different
rank count, which is why the other packages keep the layout out of their
inputs. The user, who knows the cost of an ab initio QM region far better
than any model we could ship, states the costs as weights; an exact size
remains possible where a group must have a given count, and equal division
is what no weights mean. Groupfiles are read only through the converter,
which writes equal weights (or pmemd's map, as exact sizes). The tasks'
rank ranges inside a group ([D3.2](#d32-dividing-a-groups-ranks-among-tasks))
raise the same question, and the same answer would apply to them.

## D3.2 Dividing a group's ranks among tasks

**The decision:** inside one group, can different ranks run different force
providers of the Hamiltonian?

This matters most in QM/MM. MM for a solvated protein may scale to about 32
ranks, while an ab initio QM region in the same system can use hundreds. If
every rank of the group runs every force provider, one of them may run at
the wrong scale. (For a semiempirical QM region, which uses few ranks, the
plain case of one task often suits both.)

### Option A: every rank of the group runs every force provider

```cpp
// Every rank of the group calls every force provider in turn, on the group's communicator.
for (const ForceProviderUse& u : system.hamiltonian->force_providers)
    u.force_provider->evaluate(system.state, Request::EnergyAndForces, eval,
                               u.weight.value(system.state.control));
```

**Benefits**
- One communicator per group.

**Limitations**
- The group size must suit every force provider at once.

**Performance**
- With 200 ranks the MM part spends most of its time communicating. With 32,
  an ab initio QM part runs several times slower than it could.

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

(This split gives each rank one task, the disjoint case;
[D3.3](#d33-tasks-that-share-ranks) splits once per task so that tasks can
overlap.) Each step the tasks' results meet on the group's communicator. The
QM task sends its energy and its forces (on the QM and link atoms, and on
the MM atoms that feel the QM region) to the MM task, which adds everything
up and integrates. What exactly crosses, and in which form, is the energy
and plugin page's question ([page 5](05-plugins-mpi-and-library-versions.md)).

**Benefits**
- Each force provider runs at the rank count it scales to.
- The layout is written once, in virtual ranks, for any machine.

**Limitations**
- Force providers in different tasks exchange data every step, through a
  defined interface (the plugin interface must allow it).

**Performance**
- The QM task gets the ranks it can use, and the MM task doesn't waste ranks
  on communication.
- MM and QM forces come from the same coordinates. When the tasks are
  disjoint, they run at the same time, and a step takes as long as the
  slower task, not the sum.

### How other MD packages do it

- **GROMACS** can select "some ranks ... to do only the PME mesh
  calculation", while the other ranks, the particle-particle (PP) ranks,
  "do all the rest of the work"; coordinates and forces then travel between
  PP and PME ranks. By default it dedicates PME ranks only when a run has
  at least 12 threads, and then about a quarter of the ranks (`-npme` sets
  the number). That is option B for one fixed pair of tasks.
- **LAMMPS:** `run_style verlet/split` runs the KSpace part (its PME and
  similar long-range solvers) on a second partition and everything else on
  the first; the first must be as large as the second or an integer
  multiple of it, and 3 times larger is "typically" a good choice. Option B,
  for the long-range part.
- **sander** runs its built-in QM/MM on the communicator of its MM part:
  "For regular QMMM MD simulations this will be the same size as commsander
  and have the same members", with a note that a smaller QM communicator
  would be possible in theory (`AmberTools/src/sqm/qmmm_module.F90`, shared
  by sander). That is option A. sander also has a `-nrecip` option that
  gives the reciprocal part of PME its own ranks, but only in builds with
  `EWGRPS` defined, which no build file in the tree sets
  (`AmberTools/src/sander/ew_setup.F90`, `mdfil.F90`).
- **pmemd** gives the reciprocal-space FFT work to a subset of its ranks,
  sized from a measured workload (`recip_numtasks`, `i_do_recip`;
  `src/pmemd/src/loadbal.F90`, `pme_slab_fft.F90`). These ranks also
  compute direct-space forces, so the subset overlaps the rest
  ([D3.3](#d33-tasks-that-share-ranks)).

The contrast: the three MM codes each split off one particular part, the
reciprocal sum of PME, and the code decides the split. Option B makes the
split general: any force provider names a task, and the input sets the
ranges. sander's QM/MM is option A, and it is the plain case of option B
(one task over all ranks).

Sources: [GROMACS mdrun performance](https://manual.gromacs.org/current/user-guide/mdrun-performance.html),
[domain decomposition](https://manual.gromacs.org/current/reference-manual/algorithms/parallelization-domain-decomp.html);
[LAMMPS run_style](https://docs.lammps.org/run_style.html).

### Suggested choice: option B, tasks with virtual rank ranges

**Why:** it is the only option that lets a cheap method and an expensive one
share a system without one of them running at the wrong scale. A group with
one task over all its ranks is exactly option A, so the plain case costs
nothing.

## D3.3 Tasks that share ranks

**The decision:** may a rank belong to more than one task, and if so, how do
the tasks share it?

Under either option below, the MM force provider and a QM plugin can share
one communicator by belonging to the same task, which then runs them one
after the other. That is the plain case, and it is what sander does today.
This section is about different tasks that share ranks.

The operator's first description of the layout (in the prompts collected in
`docs/sources/`) had the MM part on the first 8 ranks and a QM/MM plugin on
all 128, with several plugins whose ranks overlap running one after the
other, and any of them allowed to overlap the MM part. The QM task then
needs no ranks of its own, and every rank that belongs to both tasks must
run them in the same order:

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
per rank ([D3.2](#d32-dividing-a-groups-ranks-among-tasks)'s code).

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
- The layout first described works: MM on ranks 0–7, QM on ranks 0–127, a
  second QM plugin on ranks 0–63 running after the first on the shared ranks.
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

### How other MD packages do it

- **The operator's unpublished sander** (described in
  [D3.1](#d31-dividing-the-ranks-into-groups)) ran exactly the layout of
  option B: `-gmmsize M` makes the group's first M ranks sander's MM
  communicator, and the QM program runs on all of the group's ranks. The
  ranks outside the MM communicator wait in a loop for a broadcast from the
  group's rank 0. Each step it sends a short message (the calculation type,
  the QM and MM atom counts, the step) and then the QM coordinates and
  charges and the MM coordinates and charges; all the group's ranks then run
  the SCF together. At the end, rank 0 broadcasts a stop message. The
  operator's reason for the split (2026-12-07): sander itself crashed with
  segmentation faults on some computers when its communicator was too
  large, so `-gmmsize` was set to the number of cores on one node and
  `-gsize` to the number of ranks wanted for the QM calculation. The
  overlap gave the QM program more ranks without enlarging sander's MM
  communicator.
- **sander** runs QM and MM on the same ranks, one after the other, on one
  communicator (`AmberTools/src/sqm/qmmm_module.F90`; D3.2): one task
  holding both force providers.
- **pmemd**: the ranks that do PME's reciprocal work also compute
  direct-space forces (D3.2). When it divides the atoms at constant
  pressure, it avoids giving extra atoms to ranks with reciprocal work: "We
  do not overflow to tasks with a recip force workload if we have a choice"
  (`divide_atoms` in
  `src/pmemd/src/parallel.F90`). Overlapping tasks, with the overlap
  balanced by the program.
- **GROMACS**'s separate PME ranks do only the PME mesh, and **LAMMPS**'s
  `verlet/split` puts KSpace on its own partition (D3.2): disjoint tasks
  (option A).

The contrast: GROMACS and LAMMPS keep their tasks disjoint; pmemd overlaps
them and balances the load itself; sander overlaps QM and MM completely.
Option B allows each of these layouts from the input. None of the packages
has several overlapping tasks named in the input, run in a fixed order; that
rule is what option B adds to keep the collective calls matched.

### Suggested choice: option B, with disjoint tasks as the default the converter writes

**Why:** it allows the layout first described, and it follows the
operator's point that a QM task needs no ranks of its own. It costs only an
ordering rule that the engine enforces itself. Users choose overlap when ranks are scarce and
disjoint tasks when time matters, with the same input format. The converter
from groupfiles ([page 4](04-files-input-python.md)) has no rank layout to
translate, so its default is disjoint: for a sander QM/MM line, one task
over all the group's ranks that runs the MM force provider and the QM plugin
one after the other on one communicator, as sander does. The split becomes
one call per task instead of one per group. The fixed task order also keeps
the sums in a fixed order, which
[D3.11](#d311-sums-over-ranks-and-reproducibility) needs.

## D3.4 What each rank receives

**The decision:** who reads the input files, and which ranks receive which
objects?

[D2.12](02-data-structures.md#d212-broadcasting-with-mpi) (broadcasting
with MPI) suggests *how* an object is sent: each struct lists its members
once, and two MPI calls send any object, packed into bytes
([serialization](CPP_WORDS.md#serialization)). It also suggests what is
never sent: the MM Hamiltonian parameters are compiled on every rank, and
views, neighbor lists and plugin instances are built on every rank. What is
left open is *who* receives the rest. The run plan, which says which groups
exist, how large they are and which systems each holds, is small and goes to
every rank first. The question is the large objects: topologies,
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
  ligand in water in another gives each of the ligand's ranks a topology it
  never uses, plus the MM Hamiltonian parameters compiled from it: a few
  hundred MB per rank (the estimate of [D2.13](02-data-structures.md#d213-atom-indices-when-the-atoms-are-divided-among-ranks)); with 64 ranks per node, on the
  order of 10 GB per node.

**Performance**
- One broadcast at setup; its time hardly matters. The memory is the cost.

### Option B: rank 0 reads; each group receives what its systems use

Rank 0 packs, for each group, the topologies, Hamiltonians and states its
systems use, each shared object once, plus the Hamiltonians its exchanges may
bring ([D3.10](#d310-exchanges-between-groups)). It sends each group's bytes
to the group's leader, which broadcasts them inside its group.

```cpp
std::vector<std::byte> bytes;
if (world.rank() == 0) {                                 // rank 0 is the leader of group 0
    for (int g = 1; g < n_groups; ++g)
        send_bytes(pack_group(run, plan.groups[g]), leaders, /*to=*/g);
    bytes = pack_group(run, plan.groups[0]);
} else if (group.rank() == 0) {
    bytes = receive_bytes(leaders, /*from=*/0);          // the leaders' communicator (D3.10)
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
  add to the list (D3.10).
- Two stages (rank 0 to the leaders, then inside each group) instead of one
  broadcast.

**Performance**
- Setup only. Memory per rank is that of its own group's systems.

### Option C: every rank reads the files itself

```cpp
// Every rank parses the files; a failure on any rank must stop all of them.
int ok = 1;
try { run = read_inputs(input_file); } catch (const InputError&) { ok = 0; }
int all_ok = 0;
MPI_Allreduce(&ok, &all_ok, 1, MPI_INT, MPI_MIN, world.handle());   // C interface
if (all_ok == 0) stop_all("input error on at least one rank");     // reported once, by rank 0
```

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
plugin page ([page 5](05-plugins-mpi-and-library-versions.md)).

### How other MD packages do it

- **sander and pmemd:** each line of a groupfile names its own input files
  (input, topology, coordinates). Rank 0 of each group reads its line's
  files and broadcasts the data inside its group: sander's `startup` sends
  "data needed by all nodes once at startup from master after master has
  read in all data" on the group's communicator
  (`AmberTools/src/sander/parallel.F90`); pmemd's group rank 0 runs
  `master_setup` and the other ranks receive the data through the `bcast_*`
  routines (`src/pmemd/src/pmemd.F90`, `pme_alltasks_setup.F90`).
- **GROMACS:** with `-multidir`, each simulation has its own directory and
  its own run input file.
- **LAMMPS:** "All partitions execute the same input script"; a world-style
  variable takes a different value on each partition, for example in a file
  name.

The contrast: in sander and pmemd every rank holds only its own group's
system, as in option B, but each group's leader reads its own files rather
than receiving them from rank 0. Option B keeps one reader, so that the
input is parsed and checked once, while giving each rank the same memory as
in sander and pmemd. GROMACS and LAMMPS also give each simulation its own
input; who reads it inside a simulation is not described in the pages
checked.

Sources: [GROMACS mdrun features](https://manual.gromacs.org/current/user-guide/mdrun-features.html);
[LAMMPS multi-replica simulations](https://docs.lammps.org/Howto_replica.html).

### Suggested choice: option B

**Why:** memory per rank follows what the rank uses, with the same packing
code as page 2. The cost is a list of what each group needs, which the plan
mostly has already, because every system names its topology and Hamiltonian.
Page 2's tentative design already reflects it: a rank's `Run` holds only the
objects its group uses (see the [tentative design](#tentative-design) below).

## D3.5 Dividing one system's MM work among the ranks of its task

**The decision:** when the MM task of a group has several ranks, how do they
divide one system's MM work in phase 1?

[D2.13](02-data-structures.md#d213-atom-indices-when-the-atoms-are-divided-among-ranks)
(atom indices when the atoms are divided among ranks) suggests what a rank
holds and which indices the kernels use:
- the shared data (the topology and the MM Hamiltonian parameters) uses
  global atom ids;
- `AtomArrays` holds every atom of the system on every rank, in topology
  order, so an atom's local index equals its global id (D2.13 calls this the
  identity mapping);
- the CPU MM kernels work on an `MmWorkspace`: a packed copy of the atoms in
  one region of space per rank, plus the atoms within the cutoff of it,
  sorted so that atoms close in space are close in memory
  ([D2.2](02-data-structures.md#d22-coordinates-velocities-and-forces),
  option C, and D2.13, option D). A plain kernel on `AtomArrays` stays as
  the reference.

What D2.13 leaves open is how many ranks share one system's MM work in
phase 1, and how their partial forces come together.

### Option A: one rank per system in phase 1

The MM task of every group has one rank. Parallelism comes only from groups,
from several systems per group, and from tasks.

```cpp
// Phase 1 with one rank per system: every MM task has exactly one rank.
for (const GroupPlan& g : plan.groups)
    if (mm_task(g).count != 1)
        throw SetupError("group '" + g.name + "': phase 1 runs each system's MM part on one rank");
mm_kernels(ws);                         // the whole system on this rank; no sum over ranks
```

**Benefits**
- The simplest; no sums over ranks inside a task.

**Limitations**
- Fails the acceptance test's item 3, which compares runs on different rank
  counts.
- One large system cannot use more than one core for its MM part.

**Performance**
- No communication inside the MM task, but a 100,000-atom PME system on one
  core is slow.

### Option B: replicated data: every rank holds every atom and computes the MM work of its region

"Replicated data" is the usual name for this scheme. Every rank of the task
holds all coordinates (D2.13). The CPU MM force provider gives each rank a
region of space. The rank's `MmWorkspace` gathers the atoms of that region
and the atoms around it, the kernels compute the pairs and bonded terms of
the region, and the forces are added back into the full-size force array.
The forces are then summed over the task, so every rank has the total force
on every atom, and every rank integrates every atom in the same way, which
keeps the copies identical. The plain reference kernel divides the same work
more simply, by an even slice of each term block and of the pair list
(D2.13, option A).

```cpp
// Each step, on every rank of the MM task. The workspace was rebuilt with the
// neighbor list: this rank's region, sorted in space (D2.13, option D).
void mm_forces(MmWorkspace& ws, const State& s, const Communicator& task, Evaluation& eval) {
    ws.gather(s.atoms.xyz);              // the region and the atoms around it, packed
    mm_kernels(ws);                      // pairs and bonded terms of this region only
    ws.scatter_forces(eval.force);       // packed slots -> the full-size force array (+=)
    sum_over_ranks(eval.force, task);    // D3.11: every rank gets every force, the same bits
}

// The reference kernel's share: an even slice of each term block, fixed at setup.
struct Slice { std::size_t first = 0, count = 0; };
Slice my_slice(std::size_t n, int rank, int size) {
    const std::size_t r = rank, base = n / size, extra = n % size;
    return { r * base + std::min(r, extra), base + (r < extra ? 1 : 0) };
}
```

`sum_over_ranks` takes the force array as a [span](CPP_WORDS.md#span) (a
[view](CPP_WORDS.md#view) of contiguous data, with its length) and the
task's communicator as a [`const`](CPP_WORDS.md#const)
[reference](CPP_WORDS.md#reference): it reads the communicator and never
copies it. The share each rank computes is chosen
in one place per kernel path: `MmWorkspace::rebuild` for the CPU MM kernels
(page 2), and `rebuild_local_terms` for the reference kernel. Under domain
decomposition ([D3.6](#d36-domain-decomposition-in-outline)) the workspace
fills from the rank's owned atoms and ghosts instead of from every atom
(D2.13). The kernels loop over whatever they are given.

**Benefits**
- No ghosts, no migration, no rule for terms that span ranks: every atom
  near a region is already on the rank.
- Every rank has every coordinate, so SHAKE, the integrator, the output and
  the QM and ML force providers need no further communication. A QM plugin
  on the same ranks finds its region's coordinates already there (D2.13);
  what it receives is
  [D3.8](#d38-what-the-qm-ml-and-other-plugin-force-providers-receive)'s
  question.
- The pair work is divided in space, so each rank's pairs are compact in
  memory, and its pair count follows the density of its region.
- The kernels take a packed working copy and local term lists, as page 2
  suggests, so domain decomposition later changes what the workspace is
  filled from and the communication, not the kernels.
- It stays useful afterwards: as the reference that domain decomposition is
  tested against, for small systems, and as the default of the CPU path,
  whose QM/MM and ML runs are dominated by the QM or ML step (D2.13).

**Limitations**
- Every rank holds all coordinates and forces: 48 bytes per atom, 48 MB for a
  million atoms. That is small.
- The forces are summed over the task every step: 3n doubles per rank. That
  stops scaling beyond a node or two, which is the limit domain decomposition
  exists to remove.
- The regions must hold about the same number of pairs, not the same volume,
  or ranks with dense regions get more work. How the pair list is built and
  balanced is on the neighbor-list page
  ([page 6](06-neighbor-lists.md)); the reciprocal part of PME is on the PME
  page ([page 7](07-pme-long-range.md)).
- The sort that orders the workspace must be deterministic (ties broken by
  global id), so that two runs on the same ranks add the forces in the same
  order (D2.13).

**Performance**
- On one node the sum goes through shared memory and is fast compared with
  the force calculation; across nodes it is bound by network bandwidth.
- The gather and the scatter cost a few tens of bytes per held atom per step,
  small next to a pair loop that visits each atom several hundred times
  (D2.13).

### Option C: domain decomposition from phase 1

```cpp
// Every step under domain decomposition (D3.6): each rank holds its owned atoms and ghosts.
halo.send_coordinates(state.atoms);      // owned atoms → the neighbors' ghost copies
mm_forces_local(ws, state, eval);        // the terms and pairs this rank owns
halo.return_ghost_forces(eval.force);    // forces on ghosts → their owners (+=)
integrate_owned(state);                  // the first n_owned atoms only
if (needs_rebuild) migrate_and_resort(state, halo, ws);   // send lists rebuilt with the order
```

**Benefits**
- The scale target from the start; no second scheme to write.

**Limitations**
- The hardest part (ghosts, migration, terms spanning ranks, constraints across
  ranks, a distributed FFT) comes before the first working MD.
- Energies are compared with sander's while the communication is also being
  debugged, so an error can come from either.

**Performance**
- The best scaling, but not needed for the phase 1 test systems.

### How other MD packages do it

- **sander** uses "a replicated data paradigm"
  (`AmberTools/src/sander/parallel.h`): every rank holds every atom. Each
  rank adds the forces of its share of the work into a full-size force
  array: a slice of each bonded-term list (`ene.F90`) and a range of the
  cells of the neighbor-list grid (`nonbond_list.F90`, `myindexlo` and
  `myindexhi`).
  The force arrays are then summed with a reduce-scatter, so that each rank
  receives the total force for its own slice of the atoms only
  (`AmberTools/src/sander/parallel.F90`, `fdist` and `fsum`). Each rank
  integrates its slice (`runmd.F90`, `istart` and `iend` from `iparpt`), and
  an all-gather sends the new coordinates to every rank (`parallel.F90`,
  `xdist`). That is option B with a different last step: each atom is
  integrated by one rank, then copied to all.
- **pmemd** (its default MPI code) divides the atoms in space. Each rank
  owns the atoms in a range of cells of its grid (`divide_atoms` in
  `src/pmemd/src/parallel.F90`). Its arrays have room for every atom, but it
  moves only its own atoms; it receives the coordinates of the other atoms
  its work uses (`get_send_atm_lst`, `distribute_crds`), and sends the
  forces on those atoms back to their owners (`distribute_img_frcs`). The
  division is redone and rebalanced during the run (`do_atm_redistribution`;
  `loadbal.F90`). That is option C. pmemd has a second MPI code path, chosen
  with `midpoint = 1` in the input, that divides the box into a grid of
  subdomains, one per rank, each with ghost cells around it
  (`mdin_ctrl_dat.F90`, `processor.F90`).
- **GROMACS** divides the box into domain cells, each assigned to one
  particle-particle rank, which "handles all of the particle-particle (PP)
  interactions for its members" (option C).
- **LAMMPS:** each process owns the atoms of its subdomain and keeps ghost
  copies of the atoms up to the communication cutoff (option C).

The contrast: GROMACS, LAMMPS and pmemd are MM codes scaled across many
nodes, and they divide the atoms (option C). sander, whose QM/MM runs on the
CPU, is option B: it keeps every atom on every rank and, like option B's
workspace, divides the pair work in space. Its last step is a variant worth
keeping in view: integrating each atom on one rank and then gathering the
coordinates moves as much data as summing the forces onto every rank, and it
does not need the summed forces to be bit-identical on every rank
([D3.11](#d311-sums-over-ranks-and-reproducibility)).

Sources: [GROMACS mdrun performance](https://manual.gromacs.org/current/user-guide/mdrun-performance.html),
[domain decomposition](https://manual.gromacs.org/current/reference-manual/algorithms/parallelization-domain-decomp.html);
[LAMMPS communication](https://docs.lammps.org/Developer_par_comm.html),
[partitioning](https://docs.lammps.org/Developer_par_part.html).

### Suggested choice: option B

**Why:** it meets the acceptance test with the least new code, and it is
what page 2 suggests: every atom held on every rank
([D2.13](02-data-structures.md#d213-atom-indices-when-the-atoms-are-divided-among-ranks)),
and the CPU MM kernels working on the packed, sorted workspace from the first
version. Domain decomposition later changes what the workspace is filled
from, what the atom arrays hold (owned atoms plus ghosts), and the
communication (ghost coordinates and forces instead of a sum), not the
kernels. D3.6 lists what that later step must decide. D2.13 explains why the
CPU path, whose QM/MM and ML runs are dominated by the QM or ML step, keeps
every atom on every rank by default.

## D3.6 Domain decomposition, in outline

No options: domain decomposition is built after phase 1. This section lists
the decisions it will need, with a leaning for each, so that phase 1 does
nothing that blocks them. Page 2 lists the runs for which it would pay off
([D2.13, when dividing the atoms in space would still pay off](02-data-structures.md#when-dividing-the-atoms-in-space-would-still-pay-off)):
pure MM on CPU-only clusters at large scale, CPU QM/MM with multiple time
steps, ML potentials about as cheap as the MM part, and systems too large
for every rank to hold every atom.

Under domain decomposition each rank of the MM task owns the atoms in its
region of the box. It also holds **ghost** copies of the atoms near its
boundary, which its neighbors own, and computes the terms assigned to it.
Ghost forces go back to the owners. Atoms move between ranks as they diffuse.

```mermaid
flowchart LR
    A["owned atoms:<br/>coordinates"] --> B["send ghost coordinates<br/>to the neighbors"]
    B --> C["kernels on the workspace<br/>and the local term lists"]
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
| When send lists are rebuilt | every step; cached, and rebuilt together with every re-sort of the local atoms | cached, rebuilt with the re-sort | The example caches its send lists and then re-sorts the atoms, so it sends the wrong atoms. [D2.13](02-data-structures.md#d213-atom-indices-when-the-atoms-are-divided-among-ranks): anything indexed by local position is rebuilt with the local order. |
| Which rank computes a term or a pair that spans ranks | the owner of a chosen atom (the first); the [midpoint method](METHODS.md#midpoint-method); a half-shell of neighbor bricks | the owner of the first atom for bonded terms; the midpoint method or the owner rule for pairs, chosen with the neighbor-list page | Whatever the rule, each term is computed exactly once, and every rank reaches the same answer from the same data. The example combines a half-shell with a coordinate tie-breaker applied in each rank's own frame, so the two can disagree and some pairs are probably computed on neither rank. |
| Load balance | equal bricks; boundaries that move with the load | equal bricks first | Solvated systems are nearly uniform. Moving boundaries come when a measurement shows the need. |
| PME across ranks | (the PME page, [page 7](07-pme-long-range.md)) | — | The example sums the whole grid on every rank, which does not scale; the PME page treats the distributed grid and FFT. |
| Constraints across ranks | (the integrators page, [page 8](08-integrators-constraints-extra-points.md)) | — | A SHAKE group whose atoms sit on two ranks needs a rule, like the bonded terms. |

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
- the shared data uses global atom ids (D2.13);
- the CPU MM kernels work on a packed workspace and local term lists, never
  on the state's arrays directly ([D3.5](#d35-dividing-one-systems-mm-work-among-the-ranks-of-its-task));
- `AtomArrays` stores the owned atoms first, then ghosts, with a count of the
  owned ones (`n_owned`); in phase 1 every atom is owned and the ghost part
  is empty;
- the force array covers every held atom, ghosts included;
- the terms a rank computes are selected in one place per kernel path:
  `MmWorkspace::rebuild` for the CPU MM kernels, `rebuild_local_terms` for
  the reference kernel;
- the workspace's sort is deterministic, so the order in which forces are
  added does not depend on timing.

### How other MD packages do it

- **GROMACS** assigns the communication and the forces by zones, using "the
  eighth shell method", which needs less communication than the half-shell
  method most other packages use. When bonded interactions reach further
  than the nonbonded cutoff, it sends only the atom groups that are
  connected by bonded interactions. Its dynamic load balancing turns on
  when the imbalance costs 2% or more, and resizes the domains in inverse
  proportion to the time each rank measured.
- **LAMMPS** sends the coordinates of owned atoms to their ghost copies
  ("forward" communication) and sums the forces on ghosts back to the
  owners ("reverse" communication). The ghost exchange runs in stages, first
  along x, then along y (three stages in 3d), and each stage forwards the
  ghosts received in the earlier ones; when the cutoff reaches beyond a
  neighbor's subdomain, several exchanges run in the same direction. Atoms
  migrate to new owners on the steps when neighbor lists are rebuilt.
  Subdomains are a regular grid of bricks or a tiled partition.
- **pmemd** (default MPI code): ownership by ranges of grid cells, lists of
  the atoms to send to each rank (`get_send_atm_lst`), and a load balancer
  that moves work between ranks during the run
  (`src/pmemd/src/parallel.F90`, `loadbal.F90`); its `midpoint = 1` path
  uses a grid of subdomains with ghost cells (`processor.F90`).

The contrast with the leanings: LAMMPS's staged exchange is the leaning for
the ghosts. GROMACS's eighth-shell assignment is another rule for terms that
span ranks, to weigh against the owner rule and the midpoint method. GROMACS
and pmemd balance the load during the run; the leaning starts with equal
bricks and adds moving boundaries only when a measurement shows the need.

Sources: [GROMACS domain decomposition](https://manual.gromacs.org/current/reference-manual/algorithms/parallelization-domain-decomp.html);
[LAMMPS communication](https://docs.lammps.org/Developer_par_comm.html),
[partitioning](https://docs.lammps.org/Developer_par_part.html).

## D3.7 Work shared by an MM → QM/MM pair

**The decision:** when two energies of the same coordinates share most of
their work, as U₀ and U₁ of an MM → QM/MM change do, which ranks compute them,
and how is the shared work divided?

In an MM → QM/MM change the energy is U(λ) = (1 − λ) U₀ + λ U₁, where U₀ is
the MM energy and U₁ the QM/MM energy. With a linear schedule, U₀ and U₁ from
one evaluation give U at every λ, and dU/dλ = U₁ − U₀, at no extra cost. Most
of the work is the same in both: the solvent, the Lennard-Jones pairs, the MM
terms outside the region.
[D2.5](02-data-structures.md#d25-where-the-parameters-actually-used-live)
(where the parameters actually used live) suggests where the data lives (one
topology, the terms the QM region replaces in their own block, two charge
sets) and shows that the shared block and the Lennard-Jones pairs are
computed once and count for both.

How U₁'s MM part is formed is page 2's question, with two answers. **Remove**
([D2.5](02-data-structures.md#d25-where-the-parameters-actually-used-live)
option C, its current suggestion): U₁'s MM part leaves out the terms the QM
region replaces and sees a second charge set with the region's charges
zeroed. **Subtract** ([D2.5 option D](02-data-structures.md#option-d-subtract-instead-of-remove)):
U₁ = U₀ − U_removed + U_QM, where U_removed is the MM energy of exactly the
replaced terms. This section asks which ranks compute which part.

The operator pointed out (2026-12-04) that two systems could also compute
the shared terms once: they only have to agree on how to divide them between
themselves, and a parallel neighbor-list build by spatial decomposition
could make the lists for both systems at once, in tandem. That gives
options A and B. The operator's proposal of 2026-12-07, the subtractive
form placed on the ranks, is option C.

### Option A: one system on one group; U₀ and U₁ from one pass

The group has an MM task and a QM task (or one task that runs both, [D3.3](#d33-tasks-that-share-ranks)).
The MM force provider computes the shared block once, plus the terms that
differ between U₀ and U₁; the QM plugin computes the QM part of U₁. U₀ and
U₁ come out as force provider energies of one evaluation
([D2.11](02-data-structures.md#d211-what-an-evaluation-produces-and-two-evaluation-slots)).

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
- One neighbor list, built once, serves both energies: this is the list built
  in tandem, with no messages between groups.
- The dynamics of a λ window runs on U(λ), so both energies' forces are needed
  on the same coordinates every step anyway.

**Limitations**
- One group's layout must suit both energies; tasks ([D3.2](#d32-dividing-a-groups-ranks-among-tasks)) size the MM
  and QM parts separately, so in practice this is rarely a limit.

**Performance**
- With disjoint tasks, a step takes max(MM, QM); the shared terms are computed
  once.

### Option B: two systems in two groups that divide the shared work

Each group holds one system: one for U₀, one for U₁. They divide the shared
terms (for example, each builds half of the neighbor list, by space) and
exchange their partial results every step. Each group adds its own terms.

```cpp
GroupPlan g0{ .name = "end-state-0", .size = 8,  .systems = {0} };   // U₀: MM
GroupPlan g1{ .name = "end-state-1", .size = 64, .systems = {1} };   // U₁: QM/MM
// Every step, between the two leaders: the partial shared terms and the forces,
// about 3n numbers each way; the two copies of the coordinates must stay identical.
exchange_forces(partner, eval.force, leaders);
```

**Benefits**
- Each group is sized for its own Hamiltonian.
- It matches the groupfile picture users know: one line per end state.

**Limitations**
- In a λ window there is one trajectory, moving on U(λ). Both groups need the
  forces of both energies on the same coordinates every step, so the two
  "systems" must exchange forces on all atoms and keep identical coordinates:
  they are really one system split over two groups.
- Groups otherwise talk only for exchanges ([D3.10](#d310-exchanges-between-groups)); this adds messages
  between groups every step.

**Performance**
- The shared work is divided, but every step adds a message of about 3n
  doubles between the groups, and a step costs the slower group plus that
  exchange.

### Option C: the MM task computes U₀ as plain MM; the replaced terms are subtracted; the QM task adds its part

The operator's proposal (2026-12-07). The MM force provider runs on the MM
task's communicator exactly as in a plain MM run, with the charges and terms
as read: that is U₀ and its forces. A small second MM force provider computes
only the terms the QM region replaces, U_removed: the bonded terms inside the
region, the pairs inside it, and the electrostatics of the region's MM
charges with everything else. The QM plugin computes the QM self-energy of
the region and its interaction with the MM environment, U_QM. Then

U₁ = U₀ − U_removed + U_QM, so U(λ) = (1 − λ) U₀ + λ U₁ = U₀ + λ (U_QM − U_removed)

and dU/dλ = U_QM − U_removed. This is page 2's
[D2.5 option D](02-data-structures.md#option-d-subtract-instead-of-remove) (subtract
instead of remove), placed on the ranks.

```cpp
// One Hamiltonian, weights from page 2 (Weight: w = c, c·(1 − λ) or c·λ):
h.force_providers = {
    {mm_kernels(),      all, Weight::constant(+1)},     // U₀: plain MM, every λ, on task "mm"
    {mm_kernels(),      L,   Weight::linear(lam, -1)},  // − λ U_removed: the replaced terms only
    {qm_plugin("dftb"), L,   Weight::linear(lam, +1)},  // + λ U_QM, on task "qm"
};
GroupPlan g{ .name = "mm-to-qmmm", .size = 72,
             .tasks = { {"mm", 0, 8}, {"qm", 8, 64} },   // the correction runs on either task
             .systems = {0} };
```

**Benefits**
- The MM evaluation is a plain MM evaluation at every λ: the same kernels,
  parameters, pair list and PME charges as a plain MM run, on the MM
  communicator. Nothing QM-specific enters the main MM kernels, which matters
  most for the GPU kernels.
- λ weights only the region's difference, U_QM − U_removed. dU/dλ comes from
  region-sized numbers, not from the difference of two whole-system
  energies.
- The QM-specific MM work is one small, separate force provider. Its energy
  is the MM energy sander's topology edit removes, so it can be tested
  against sander directly.

**Limitations**
- U_removed is not local. The region's MM charges interact with every MM
  atom and its periodic images, so the subtracted electrostatics needs a
  long-range part of its own: a reciprocal sum whose sources are only the
  region's charges (and any boundary charge the link-atom rules move).
- The region's internal terms (its electrostatics and 1-4 terms, which are
  large) are computed in U₀ and subtracted again, so their rounding stays in
  U₁'s forces. Option A never computes them.
- It needs page 2's D2.5 option D, which page 2 does not currently suggest.

**Performance**
- The MM task does one plain MM evaluation, at the cost of plain MM.
- The correction is the region's bonded terms and pairs (a few hundred atoms'
  worth) plus one reciprocal pass. Its sources are only the region's
  charges, but the FFT and the force gather cover the whole grid and every
  atom, so that pass costs about as much as a PME reciprocal pass. Option A's
  second charge set costs the same in a λ window, so the two options cost
  about the same there.
- The energy of the correction needs no extra pass. With the potential φ
  that page 2's force records carry
  ([D2.2](02-data-structures.md#d22-coordinates-velocities-and-forces)), the
  removed electrostatic energy is Σ_{a∈L} q_a φ_a − ½ Σ_{a,b∈L} q_a q_b G_ab:
  the region's φ values, minus a sum over the region's own pairs (G is the
  pair function of the MM electrostatics, periodic images included). Only the
  forces on the MM atoms need the extra pass.
- The QM part's own long-range embedding, if it uses an Ewald-type sum of the
  QM charges (as sander's QM/MM Ewald does), has the same sources as the
  correction's reciprocal pass. The two could be one sum over the change in
  the region's charges. That is for the long-range pages (7 and 9) to check.

### How other MD packages do it

- **sander** runs thermodynamic integration (`icfe`) as two groups, one per
  end state: "numgroup must be 2 if icfe is set"
  (`AmberTools/src/sander/mdread2.F90`). Each line of the groupfile names its
  own topology and input, so one group can run MM and the other QM/MM. Every
  step the two group leaders exchange their whole force arrays and energies
  (`mpi_sendrecv` on the leaders' communicator, `runmd.F90`) and mix them
  (`mix_frcti`, `thermo_int.F90`). Every 20 steps one leader's coordinates
  are sent to the other, because "the forces on group 0 may be different by
  roundoff from the forces on group 1. This can lead to divergent
  trajectories" (`runmd.F90`). That is option B, with both of its costs: a
  message of 3n numbers every step, and two copies of one trajectory that
  must be kept together.
- **The operator's unpublished sander** (described in
  [D3.1](#d31-dividing-the-ranks-into-groups)) used groups to form linear
  combinations of Hamiltonians, U = c₁ U₁ + c₂ U₂ + c₃ U₃ + …, one group per
  term. Each group's input sets its coefficient. Every force evaluation,
  each group multiplies its forces, its virial and every energy term by its
  coefficient. Then the sander ranks of all the groups add them with one
  `MPI_Allreduce`. So every group's ranks receive the same combined force
  on all atoms, a sum of 3n numbers over the groups, and the output lists
  each group's energy. The operator used it for
  XPOL-like cluster calculations, where the energy is a combination of
  fragments' energies, and for linear MM → QM/MM changes (two groups, with
  coefficients 1 − λ and λ). That is option B for any number of groups and
  any coefficients, with one sum over all the groups in place of sander's
  exchange between two leaders.
- **pmemd** runs thermodynamic integration in one run on one set of ranks,
  with no second group: one prmtop holds both end states, each atom is
  marked as common or as belonging to the region of end state 1 or 2
  (`ti_region` in `src/pmemd/src/ti.F90`), and the common atoms are
  computed once (page 2,
  [D2.7](02-data-structures.md#d27-end-states-that-differ-in-atoms), end
  states that differ in atoms). That is option A, for MM → MM changes.
- **GROMACS** also describes both end states in one topology: an atom can
  have a B-state type, charge and mass (D2.7). One simulation holds both, as
  in option A.

The contrast: sander's two-group TI is option B, and its source shows the
price: the full force exchange every step and the periodic resynchronization
of the coordinates. The operator's unpublished sander generalized option B
to n groups and any coefficients, with the same price: a sum of 3n numbers over
all the groups every step. pmemd and GROMACS keep both end states in one
simulation, as option A does; option A extends that to an end state that
needs a QM plugin, through tasks.

The same linear combination fits this design without groups (a suggestion,
for discussion). A combination of energies of one set of
coordinates is one Hamiltonian whose force providers carry constant weights
c_i (page 2's `Weight::constant`,
[D2.4](02-data-structures.md#d24-control-variables-what-λ-is)), placed on
tasks in one group. With option C's subtractive form, each term is
U_i = U₀ − U_removed,i + U_QM,i, so

U = Σ c_i U_i = (Σ c_i) U₀ + Σ c_i (U_QM,i − U_removed,i):

the plain MM energy is computed once, with weight Σ c_i, and each term adds
only its region's correction, with weight c_i. In the operator's
unpublished sander each group computed its own copy of the MM energy.

Sources: [GROMACS topology file formats](https://manual.gromacs.org/current/reference-manual/topologies/topology-file-formats.html),
[free-energy implementation](https://manual.gromacs.org/current/reference-manual/special/free-energy-implementation.html).

### Suggested choice: option A

**Why:** U₀ and U₁ are two energies of one system, not two systems, because
one set of coordinates moves on U(λ). Page 2's data already computes the
shared part once, and the neighbor list built in tandem is exactly what
option A gives: one list, built once (by spatial decomposition, once
[D3.6](#d36-domain-decomposition-in-outline) is built), serving both energies. Tasks give each part of the calculation its
own rank count, which is what option B's separate groups were for.

Option C uses option A's layout. The two differ only in how U₁'s MM part is
formed, which page 2's D2.5 decides: with its option C (remove), choose
option A here; with its option D (subtract), choose option C here.

## D3.8 What the QM, ML and other plugin force providers receive

**The decision:** what does a plugin force provider (a QM code, an ML model,
any other plugin) receive through the plugin interface each step, given that
its calculation cannot be divided along the ranks' regions of space?

[D2.13, option D](02-data-structures.md#option-d-every-rank-holds-every-atom-the-mm-kernels-work-on-a-sorted-copy-of-the-ranks-region)
gives the CPU MM kernels a working copy cut along the ranks' regions, the
`MmWorkspace`, and keeps it for the MM kernels only. The Lennard-Jones pairs
between a QM region and its environment, and the bonded terms that cross the
boundary, are MM terms
([D2.5](02-data-structures.md#d25-where-the-parameters-actually-used-live))
and stay there. A plugin's own work does not divide along the regions:
- **A QM region crosses regions.** An active site of 100 atoms spans the
  regions of several ranks, but its SCF couples every atom of the region
  with every other: it is one calculation, whichever region each atom is in.
- **An ML model needs whole molecules or a neighborhood.** A model of one
  ligand needs all of the ligand's atoms at once. A model of each atom's
  surroundings needs every atom within its reach: its cutoff, times the
  number of message-passing layers for a graph network. Neither follows the
  regions' boundaries.
- **The embedding field of a QM region comes from the MM atoms around it.**
  In electrostatic embedding
  ([page 9](09-qm-ml-regions.md#6-one-qm-region-in-electrostatic-embedding-decided))
  the QM code needs the positions and charges of the MM atoms near the
  region, virtual sites included
  ([D2.9](02-data-structures.md#d29-particles-that-qmmm-adds-or-treats-differently)),
  and the long-range part of their potential by one of
  [page 9's routes](09-qm-ml-regions.md#9-long-range-electrostatics-the-supported-routes)
  (surface charges, or the ambient-potential grid). The near charges lie in
  many regions, and the long-range part comes from PME, whose work the MM
  task divides.

Inside the plugin, the work is divided among the ranks of its task by the
plugin's own rules (an SCF by atoms or by matrix blocks, an ML model by
batches); [D3.9](#d39-handing-a-tasks-communicator-to-a-force-provider) says
how the plugin gets the task's communicator. The question here is what the
engine hands it for each **fragment**: one use of a plugin by one system
(page 5's word; on page 2, one `ForceProviderUse`). Page 5's draft began
this question for a QM task with ranks of its own ([page 5, section 4](05-plugins-mpi-and-library-versions.md#4-a-step-with-a-qm-task));
this section takes it up for every plugin, including one that shares the MM
ranks.

### Option A: the whole system, as every rank holds it

The plugin receives the state's full coordinate array (every atom, in
topology order, D2.13), the charges and the box, plus its fragment's
selection as global ids. It picks out its atoms, builds its own embedding
list and neighborhoods, and returns forces on any atom. This is option A of
page 5's draft.

```cpp
// On every rank of the plugin's task: the whole system, in topology order (D2.13).
plugin.evaluate(f.id, s.atoms.xyz, charges, s.box,     // 3n doubles; local index = global id
                eval.force);                           // forces on any atom, added in (+=)
```

**Benefits**
- No copy: every rank of the task already holds the array, and the plugin
  reads it through a pointer and a count (page 5's rule for coordinates).
- The plugin can use any atoms it wants (a whole molecule, a neighborhood of
  any reach) without the engine knowing why.

**Limitations**
- Each plugin repeats what the engine does anyway: picking its atoms, making
  the region whole across the periodic boundary, the embedding list, and the
  link atoms, which the engine places
  ([page 9, link atoms](09-qm-ml-regions.md#7-link-atoms-decided)).
- The plugin and the engine both decide which charges the region sees (page
  2's charge sets), and the two choices can drift apart.
- The interface assumes that a rank holds every atom. Under domain
  decomposition ([D3.6](#d36-domain-decomposition-in-outline)) no rank does,
  so every step would first gather the whole system.

**Performance**
- Free on the CPU path. Under domain decomposition, a gather of 3n doubles
  per step (2.4 MB for 100,000 atoms): small next to an ab initio step, not
  next to a fast ML model.
- A model on a GPU uploads the whole array each step unless it selects its
  atoms first.

### Option B: a request per fragment, built by the engine

For each fragment and evaluation the engine builds a compact request with
what the plugin computes with, in the plugin's own order:
- the plugin's atoms: a QM region, whole molecules, or a neighborhood (the
  atoms within the reach the plugin declares, rebuilt with the neighbor
  list), followed by the link atoms the engine places;
- for electrostatic embedding, the positions and charges of the MM atoms
  near the region, chosen with the neighbor list
  ([page 6](06-neighbor-lists.md)), and the long-range part by page 9's
  route: more point charges (the surface layer) or the ambient-potential
  grid.

The ranks of the plugin's task that are also in the MM task build the
request from the coordinates they hold: every rank holds every atom (D2.13),
so for them it is a copy in memory. A rank that runs only the plugin (ranks
8–127 when MM runs on ranks 0–7, D3.3) does not integrate, so its copy of
the coordinates is not current. It receives the request instead, by a
broadcast from the MM task's rank 0 each step, as the operator's unpublished
sander did (see "How other MD packages do it" in
[D3.3](#d33-tasks-that-share-ranks)). The other way, summing the forces over
the whole group so that every rank integrates, would send 3n numbers to
every rank each step instead of the request. The results come back in the request's layout and are added into the
full-size force array by global id. The one input that comes from divided
work is the long-range potential: PME computes it over the MM task's ranks,
and it is summed over the task
([D3.11](#d311-sums-over-ranks-and-reproducibility)) before the plugin
runs.

```cpp
struct PluginRequest {                              // one per fragment and evaluation; engine-owned
    std::vector<AtomId> atoms;                      // the plugin's atoms: fixed at setup, or rebuilt
                                                    // with the neighbor list for a neighborhood
    std::vector<double> xyz;                        // their coordinates, interleaved, the region made
                                                    // whole across the box; then the link atoms
    std::vector<AtomId> embed;                      // MM atoms near the region (page 6); empty for ML
    std::vector<double> embed_xyz, embed_charge;    // interleaved; one charge each (D2.9: M sites too)
};
struct PluginResult {
    double energy = 0.0;
    std::vector<double> force, embed_force;         // the request's layouts
};

// Every step, on the plugin's ranks that are also in the MM task: copies only (D2.13).
// The plugin's other ranks receive r by a broadcast from the MM task's rank 0.
void fill(PluginRequest& r, const Fragment& f, const State& s, std::span<const double> q) {
    copy_xyz_by_id(s.atoms.xyz, r.atoms, r.xyz);    // local index = global id
    make_whole(r.xyz, s.box);                       // one piece across the periodic boundary
    append_link_atoms(f.links, s.atoms.xyz, r.xyz); // the engine places them (page 9)
    copy_xyz_by_id(s.atoms.xyz, r.embed, r.embed_xyz);
    copy_by_id(q, r.embed, r.embed_charge);         // the charge set the coupling names (D2.5)
}
// After amb_eval (page 5): the link-atom forces go to their QM and MM atoms, then
add_by_id(res.force, r.atoms, eval.force, w);       // += into the full-size array, weighted
add_by_id(res.embed_force, r.embed, eval.force, w);
```

**Benefits**
- One form serves every case: a QM region across several regions, a whole
  molecule and a neighborhood are each a list of global ids, and the ranks'
  regions never appear in the interface.
- The plugin sees atoms and point charges (and, for the composite Ewald
  route, the grid), which every QM package that accepts point charges
  understands. Link atoms, periodic images, virtual sites and the boundary
  charges are handled once, by the engine, as page 5's draft also suggests.
- The interface does not change under domain decomposition. Only the filling
  does: the request's atoms are gathered from their owners, just as the
  workspace then fills from owned atoms and ghosts (D3.6).
- The request documents the embedding: what the QM code computed with can be
  written out and checked.

**Limitations**
- The engine must know what each kind of plugin needs: which atoms, how far
  a neighborhood reaches, whether it takes embedding charges. The capability
  report has to say so (page 5).
- One copy per step on every rank of the task.
- A model with a long reach around a large region makes a large request. For
  an ML potential over most of the system, the request is nearly the whole
  system, which is option C's case.

**Performance**
- The copy is small: a QM region of 100 atoms with 3,000 embedding charges
  is about 100 KB, negligible next to the QM step.
- On the CPU path, a broadcast of the request each step to the plugin's
  ranks outside the MM task, and none when the plugin runs on MM ranks only.
  Under domain decomposition, a gather of the request's atoms, far less than
  option A's 3n doubles.
- A model on a GPU uploads only its own atoms.

### Option C: each rank's piece; the plugin works like an MM kernel

The plugin is called on every rank of its task with its atoms in that rank's
region, plus copies of the atoms around them out to its reach (ghosts), and
computes the energy of the atoms in the region, as the MM kernels do with
the workspace. The halo is as wide as the model's reach: its cutoff times
its number of message-passing layers, plus the neighbor-list skin.

```cpp
// Each rank of the task: the plugin's atoms in this rank's region, then ghosts out to its reach.
const double reach = caps.n_interactions * caps.cutoff + skin;   // e.g. 2 × 7.5 Å + 1 Å
RegionPiece piece = region_piece(f.atoms, my_region, s.atoms, reach);  // own atoms, then ghosts
plugin.evaluate_local(piece.xyz, piece.n_own, piece.force);     // the energy of its own atoms only
piece.add_forces(eval.force);       // ghost forces too (+=); then the sum over the task (D3.11)
```

**Benefits**
- The plugin's work is divided like the MM work, so an ML potential over
  the whole system scales with the ranks. Under domain decomposition it is
  the only option that never collects the plugin's atoms on one rank.
- Each rank's piece is compact in memory, like the workspace.

**Limitations**
- Only for a model whose energy is a sum of local contributions within a
  finite reach. A QM SCF couples the whole region; a model of one molecule,
  or one that balances charges over a molecule, needs the molecule at once;
  the embedding field is not local either. So it cannot be the only form.
- The plugin must tell its own atoms from ghosts and count each energy
  once: the engine's division reaches into the interface.
- The halo grows with each message-passing layer: two layers of 7.5 Å need
  16 Å, wider than the MM cutoff.

**Performance**
- With every atom on every rank it saves nothing over option B: the atoms
  are already there. It pays off under domain decomposition, for ML
  potentials over most of the system, one of the runs for which page 2 says
  dividing the atoms would still pay off
  ([D2.13](02-data-structures.md#when-dividing-the-atoms-in-space-would-still-pay-off)).

### How other MD packages do it

- **sander** keeps every atom on every rank
  ([D3.5](#d35-dividing-one-systems-mm-work-among-the-ranks-of-its-task))
  and builds a compact copy
  for the QM code on every rank, every step. `qm_mm`
  (`AmberTools/src/sander/qm_mm.F90`) calls `qm_fill_qm_xcrd` (or
  `qm_fill_qm_xcrd_periodic` for a periodic box), which loops over all atoms
  of the full coordinate array: it finds the MM atoms within `qmcut` of the
  QM region (`qm_mm_pair_list`) and packs their coordinates and scaled
  charges into `qm_xcrd`, four numbers per atom (x, y, z, charge). The QM
  atoms' coordinates go into `qm_coords`, and `position_link_atoms` adds the
  link atoms. The interfaces to external QM programs receive these arrays
  (`qm2_extern_get_qm_forces` takes `qm_coords`, `nclatoms` and `qm_xcrd`),
  and in a parallel run "only one thread needs to call the EXTERN program"
  (`qm2_extern_module.F90`): the other ranks return zero forces, so the
  forces count once in the sum over ranks. sander's own semiempirical code
  divides its work by QM atoms (`nquant_nlink_istart` to `nquant_nlink_iend`
  in `AmberTools/src/sqm/qm2_get_qm_forces.F90`), reduces the Fock matrix to
  one rank "to do diagonalisation" (`qm2_cpt_fock_and_energy` in
  `qm2_scf.F90`), and broadcasts the density matrix back (`qm2_densmat`).
  With QM Ewald, the potential of the MM atoms at the QM atoms is computed
  divided among the ranks (`qm_ewald_mm_pot`, called from `qm2_energy.F90`)
  and, for DFTB, which runs on one rank only, summed to that rank first
  (`mpi_reduce`). The Ewald forces on all MM atoms are added on every rank,
  because "Parallel division in the Ewald code occurs over K vectors, so all
  threads have part of the forces on every atom" (`qm_mm.F90`). That is
  option B: a request built from replicated data.
- **pmemd** has no QM/MM in the checked source: its input reader sets
  `ifqnt = 0 ! not supported...` and stops if the input asks for it
  (`src/pmemd/src/mdin_ctrl_dat.F90`).
- **GROMACS** divides the atoms among its ranks (D3.5, option C) and gathers
  what its QM and ML interfaces need every step. The QM/MM interface to
  CP2K (`src/gromacs/applied_forces/qmmm/qmmmforceprovider.cpp`) writes the
  coordinates of each rank's local QM and MM atoms into a zeroed array of
  the whole system and sums it over the ranks ("If we are in MPI / DD
  conditions then gather coordinates over nodes"), so every rank gets every
  atom; all ranks then call CP2K, and each adds the forces on its own atoms.
  CP2K places the link atoms itself ("This is done within CP2K by adding a
  hydrogen atom to complete the valence of the QM region", in the QM/MM
  documentation). The neural-network-potential interface
  (`src/gromacs/applied_forces/nnpot/nnpotforceprovider.cpp`) gathers only
  the model's input atoms the same way ("in case of dom dec, distribute
  positions to all ranks"), runs the model on one rank ("for now: only do
  inference on main rank", `torchmodel.cpp`), and sums the forces back over
  the ranks. Under domain decomposition it refuses models that take a pair
  list ("NNPot with pair list input does not support domain decomposition")
  and electrostatic embedding. The QM/MM interface is option A, gathered;
  the network potential is option B, without embedding.
- **LAMMPS:** `fix mdi/qmmm` in its direct mode "passes the coordinates and
  charges of each MM atom to the quantum code", together with the QM atoms,
  and receives forces on both. In its potential mode it passes instead "the
  coordinates of each QM atom and a Coulomb potential for each QM atom",
  computed by LAMMPS from "a Coulombics-only calculation for the entire
  system". The documentation does not say how the atoms are collected from
  the processors. ML potentials run as pair styles on each processor's own
  atoms and ghosts: with the `unified` keyword, `pair_style mliap` can build
  neighbor lists that include the neighbors of ghost atoms ("ghostneigh"),
  and the documentation then recommends a wider ghost cutoff, in its example
  `ninteractions × cutdist + skin` (2 × 7.5 + 1.0). The direct mode is a
  request whose embedding is every MM atom, between options A and B; the
  potential mode is option B with the long-range field computed by the MD
  code; the ML pair styles are option C.

The contrast: sander and GROMACS both give the QM code the whole region in
one piece. GROMACS, which divides its atoms, pays for that with a sum over
a whole-system array every step; sander, with every atom on every rank,
builds its copy with no messages, as option B would. The operator's
unpublished sander, whose QM program used more ranks than its MM, broadcast
the request from the group's rank 0 every step. Only LAMMPS's ML pair
styles divide a plugin's work along the ranks' regions (option C), and only
for models with a finite reach.

Sources: [GROMACS QM/MM](https://manual.gromacs.org/current/reference-manual/special/qmmm.html);
GROMACS source: [QM/MM force provider](https://github.com/gromacs/gromacs/blob/main/src/gromacs/applied_forces/qmmm/qmmmforceprovider.cpp),
[neural network potential force provider](https://github.com/gromacs/gromacs/blob/main/src/gromacs/applied_forces/nnpot/nnpotforceprovider.cpp)
and [its model](https://github.com/gromacs/gromacs/blob/main/src/gromacs/applied_forces/nnpot/torchmodel.cpp);
[LAMMPS fix mdi/qmmm](https://docs.lammps.org/fix_mdi_qmmm.html),
[pair_style mliap](https://docs.lammps.org/pair_mliap.html).

### Suggested choice: option B; option C later, for ML potentials over most of the system

**Why:** it is the one option that serves a QM region across regions, a
whole molecule, a neighborhood and the embedding field alike, because each
is a list of global ids rather than a piece of a rank's region. It fits
page 2's suggestion
([D2.13](02-data-structures.md#d213-atom-indices-when-the-atoms-are-divided-among-ranks)):
with every atom on every rank, the request is a copy in memory on the MM
task's ranks and one broadcast to the plugin's other ranks, and the
`MmWorkspace` stays with the MM kernels. The request also
survives domain decomposition, where only its filling changes. Option C
stays in view, as a capability a plugin declares, for local ML potentials
over most of the system once domain decomposition is built
([D3.6](#d36-domain-decomposition-in-outline)). The request's C form, and
what the capability report declares (the atoms, the reach, the embedding),
are on the energy and plugin page
([page 5](05-plugins-mpi-and-library-versions.md)).

## D3.9 Handing a task's communicator to a force provider

**The decision:** how does an MPI-parallel plugin get its task's
communicator, given that MPI handles are not portable between MPI libraries?

The MM force provider is part of the engine and uses the task's
`Communicator` directly. A plugin is a separately built library with a plain C
interface (the energy and plugin page, [page 5](05-plugins-mpi-and-library-versions.md)),
and it may have been built against a different MPI library than the engine.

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

```cpp
// The engine gives each rank a slice of the plugin's atoms; the plugin needs no MPI.
const Slice s = my_slice(n_atoms, task.rank(), task.size());
plugin.compute(xyz.data() + 3 * s.first, static_cast<int>(s.count),     // C interface
               force.data() + 3 * s.first);
sum_over_ranks(eval.force, task);       // the engine adds the slices together
```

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

```cpp
switch (caps.mpi_mode) {                       // from the plugin's capability report
case MpiMode::Serial:    require_one_rank(task);                               break;
case MpiMode::EngineMpi: plugin.create(MPI_Comm_c2f(task.handle()), options);  break;  // A
case MpiMode::Worker:    worker = WorkerPlugin::launch(worker_command, shm);   break;  // B
}
```

**Benefits**
- Plugins built with the engine's MPI run at full speed, and the others still
  run.

**Limitations**
- Two paths to maintain, and users should know which mode a plugin uses (the
  engine prints it at setup).

**Performance**
- Each plugin runs at the speed of its own mode.

### How other MD packages do it

- **LAMMPS**, when it is itself the library being called, takes its
  communicator from the caller: `lammps_open(argc, argv, MPI_Comm comm,
  ...)` runs LAMMPS on the processes of `comm`, which can be a subset of the
  caller's. `lammps_open_fortran(argc, argv, int f_comm)` takes the
  communicator as a Fortran integer and converts it with `MPI_Comm_f2c()`.
  The documentation adds: "The LAMMPS library uses the MPI library it was
  compiled with." That is option A, Fortran handle included.
- **LAMMPS with a QM code** (`fix mdi/qmmm`, through the MDI library): the
  QM code is either a stand-alone program "launched at the same time as
  LAMMPS", talking to it over MPI or sockets, or "a plugin library, which
  LAMMPS loads"; a plugin instance can run on a sub-communicator of the
  driver's processes. Each step LAMMPS sends the coordinates (and the MM
  charges) and receives the QM energy and forces. That is option D: a
  library on a sub-communicator, or a separate program.
- **sander:** its built-in QM code uses sander's own communicator ([D3.2](#d32-dividing-a-groups-ranks-among-tasks)).
  Most of its interfaces to external QM programs write an input file and
  start the program with `system()` at each evaluation (for example
  `AmberTools/src/sander/qm2_extern_gau_module.F90` and
  `qm2_extern_orc_module.F90`). Its `genmpi` interface instead connects to
  a QM server started separately, through `MPI_Lookup_name` and
  `MPI_Comm_connect` (`qm2_extern_genmpi_module.F90`). Both are forms of
  option B: the QM program runs as its own job.
- **GROMACS** links CP2K into mdrun as a library (libcp2k) for QM/MM. Its
  documentation does not say how CP2K gets its ranks; its source does: in a
  parallel run, GROMACS creates CP2K's force environment on its own
  communicator, passed as a Fortran handle
  (`cp2k_create_force_env_comm(..., MPI_Comm_c2f(mpiComm.comm()))` in
  `src/gromacs/applied_forces/qmmm/qmmmforceprovider.cpp`). It refuses
  more than one thread-MPI rank: "Using GROMACS with CP2K requires the
  GROMACS build to be configured with an MPI library or to use a single
  thread-MPI rank". That is option A, Fortran handle included.

The contrast: LAMMPS shows both halves of option D in one package, the
communicator handed to a library (with a Fortran-integer variant, as in
option A) and a separate program for codes that cannot be linked. GROMACS
hands CP2K its communicator as a Fortran handle, as option A does. sander's
external interfaces are all option B, with a file or an MPI connection in
place of shared memory.

Sources: [LAMMPS library: creating an instance](https://docs.lammps.org/Library_create.html),
[fix mdi/qmmm](https://docs.lammps.org/fix_mdi_qmmm.html),
[MDI howto](https://docs.lammps.org/Howto_mdi.html);
[GROMACS QM/MM](https://manual.gromacs.org/current/reference-manual/special/qmmm.html),
[GROMACS QM/MM force provider source](https://github.com/gromacs/gromacs/blob/main/src/gromacs/applied_forces/qmmm/qmmmforceprovider.cpp).

### Suggested choice: option D, with option A as the normal case

**Why:** plugins built together with the engine, the normal case on a
cluster, get native MPI with no copies. A plugin that cannot share the
engine's MPI still runs, through the worker path the ML libraries need
anyway. The plugin header itself is on the energy and plugin page.

## D3.10 Exchanges between groups

**The decision:** when replicas in different groups exchange, what travels,
and on which communicator?

Replica exchange and λ exchange swap replicas from time to time. When the two
replicas are systems of the same group, the swap happens in memory
([D2.10](02-data-structures.md#d210-several-systems-per-rank-and-replicas)).
When they are in different groups, it takes messages. When to exchange, and
how a swap is accepted, is the ensembles page's question
([page 10](10-thermostats-barostats-ensembles.md)). This section asks what
the messages carry, because that sets what each group must hold
([D3.4](#d34-what-each-rank-receives)) and which communicators exist.

In both options the group leaders (rank 0 of each group) talk on their own
communicator, and each leader broadcasts the result inside its group:

```cpp
Communicator leaders = world.split(group.rank() == 0 ? 0 : MPI_UNDEFINED, world.rank());
```

The acceptance test needs energies: for temperature exchange, each replica's
energy; for λ exchange, each replica's energy at the partner's λ, which a
linear schedule gives from the force provider energies at no cost, and other
cases from a trial evaluation
([D2.11](02-data-structures.md#d211-what-an-evaluation-produces-and-two-evaluation-slots)).

### Option A: the states travel

The two groups swap coordinates, velocities and box: 6n + 9 numbers each way.
Each group keeps its Hamiltonian and control values.

```cpp
if (!leaders.is_null()) {                      // the leaders swap the states
    swap_with(partner, state.atoms.xyz, leaders);
    swap_with(partner, state.atoms.vel, leaders);
    swap_with(partner, state.box.h, leaders);
}
broadcast_state(state, group);                 // then inside each group
rebuild_derived(state);                        // neighbor list, MM workspace (D3.5)
```

**Benefits**
- Each group keeps the Hamiltonian it was given, so D3.4's lists stay
  minimal.
- Each group's output follows one λ or one temperature, without sorting
  afterwards.

**Limitations**
- Everything derived from the coordinates is rebuilt after a swap: the
  neighbor list, the MM workspace, and under domain decomposition the whole
  division of atoms among the group's ranks.

**Performance**
- About 48 MB each way per swap for a million atoms, every few hundred steps,
  plus the rebuild. Acceptable for small systems; costly for large ones.

### Option B: the labels travel

The states stay where they are. What travels is the label that says which
replica a group now runs: its control values, its target temperature, or which
Hamiltonian it uses.

```cpp
struct ExchangeLabel {                          // a few numbers
    std::vector<double> control;                // λ values (D2.4)
    double        temperature = 300.0;          // K; velocities are rescaled by √(T_new / T_old)
    std::uint32_t hamiltonian = 0;              // index into Run::hamiltonians
    std::uint32_t replica = 0;                  // which replica this label belongs to, for the output
    template <class F> void visit_members(F&& f) { f(control); f(temperature); f(hamiltonian); f(replica); }
};

if (!leaders.is_null()) swap_with(partner, label, leaders);   // packed as in page 2
broadcast(label, group.handle(), 0);                           // page 2's two calls
apply(label, system);                                          // set λ, T, or switch the Hamiltonian
```

`visit_members` is a [template](CPP_WORDS.md#template): one function,
written once, that works with any visitor passed to it (page 2's packer and
unpacker, [D2.12](02-data-structures.md#d212-broadcasting-with-mpi)).

**Benefits**
- A few numbers per swap instead of 6n; nothing derived from the coordinates
  is rebuilt (a λ or temperature change leaves the neighbor list and the
  decomposition valid).

**Limitations**
- A group that may switch Hamiltonians must hold every Hamiltonian it may
  receive (D3.4's list), or compile it from its recipe when the label
  arrives (one pass over the term lists).
- Each group's output follows a replica through changing λ or temperature;
  output per λ is sorted out afterwards (the ensembles page treats how).

**Performance**
- Tens of bytes per swap, and a velocity rescale for a temperature swap.

### How other MD packages do it

- **GROMACS** exchanges "the complete state of two replicas"; after an
  exchange the velocities are scaled by (T₁/T₂)^±0.5 and neighbor searching
  is performed. Option A.
- **LAMMPS:** the `temper` command swaps temperatures. Each replica keeps
  its configuration, its dump file is "a continuous trajectory for its
  atoms where the temperature varies over time as swaps take place", and a
  script (`reorder_remd_traj`) sorts the files by temperature afterwards.
  Option B.
- **sander and pmemd** use both. For temperature exchange they swap
  temperatures: "we swap temperatures and not structures due to performance
  considerations" (`temperature_exchange` in `src/pmemd/src/remd_exchg.F90`);
  sander's group leader broadcasts the result inside its group, and "If an
  attempt is accepted, set the target temperature to the new one and
  rescale velocities" (`AmberTools/src/sander/remd.F90`). Option B. For
  Hamiltonian exchange, where each group's Hamiltonian is its own prmtop,
  the group leaders swap coordinates and then broadcast them inside the
  group (`hamiltonian_exchange` in pmemd's `remd_exchg.F90`, `hremd_exchange`
  in sander's `remd.F90`). Option A. In both programs the leaders talk on a
  communicator of their own (sander's `CommMaster` in `multisander.F90`;
  pmemd's `pmemd_master_comm` in `multipmemd.F90`), like `leaders` above.

The contrast: GROMACS moves states, LAMMPS moves temperatures, and sander
and pmemd move temperatures where they can and coordinates where the
Hamiltonian lives in the group. The suggestion below is Amber's rule,
extended: in this design a group can also switch Hamiltonians through a
label, so states need to travel only where a group cannot take over the
other's Hamiltonian.

Sources: [GROMACS replica exchange](https://manual.gromacs.org/current/reference-manual/algorithms/replica-exchange.html),
[mdrun features](https://manual.gromacs.org/current/user-guide/mdrun-features.html);
[LAMMPS temper](https://docs.lammps.org/temper.html).

### Suggested choice: option B, and option A only where B is impossible

**Why:** the labels are what differ between replicas, so they are what should
move. The states are large, and moving them invalidates everything built from
them. Option A remains for groups whose layouts suit only their own
Hamiltonian, for example a QM/MM Hamiltonian that needs a QM task, which a
group without one cannot take over.

## D3.11 Sums over ranks, and reproducibility

**The decision:** when ranks add up partial results (forces, energies, the
virial), in what order, and with what number type?

Floating-point addition is not associative: (a + b) + c and a + (b + c) can
differ in the last bits. In MD such differences grow until two trajectories
part ways after some thousands of steps. Page 1's acceptance test
([D1.2](01-scope-and-roadmap.md#d12-the-first-milestones-acceptance-test),
item 3) asks for two runs of the reference build to give bit-identical
trajectories, and for runs on different numbers of ranks to agree within
tolerance. Under replicated data
([D3.5](#d35-dividing-one-systems-mm-work-among-the-ranks-of-its-task))
there is a second reason: every rank integrates every atom, so the summed
forces must be bit-identical on every rank, or the ranks' copies of the
coordinates drift apart.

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
and Walker, 2013; checked in the source below).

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

### How other MD packages do it

- **pmemd.cuda** accumulates forces in 64-bit integers
  (`PMEForceAccumulator`, a `long long int`), each force scaled by 2⁴⁰
  (`FSCALE`) and each energy by 2³⁰ (`ESCALE`), in both of its precision
  modes: SPFP computes in single precision, DPFP in double, and both convert
  to these integers (`src/pmemd/src/cuda/gputypes.h`). On several GPUs it
  sums the integer accumulators with `MPI_Allreduce` on `MPI_LONG_LONG_INT`
  (`src/pmemd/src/cuda/gpu.cpp`). Option C, with the library's reduction.
- **sander** (CPU) sums the force arrays with a reduce-scatter
  (`fsum` in `AmberTools/src/sander/parallel.F90`). When the rank count is a
  power of two, it uses its own pairwise exchange (`mpi_sendrecv`, halving
  the array at each stage), whose order of additions is fixed by the code;
  otherwise it calls `MPI_Reduce_scatter`. Each rank then integrates only
  its own atoms and the coordinates are gathered (D3.5), so the ranks never
  need identical sums. In TI with two groups, round-off differences between
  the groups' forces are handled by sending one group's coordinates to the
  other every 20 steps (`runmd.F90`; [D3.7](#d37-work-shared-by-an-mm--qmmm-pair)).
- **GROMACS** has a reproducible mode, `mdrun -reprod`, which avoids
  "optimizations that affect binary reproducibility" and "can significantly
  reduce performance"; repeated runs on the same input and hardware are then
  binary identical. Its `mdrun` help adds that a run continued from a
  checkpoint is binary identical to an uninterrupted one "unless you use a
  different number of ranks or dynamic load balancing or the FFT library
  uses optimizations through timing".
- **LAMMPS** says that "in theory" runs on any number of processors give
  identical answers, but that round-off "can cause slight differences and
  eventual divergence", for example through "different ordering of atoms due
  to different domain decompositions"; the statistical properties of the
  runs stay the same.

The contrast: pmemd.cuda is option C, exactly as suggested below for the
GPU backends. sander's power-of-two reduction is a sum in an order its own
code fixes, which is option B's idea. GROMACS offers bit-identical runs as a
slower mode; LAMMPS and GROMACS both accept that the rank count changes the
result, as the acceptance test does.

Sources: [GROMACS mdrun features](https://manual.gromacs.org/current/user-guide/mdrun-features.html),
[gmx mdrun](https://manual.gromacs.org/current/onlinehelp/gmx-mdrun.html);
[LAMMPS common problems](https://docs.lammps.org/Errors_common.html).

### Suggested choice: option B for phase 1; option C in view for the GPU backends

**Why:** option B gives exactly what the acceptance test asks with doubles
everywhere and no change to the kernels. Option C changes the kernels' number
type, which page 1 asks to keep possible ("fixed-point-ready accumulation")
rather than to adopt now. All sums over ranks go through `sum_over_ranks`, so
option C can replace option B in one place.

## Starting assumptions (for discussion)

The suggestions above rest on these assumptions. They were set at the start
of the project, and they are as open to discussion as the options: changing
one changes the suggestions that depend on it.

- **The scale target is multi-node domain decomposition** (MPI across
  nodes). The CPU implementation comes first, with data structures designed
  so that several GPUs or nodes can be added later (operator, 2026-11-30).
  [D3.5](#d35-dividing-one-systems-mm-work-among-the-ranks-of-its-task)
  and [D3.6](#d36-domain-decomposition-in-outline) depend on it: phase 1
  keeps every atom on every rank, and D3.6 outlines domain decomposition so
  that phase 1 blocks none of it.
- **Parallelism starts with MPI** (operator, 2026-12-01); threads inside a
  rank are not part of the first design. Every section works with MPI
  communicators: [D3.1](#d31-dividing-the-ranks-into-groups) to
  [D3.3](#d33-tasks-that-share-ranks) build them, and
  [D3.9](#d39-handing-a-tasks-communicator-to-a-force-provider) hands them
  to plugins.
- **Bit-for-bit reproducibility only for a reference build** (for example
  CPU double precision, or fixed point); fast builds may differ within
  stated tolerances (operator, 2026-11-30; also among
  [page 1's starting assumptions](01-scope-and-roadmap.md#starting-assumptions-for-discussion)).
  [D3.11](#d311-sums-over-ranks-and-reproducibility) depends on it, and so
  does D3.5's deterministic sort.
- **The topology is read once and QM and ML regions are fixed at setup**
  ([page 2's starting assumptions](02-data-structures.md#starting-assumptions-for-discussion)).
  [D3.4](#d34-what-each-rank-receives) depends on it: the input objects are
  sent once, at setup. So does
  [D3.8](#d38-what-the-qm-ml-and-other-plugin-force-providers-receive): a
  QM region's or a molecule's list of atoms is made once, at setup. So do
  the labels of
  [D3.10](#d310-exchanges-between-groups): a group can switch to another
  Hamiltonian because every Hamiltonian is built at setup and never changes.

## Tentative design

The suggested choices of D3.1–D3.11, added up. The design is this
combination of options; a different option in any row changes the parts of
the listing that cite its section.

| Decision | Question | Suggested option |
|---|---|---|
| [D3.1](#d31-dividing-the-ranks-into-groups) | Dividing the ranks into groups | D: a weight per group in the input file, or an exact size (A); E perhaps later, as a helper that suggests weights |
| [D3.2](#d32-dividing-a-groups-ranks-among-tasks) | Dividing a group's ranks among tasks | B: tasks with virtual rank ranges inside the group |
| [D3.3](#d33-tasks-that-share-ranks) | Tasks that share ranks | B: tasks may overlap, and shared ranks run them in input order; disjoint tasks as the converter's default; MM and QM may share one task and one communicator |
| [D3.4](#d34-what-each-rank-receives) | What each rank receives | B: rank 0 reads; each group receives what its systems use |
| [D3.5](#d35-dividing-one-systems-mm-work-among-the-ranks-of-its-task) | Dividing one system's MM work | B: replicated data; each rank computes the MM work of its region in page 2's `MmWorkspace` |
| [D3.6](#d36-domain-decomposition-in-outline) | Domain decomposition, in outline | an outline, no options: the decisions it will need, with leanings |
| [D3.7](#d37-work-shared-by-an-mm--qmmm-pair) | Work shared by an MM → QM/MM pair | A: one system on one group; U₀ and U₁ from one pass (C, the same layout, if D2.5 takes option D) |
| [D3.8](#d38-what-the-qm-ml-and-other-plugin-force-providers-receive) | What the QM, ML and other plugin force providers receive | B: a request per fragment, built by the engine from the atoms every rank holds (C later, as a capability, for ML potentials over most of the system) |
| [D3.9](#d39-handing-a-tasks-communicator-to-a-force-provider) | Handing a task's communicator to a force provider | D: A or B, declared by the plugin, with A (the Fortran handle) as the normal case |
| [D3.10](#d310-exchanges-between-groups) | Exchanges between groups | B: the labels travel; A only where B is impossible |
| [D3.11](#d311-sums-over-ranks-and-reproducibility) | Sums over ranks, and reproducibility | B: sums in a fixed order for phase 1; C (fixed point) in view for the GPU backends |

For example, option A in D3.2 would remove `TaskPlan` and the task
communicators below: every force provider would run on all of its group's
ranks. Option A in D3.10 would make exchanges carry states:
`GroupPlan::extra_hamiltonians` and `ExchangeLabel` would go, and every
accepted swap would rebuild the neighbor list and the MM workspace. Option A
in D3.8 would remove `PluginRequest`: each plugin would receive the whole
coordinate array and pick out its own atoms and embedding charges.

This is the design the later pages adopt; when one of them needs a change
here, it changes this section too. It is proposed code: members, types and
ownership are meant; function bodies are left out except where they state a
rule. It completes page 2's `Group` and `Run`, and uses page 2's types
(`AtomId`, `System`, `State`, `AtomArrays`, `Evaluation`, `MmWorkspace`,
`LocalTerms`, `MmParameters`, `Hamiltonian`, `ForceProviderUse`, `Packer`,
`broadcast`) as defined there.

```mermaid
flowchart TB
    W["the job (MPI_COMM_WORLD)"] -->|"split by group (D3.1)"| G["this rank's group:<br/>Communicator, systems"]
    W -->|"rank 0 of each group (D3.10)"| L["leaders: Communicator"]
    G -->|"one split per task (D3.2, D3.3)"| T["tasks: one Communicator each,<br/>null where this rank is not a member"]
    T --> MM["task 'mm': every atom on every rank;<br/>MmWorkspace per region (D3.5);<br/>sum_over_ranks (D3.11)"]
    T --> QM["task 'qm' (or the same task as 'mm'):<br/>the plugin gets the communicator as a<br/>Fortran handle, or runs as a worker (D3.9)"]
    MM -.->|"every atom on every rank:<br/>a request per fragment (D3.8)"| QM
    R0["rank 0 reads the inputs"] -->|"plan: everyone;<br/>objects: per group (D3.4)"| G
    L -.->|"labels (D3.10)"| G
```

### The plan: plain data, read by rank 0 and sent to every rank first (D3.1–D3.4, D3.10)

```cpp
struct TaskPlan {
    std::string name;                     // matches ForceProviderUse::task: "mm", "qm", ... (D3.2)
    int first = 0, count = 1;             // virtual ranks of the group (D3.2); tasks may overlap (D3.3)
    bool contains(int group_rank) const { return group_rank >= first && group_rank < first + count; }
    template <class F> void visit_members(F&& f) { f(name); f(first); f(count); }   // D2.12
};

struct GroupPlan {
    std::string name;
    int size = 0;                                   // ranks (D3.1), when given exactly (option A); the sizes add up
                                                    // to the job's rank count
    double weight = 0;                              // or a share of the ranks (D3.1, option D), scaled at start-up
    std::vector<TaskPlan> tasks;                    // input order = the order shared ranks run them (D3.3);
                                                    // one task over all ranks when the input names none
    std::vector<std::uint32_t> systems;             // indices into RunPlan::systems (D2.10)
    std::vector<std::uint32_t> extra_hamiltonians;  // what its exchanges may bring (D3.4, D3.10)
    template <class F> void visit_members(F&& f) { f(name); f(size); f(weight); f(tasks); f(systems); f(extra_hamiltonians); }
};

struct SystemPlan {
    std::uint32_t topology = 0, hamiltonian = 0;    // indices into Run::topologies, Run::hamiltonians (D3.4)
    template <class F> void visit_members(F&& f) { f(topology); f(hamiltonian); }
};   // where the starting state comes from: the inputs page

struct RunPlan {
    std::vector<GroupPlan>  groups;                 // D3.1
    std::vector<SystemPlan> systems;                // D3.4
    ExchangePlan            exchanges;              // which groups exchange, and how often: the ensembles page (D3.10)
    template <class F> void visit_members(F&& f) { f(groups); f(systems); f(exchanges); }
};
```

### Communicators (D3.1–D3.3, D3.10)

```cpp
class Communicator {                                // owns one MPI communicator; move-only (RAII) (D3.1)
public:
    Communicator() = default;                       // null
    static Communicator world();                    // MPI_COMM_WORLD, not owned: never freed
    Communicator split(int color, int key) const;   // MPI_UNDEFINED gives a null communicator (D3.2, D3.3)
    int      rank() const;
    int      size() const;
    bool     is_null() const;                       // this rank is not a member (D3.3, D3.10)
    MPI_Comm handle() const;                        // for MPI calls only: the C interface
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

### Groups and the run: page 2's structures, completed (D3.1–D3.5, D3.10)

```cpp
struct Group {                                      // page 2 (D2.10), completed here
    std::string name;
    std::size_t index = 0;                          // which RunPlan::groups entry (D3.1)
    std::vector<System> systems;                    // stepped in turn on all the group's ranks (D2.10, D3.1)
    Communicator comm;                              // all the group's ranks (D3.1)
    std::vector<Communicator> tasks;                // one per GroupPlan::tasks, in input order;
                                                    // null where this rank is not a member (D3.2, D3.3)
};

struct Run {                                        // page 2's Run, as each rank holds it
    RunPlan plan;                                   // on every rank (D3.4)
    std::vector<std::shared_ptr<const Topology>>    topologies;    // only those this rank's group uses;
    std::vector<std::shared_ptr<const Hamiltonian>> hamiltonians;  // null elsewhere (D3.4)
    Group        group;                             // a rank belongs to exactly one group (D3.1)
    Communicator leaders;                           // rank 0 of every group; null elsewhere (D3.10)
};

const Communicator& task_comm(const Group& g, const GroupPlan& gp, const ForceProviderUse& u);
    // finds u.task among gp.tasks (D3.2); a name that matches no task stops the run at setup
```

### Setup, in order (D3.1–D3.5)

```cpp
Run setup(const Communicator& world, const std::string& input) {
    Run run;
    if (world.rank() == 0) run.plan = read_run_plan(input);       // the inputs page
    broadcast(run.plan, world.handle(), 0);                       // D2.12
    resolve_group_sizes(run.plan, world.size());                  // D3.1: weights scaled, the sizes add up
    run.group.index = group_of(run.plan, world.rank());
    run.group.comm  = world.split(static_cast<int>(run.group.index), world.rank());
    for (const TaskPlan& t : run.plan.groups[run.group.index].tasks)   // D3.2, D3.3
        run.group.tasks.push_back(run.group.comm.split(
            t.contains(run.group.comm.rank()) ? 0 : MPI_UNDEFINED, run.group.comm.rank()));
    run.leaders = world.split(run.group.comm.rank() == 0 ? 0 : MPI_UNDEFINED, world.rank());
    receive_group_objects(run, world);       // D3.4: rank 0 → leaders → group; shared objects once
    create_force_providers(run);             // only on each force provider's task; checked collectively (D3.4)
    for (System& s : run.group.systems)
        rebuild_local(s, run);               // atom arrays (every atom held), local terms,
                                             // the MM workspace of this rank's region (D3.5)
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

### Dividing the MM work and summing over ranks (D3.5, D3.6, D3.11)

```cpp
void mm_forces(MmWorkspace& ws, const State& s, const Communicator& task, Evaluation& eval);
    // D3.5, every step on every rank of the MM task: ws.gather(s.atoms.xyz), the kernels on
    // this rank's region, ws.scatter_forces(eval.force), then sum_over_ranks(eval.force, task).
    // The workspace is the CPU MM force provider's, one per system (page 2, D2.13 option D);
    // MmWorkspace::rebuild, with the neighbor list, chooses the region and its terms.

void rebuild_local_terms(const MmParameters& mm, const AtomArrays& atoms, const GlobalToLocal& map,
                         const Communicator& task, LocalTerms& out);
    // D2.13, given this rank's place in the task; the reference kernel's share (D3.5).
    // Phase 1 (every atom held): an even slice of each term block.
    // Domain decomposition: the terms this rank owns, by the rule of D3.6.

void   sum_over_ranks(std::span<double> v, const Communicator& c);   // fixed order, the same bits on every rank
double sum_over_ranks(double x, const Communicator& c);              // gather, then add in rank order
    // every sum over ranks goes through these two (D3.11); fixed point can replace them later
```

### Plugins and exchanges (D3.4, D3.8–D3.10)

```cpp
struct PluginRequest {                              // one per fragment and evaluation; engine-owned (D3.8)
    std::vector<AtomId> atoms;                      // a QM region, whole molecules, or a neighborhood:
                                                    // global ids, fixed at setup or rebuilt with the neighbor list
    std::vector<double> xyz;                        // interleaved, made whole across the box; then the link atoms
    std::vector<AtomId> embed;                      // MM atoms near the region (page 6); empty without embedding
    std::vector<double> embed_xyz, embed_charge;    // interleaved; one charge each, virtual sites included
};
struct PluginResult {
    double energy = 0.0;
    std::vector<double> force, embed_force;         // the request's layouts
};

void fill_request(PluginRequest& r, const ForceProviderUse& u, const Hamiltonian& h, const State& s);
    // u.particles: the atoms; h.couplings: the link atoms and which charges embed (page 2).
    // D3.8, every step on every rank of the plugin's task: copies by global id, no messages,
    // because every rank holds every atom (D2.13); the long-range embedding potential is
    // summed over the MM task first (D3.11). The MmWorkspace is never handed to a plugin.
void add_result(const PluginResult& res, const PluginRequest& r, double weight, Evaluation& eval);
    // += into the full-size force array by global id; link-atom forces to their QM and MM atoms.
    // The result must count once in the sum over ranks (D3.11): added on one rank of the task,
    // or in parts that add up, as sander does (D3.8); which one is the plugin page's question.

enum class MpiMode : std::uint8_t {                 // declared by the plugin (D3.9)
    Serial,                                         // its task must have one rank
    EngineMpi,                                      // takes the task's communicator as a Fortran handle (option A)
    Worker                                          // its own MPI: a separate job, shared memory (option B)
};

struct ExchangeLabel {                              // what travels between groups (D3.10)
    std::vector<double> control;                    // λ values (D2.4)
    double        temperature = 300.0;              // K
    std::uint32_t hamiltonian = 0;                  // index into Run::hamiltonians (D3.4)
    std::uint32_t replica = 0;                      // for the output
    template <class F> void visit_members(F&& f) { f(control); f(temperature); f(hamiltonian); f(replica); }
};

void swap_labels(Run& run, std::size_t partner_group, ExchangeLabel& label);
    // D3.10: leaders swap on run.leaders, then broadcast inside the group;
    // when and whether: the ensembles page
```

### Each use case on this design

The rows of page 1's use-case table, "Parallel" column, and what each one
uses:

| Use case | Uses |
|----------|------|
| Plain MM | one group, one task over all its ranks; every atom on every rank, one region per rank in the `MmWorkspace` (D3.5); domain decomposition later (D3.6) |
| Several systems per rank | `Group::systems`, stepped in turn on all the group's ranks |
| Alchemical change of atoms (TI, FEP, MBAR) | one group per λ window, or several windows in one group; λ exchange as labels (D3.10) |
| Parameter-interpolated TI (PITI) | the parameter view is derived on each rank from the broadcast path ([D2.12](02-data-structures.md#d212-broadcasting-with-mpi)); nothing new here |
| Replica exchange, nonequilibrium switching | `Run::leaders`; `ExchangeLabel`; swaps inside a group in memory |
| QM/MM | the QM plugin on the group's one task, sharing its ranks and communicator with the MM force provider, or a `TaskPlan` "qm" over all or part of the ranks (D3.2, D3.3); a `PluginRequest` with its atoms and embedding charges (D3.8); the plugin's communicator by its `MpiMode` (D3.9) |
| MM → QM/MM | one group, with tasks "mm" and "qm" or one task for both; U₀ and U₁ from one pass (D3.7) |
| ML/MM, pure ML | as QM/MM, with an ML plugin (a `TaskPlan` "ml" when it needs other ranks); its request holds whole molecules or a neighborhood (D3.8); `MpiMode::Worker` when its MPI or libraries differ |
| Several QM regions, ONIOM | one QM plugin per region, each on a task; overlapping tasks run in input order (D3.3) |

### What the later pages fill in

- **The inputs page ([page 4](04-files-input-python.md)):** the input
  syntax for groups, tasks and virtual ranks; where each system's starting
  state comes from; what the groupfile converter writes (D3.3).
- **The energy and plugin page ([page 5](05-plugins-mpi-and-library-versions.md)):**
  the plugin header, the capability report that declares `MpiMode` and what
  a plugin's request must hold (its atoms, its reach, embedding charges), the
  request's C form (D3.8), and what crosses between the MM and QM tasks each
  step.
- **The neighbor-list page ([page 6](06-neighbor-lists.md)):** the pair list
  in the workspace's slots, with image shifts, and how the regions of D3.5
  are balanced by their pair counts; the embedding list and the
  neighborhoods that fill a plugin's request (D3.8).
- **The PME page ([page 7](07-pme-long-range.md)):** the reciprocal part
  across ranks: the distributed grid and FFT.
- **The integrators page ([page 8](08-integrators-constraints-extra-points.md)):**
  constraints whose atoms sit on two ranks, once domain decomposition is
  built.
- **The QM and ML regions page ([page 9](09-qm-ml-regions.md)):** the step
  schedule of the QM tasks; how each long-range route fills the request
  (D3.8).
- **The ensembles page ([page 10](10-thermostats-barostats-ensembles.md)):**
  `ExchangePlan`, when exchanges happen, how they are accepted, and how the
  output follows the replicas.

## What else it affects

- [Page 1](01-scope-and-roadmap.md): the use-case table's "Parallel" column
  is answered by the tentative design above; the acceptance test's item 3
  ([D1.2](01-scope-and-roadmap.md#d12-the-first-milestones-acceptance-test))
  is met by [D3.5](#d35-dividing-one-systems-mm-work-among-the-ranks-of-its-task) and [D3.11](#d311-sums-over-ranks-and-reproducibility).
- [Page 2](02-data-structures.md): its `Run` holds only the objects this
  rank's group uses, and one `Group` ([D3.4](#d34-what-each-rank-receives)); its `Group` gains the
  communicators listed above; `ForceProviderUse::task` is resolved by
  `task_comm`; its `MmWorkspace` is what each rank of the MM task fills in
  phase 1 (D3.5). Page 2's tentative design matches.
- [Page 5](05-plugins-mpi-and-library-versions.md): its sections 3, 7 and 8
  are now [D3.4](#d34-what-each-rank-receives), [D3.3](#d33-tasks-that-share-ranks) and [D3.9](#d39-handing-a-tasks-communicator-to-a-force-provider) of this page, and will be removed from page 5
  when it is rewritten. Its section 4 (a step with a QM task) asks part of
  [D3.8](#d38-what-the-qm-ml-and-other-plugin-force-providers-receive)'s
  question, for a QM task with ranks of its own, and suggests the same
  request; the two are to be brought together when page 5 is rewritten.
- [Old page 4](earlier/old-04-input-file-format.md): its sections 7 and 8 are
  now [D3.1](#d31-dividing-the-ranks-into-groups) and [D3.2](#d32-dividing-a-groups-ranks-among-tasks) of this page.
- [Page 6, neighbor lists](06-neighbor-lists.md): the CPU MM kernels' pair
  list is built in the workspace's slots, one region per rank; the embedding
  list and neighborhoods of plugin requests (D3.8) use global ids.
- [Page 9, QM and ML regions](09-qm-ml-regions.md): QM and ML regions reach
  their plugins as requests (D3.8), not as pieces of the ranks' regions.
- [Page 7, PME](07-pme-long-range.md): the reciprocal part needs its own
  division among the ranks, then a distributed FFT.
