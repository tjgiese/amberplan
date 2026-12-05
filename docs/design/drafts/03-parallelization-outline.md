# Outline: the new page 3, "Parallelization" (development step 1)

> Outline for review, 2026-12-05; [page 3](../03-parallelization.md) was
> written from it the same day. Headings with one or two lines each. The
> page is written from this outline once it is agreed. The source of each
> section is in brackets; **new** marks material that is on no page yet.
>
> Operator, 2026-12-05: sections 9 and 10 stay on this page ("keep both on
> page 3").

## Note block (top of the page)

- Draft status and date.
- **Decided:**
  - from page 1: multi-node domain decomposition (MPI across nodes) is the
    scale target; the CPU version comes first, with GPUs and more nodes added
    later (operator, 2026-11-30);
  - parallelism starts with MPI: "We will use MPI to start with" (operator,
    2026-12-01).
- The list of sections, then the C++ words used on the page
  ([CPP_WORDS.md](../CPP_WORDS.md)). Likely new entries there: **move-only
  type** (a `Communicator` can be handed on but not copied) and **RAII** (an
  object that frees its resource, here an MPI communicator, when it goes
  away).

## Adopted from earlier pages

- **Page 1:** the phase order; the acceptance test, whose item 3 asks that
  the same run on different numbers of ranks agree within tolerance (so phase
  1 already runs one system on several ranks); the use-case table's
  "Parallel" column, which this page's tentative design must serve.
- **Page 2's tentative design:**
  - a run holds groups, and a group holds several systems (section 10);
  - topology and Hamiltonian shared and read-only, one state per system;
  - what is broadcast and what each rank builds, and how (section 12);
  - global atom ids in the shared data, local indices and local term lists
    derived on each rank, the identity mapping first (section 13);
  - `ForceProviderUse::task` names the task that runs a force provider; its
    meaning is defined here.

## Introduction

- What step 1 needs from parallelization: the process layout the data
  structures commit to (which ranks hold which systems, which ranks run which
  force provider, which communicators exist, where domain decomposition plugs
  in later), so that no later step retrofits it.
- Diagram: the layers of a run, top to bottom:
  1. the job (all ranks);
  2. **groups**, each with its own ranks and one or more systems;
  3. **tasks** inside a group, each with its own ranks, running some of the
     force providers (MM on a few ranks, QM on many);
  4. inside the MM task, the division of one system's work among its ranks
     (replicated data first, domain decomposition later);
  5. a communicator of the group leaders, for exchanges between groups.
- A short table: what talks to what, and how often (every step inside a task;
  every step between tasks of a group; every few hundred steps between
  groups; once at setup for the broadcast).
- My addition: threads inside a rank are left out of the first design (MPI
  first, as decided). The data structures keep room for them: no global
  mutable state, forces accumulated per evaluation.

## Sections (the considerations), in order

1. **Dividing the ranks into groups.** [old page 4 §7]
   - Options: A equal groups (pmemd's rule); B a size per group, given in the
     input; C sizes chosen automatically from estimated costs.
   - A group's systems are stepped in turn on all the group's ranks (page 2,
     section 10); systems that should run side by side are separate groups.
   - Suggested: B; C perhaps later as a helper that suggests sizes.

2. **Dividing a group's ranks among tasks.** [old page 4 §8]
   - Options: A every rank of the group runs every force provider; B tasks
     with virtual rank ranges inside the group, each force provider naming its
     task.
   - Suggested: B. A group with one task covering all its ranks is option A.

3. **Tasks that share ranks.** [page 5 §7]
   - Options: A tasks are disjoint; B tasks may overlap, and shared ranks run
     their tasks in input order (the same order on every rank, so collectives
     stay matched).
   - Suggested: B, with disjoint tasks as the default the converter writes.

4. **What each rank receives.** [page 5 §3; page 2 §12 adopted; **new**:
   the scope of the broadcast]
   - Page 2 settled how objects are packed and what is never sent. Open here:
     who reads the input files, and which ranks get which objects.
   - Options: A rank 0 reads, every rank gets everything (sander); B rank 0
     reads, each group gets only what its systems use (a shared topology is
     sent once to every group that uses it), plus what its exchanges need
     (section 9); C every rank reads the files itself.
   - Plugins (from page 5 §3): the specification is broadcast; only the ranks
     of the plugin's task create an instance; creation is checked collectively
     on the task's communicator.
   - Suggested: B.
   - Why on this page: page 1's map gives page 3 "what is broadcast and what
     each rank builds". Page 2 decided how one object is packed for sending,
     not which ranks receive it.

5. **Dividing one system's MM work among the ranks of its task, phase by
   phase.** [page 2 §13 adopted; its rejected option A, replicated data,
   returns here as a first step; **new**]
   - Options: A one rank per system in phase 1 (parallel only across groups
     and tasks); B replicated data in phase 1: every rank holds every atom
     (the identity mapping), each rank computes a slice of each term list and
     of the pair list, and the forces are summed over the task; domain
     decomposition later; C domain decomposition from phase 1.
   - Suggested: B. Option A fails the acceptance test's item 3; option C puts
     the hardest code before the first working MD. B keeps the local-index
     interface of page 2, so domain decomposition later changes the mapping
     and the communication, not the kernels.
   - Why on this page: phase 1 needs some way to run one system on several
     ranks, because the acceptance test compares runs on different rank
     counts; domain decomposition comes later.

6. **Domain decomposition, in outline.** [page 2 §13; **new**, from the
   example code's `PARALLELIZATION.md` and its bugs]
   - Not decided on this page: a table of the decisions it will need, the
     candidate answers, and a leaning for each.
     - Dividing space: Cartesian bricks, or bricks in fractional
       coordinates (any triclinic box; the halo width computed exactly from
       the reciprocal box vectors).
     - The ghost exchange: one message to each of 26 neighbors, or 6 staged
       sweeps (Plimpton) with several hops for thin or skewed domains.
     - Send lists: cached, and rebuilt in the same step as every re-sort of
       the local atoms (the example's stale-list bug).
     - Which rank computes a term or a pair that spans two ranks: the owner
       of a chosen atom, the midpoint rule, or a half-shell; whichever it is,
       each term exactly once, the same way on every rank (the example's
       half-shell plus tie-breaker probably misses pairs).
     - Load balance: equal bricks, or boundaries that move (later).
   - What phase 1 must already do so that none of this needs a kernel change:
     section 5's local indices, global ids in the shared data.
   - Why on this page: page 1's map gives page 3 "domain decomposition in
     outline". No page discusses its details yet.

7. **Work shared by two systems: an MM → QM/MM pair.** [the operator's
   comment of 2026-12-04 on building the lists "in tandem"; page 2 §5,
   "What the choice costs in the inner loop"]
   - Options: A one system, U₀ and U₁ from one pass on the same ranks (page
     2's suggested choice), the QM part in its own task; B two groups that
     divide the shared work between them (for example, each builds half of
     the neighbor list and they exchange the halves) and add up U₀ and U₁.
   - Suggested: A as the normal case (no messages between groups every
     step); B when the two need layouts one group cannot hold.

8. **Handing a task's communicator to a force provider.** [page 5 §8]
   - Options: A same MPI library, the communicator passed as its Fortran
     handle; B a plugin with its own MPI library runs as a separate worker
     job; C the engine does all the MPI, plugins compute a slice; D A or B,
     as the plugin declares.
   - Suggested: D, with A as the normal case. The plugin header itself stays
     on page 5.

9. **Exchanges between groups.** [**new**; page 1's use-case table:
   "exchanges between groups"]
   - Options: A the states travel (coordinates and velocities, 6n numbers);
     B the labels travel (the control values, the temperature, or which
     Hamiltonian a system uses) and the states stay; in both, the group
     leaders talk on their own communicator and broadcast inside their group.
   - Suggested: B, and A only where B is impossible. When and how exchanges
     are accepted is the ensembles page.
   - Why on this page, not the ensembles page (10): the answer decides what
     each group must hold (section 4) and which communicators exist; the
     ensembles page then decides only when to exchange and whether to accept.

10. **Sums over ranks, and reproducibility.** [**new**; page 1's acceptance
    test, item 3]
    - Options: A `MPI_Allreduce` as it comes (the order, and so the last
      bits, may depend on the MPI library and the rank count); B sums in a
      fixed order written by us (bit-identical for the same rank count); C
      fixed-point accumulation (the same bits for any order and rank count,
      as pmemd's GPU code does).
    - Suggested: B for phase 1; C kept in view for the GPU backends.
    - Why on this page, not the energy page (5): the force sum of section 5
      is written in step 1, and the order of a sum decides its last bits.

## Tentative design

- Diagram: job → groups → tasks → (MM task) work division; the leaders'
  communicator.
- One listing:
  - `RunPlan`, `GroupPlan` (size, systems, tasks), `TaskPlan` (name, first
    virtual rank, count): plain data, read and broadcast;
  - `Communicator` (move-only, frees itself) and the splits: groups, tasks
    (one split per task), leaders;
  - `Group` from page 2 gains its communicators and tasks;
  - how a `ForceProviderUse::task` finds its communicator;
  - the work division of section 5 (`LocalAtoms` with the identity mapping,
    a slice of each local term list) and the force sum;
  - the fixed-order sum of section 10;
  - the exchange call of section 9 (what travels; the protocol left out).
- Checked against page 1's "Parallel" column, row by row.
- **What the later pages fill in:**
  - the input syntax for groups, tasks and virtual ranks (inputs);
  - the plugin header and what crosses to a QM task each step (energy and
    plugins);
  - the neighbor list in local indices, with image shifts (neighbor lists);
  - the distributed FFT and the PME grid across ranks (PME);
  - constraints whose atoms sit on two ranks (integrators);
  - the QM step schedule (QM and ML regions);
  - exchange protocols and their acceptance (ensembles).

## What else it affects

- Page 2: `Group`'s "ranks, communicators, tasks: the parallelization page"
  comment and `ForceProviderUse::task` point here.
- Page 5: sections 3, 7 and 8 move here and are removed from page 5 when it
  is rewritten.
- Old page 4, sections 7–8: moved here.

## What goes to later pages, not to this page

From the example code:
- the per-step data to a QM task, and removing duplicate embedding charges by
  (global id, image shift): the energy-and-plugins and QM pages;
- half-cutoff bins, the spatial sort, the skin criterion, CSR lists: the
  neighbor-list page;
- the local grid patches and the distributed FFT (the example sums the whole
  grid on every rank instead): the PME page.

## Size

Old page 4 §7–8 and page 5 §3, 7 and 8 come to about 400 lines. With the
new sections and the tentative design, the page will be about 1000 to 1200
lines.
