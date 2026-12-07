# 1. Scope, scale and the roadmap

> **Draft (2026-12-02); map of the pages added 2026-12-05; brought into the
> current page form 2026-12-07,** when the FFT question moved to
> [page 7](07-pme-long-range.md) and the barostat question to
> [page 10](10-thermostats-barostats-ensembles.md).
>
> **Discussion material, not decisions.** The suggested choices below are
> proposals for the planners to discuss; none is approved. The
> [starting assumptions](#starting-assumptions-for-discussion) they rest on
> are listed after the sections, and the
> [tentative design](#tentative-design) names the option suggested for each
> question. D1.2 compares its question with Amber's own test suite (checked
> in the Amber source); GROMACS and LAMMPS are not compared yet.

1. [D1.1 The phase order](#d11-the-phase-order)
2. [D1.2 The first milestone's acceptance test](#d12-the-first-milestones-acceptance-test)
3. [D1.3 The development order inside the first phases](#d13-the-development-order-inside-the-first-phases)
   (a map, no options)

Then the [starting assumptions](#starting-assumptions-for-discussion) the
suggestions rest on, and the [tentative design](#tentative-design).

Each question has a label D<page>.<number>: D1.2 is the second question on
page 1. Each option has **Benefits**, **Limitations** and **Performance**
lists, and each question ends with a **suggested choice** for discussion.
The other pages show code samples in modern C++; this page has none,
because its options are orders of work, not structures.

**C++ words used on this page:** none (this page has no code).

## Introduction

**Adopted from earlier pages:** none; this is the first page.

The [starting assumptions](#starting-assumptions-for-discussion) set the
direction: CPU first, every phase, then GPUs; MPI
across nodes as the scale target; developers as the first users, with all
four kinds of simulation in view. The other pages add one constraint on the
order. Some features must be in the core from the first phase, because adding
them later would mean rewriting every kernel:
- **λ-weighted force providers and term masks**
  ([page 2](02-data-structures.md), D2.4–D2.6);
- **several systems per rank** (D2.10);
- **two evaluation slots** (D2.11).

This page proposes a phase order that respects that constraint.

```mermaid
flowchart LR
    P1["1. MM core (CPU)<br/>topology/state, PME,<br/>force providers + weights,<br/>several systems, MPI"]
    P2["2. Multi-system runs<br/>alchemical (pmemd style),<br/>replica exchange, groups"]
    P3["3. One QM plugin<br/>electrostatic embedding,<br/>cutoff + surface charges,<br/>QM task"]
    P4["4. One ML plugin<br/>(PyTorch)"]
    P5["5. Composites<br/>several QM regions, ONIOM,<br/>composite Ewald"]
    P6["6. GPU backends<br/>CUDA, then HIP"]
    P1 --> P2 --> P3 --> P4 --> P5 --> P6
```

## D1.1 The phase order

### Option A: the original order (MM, one QM region, one ML region, composites), GPU first

**Benefits**
- Each phase proves one part of the architecture.

**Limitations**
- Starts on the GPU, against the starting assumption that the CPU version
  comes first.
- Puts multi-system runs and weights last, although the kernels need them
  from the start.

**Performance**
- An early GPU target would fix performance-critical layouts before the CPU
  reference exists to test them against.

### Option B: CPU first, with the multi-system core in phase 1

| Phase | Proves | Pages |
|-------|--------|-------|
| 1. MM core (CPU) | topology/state split, interleaved state, per-term structs, PME, force providers with weights and term masks, several systems per rank, MPI broadcast and groups | 2, 4, 7 |
| 2. Multi-system runs | pmemd-style alchemical changes, TI/FEP/MBAR energies, replica exchange with two evaluation slots, the groupfile converter | 4 |
| 3. One QM plugin | the plugin interface, fragments, the QM task, embedding (cutoff, surface charges), slots and commit | 5, 6, 7 |
| 4. One ML plugin | PyTorch, batching, workers if stacks conflict | 5 |
| 5. Composites | several QM regions (fixed-charge iteration), ONIOM, composite Ewald, MM → QM/MM transformations | 4, 7 |
| 6. GPU backends | the backend interface, SPFP/DPFP, the CPU as reference | — |

**Benefits**
- Follows the starting assumptions: CPU first, GPU later.
- Weights, term masks and several systems per rank are in the kernels from
  the first phase, so nothing is retrofitted.
- Every later phase adds force providers or backends to a core that already has the
  right shape.

**Limitations**
- Phase 1 is larger than "plain MD", because the core carries the multi-system
  machinery from the start.

**Performance**
- The CPU reference exists before any GPU work, so every GPU kernel is tested
  against it.
- Designing the CPU kernels with GPU layouts in mind (interleaved state,
  per-term records, fixed-point-ready accumulation) follows the starting
  assumption that the GPU implementation is kept in view.

### How other MD packages do it

The order in which GROMACS, LAMMPS and pmemd were built is not described in
their documentation, so the phase order itself is not compared. One checked
fact bears on option B: Amber still keeps the CPU pmemd beside the GPU
pmemd.cuda, and its test suite keeps a CPU result next to the GPU results for
the same input (in `test/cuda/dhfr` of the Amber source: `mdout.dhfr.CPU`,
`mdout.dhfr.GPU_SPFP` and `mdout.dhfr.GPU_DPFP`). Option B keeps the same
pairing from the start: the CPU code exists first and stays as the reference
the GPU code is tested against.

### Suggested choice: option B

**Why:** it is the CPU-first order of the starting assumptions. It also puts
the features every kernel depends on into phase 1, where they cost the
least.

## D1.2 The first milestone's acceptance test

The question: what must the first CPU phase pass before it counts as done?
The section suggests one test with four parts; there are no competing
options yet.

**Suggested acceptance test for phase 1:**
1. **Energies and forces** match sander's (double precision, the same
   parm7/rst7) on a regression set: a small protein in water, a TIP4P/Ew
   box, and an alchemical topology at several λ values. The match is
   within stated tolerances per term (bonded, LJ, PME real and reciprocal).
2. **Energy conservation** in NVE over a fixed number of steps, within a
   stated drift.
3. **Reproducibility:** two runs of the reference build give bit-identical
   trajectories. The same run on different numbers of MPI ranks
   agrees within tolerance.
4. **Several systems per rank:** λ windows run as several systems on one rank
   give the same energies as one system per rank.

**Why:**
- **Item 1** uses sander as the existing CPU reference.
- **Item 2** catches force errors that per-term comparisons can miss.
- **Item 3** checks the reproducibility of the
  [starting assumptions](#starting-assumptions-for-discussion): bit-identical
  results for a reference build only (see also
  [page 3, sums over ranks](03-parallelization.md#d310-sums-over-ranks-and-reproducibility)).
- **Item 4** proves the main structural change from sander and pmemd: no more
  one system per process.

Speed is measured against pmemd's CPU version but is not part of the
acceptance test for the first CPU phase.

### How other MD packages do it

- **Amber** (checked in the Amber source, `test/`): each test directory runs
  sander or pmemd on a short, fixed input and compares the output file with
  a saved copy. For example, `test/dhfr/Run.dhfr` runs 20 steps of NVE
  dynamics with PME and compares `mdout.dhfr` with `mdout.dhfr.save`. The
  comparison is done by the `dacdif` script, which ignores differences
  below a relative error (`-r 1.0e-7`) or after truncating digits. The
  pmemd.cuda tests (`test/cuda/`) keep one saved output per precision model
  and compare with a relative error of 1e-7 for DPFP and 5e-3 for SPFP
  (`test/cuda/dhfr/Run.dhfr`). Their saved GPU outputs were made on one GPU,
  compiler and CUDA version, which `test/cuda/00TEST-CONDITIONS` records.
- **GROMACS and LAMMPS:** not compared yet.

The contrast: Amber's tests are regression tests, each program checked
against its own earlier output. Item 1 instead checks a new program against
another one, sander. Once the new code passes item 1, its own saved outputs
can become regression tests of the same kind, and Amber's per-precision
tolerances (1e-7 and 5e-3) are a checked starting point for the stated
tolerances.

## D1.3 The development order inside the first phases

No options: this section records the development order and maps the pages
onto it.

The phase table above says what each phase proves. The operator's
development order (2026-12-02) says in which steps the code gets written:

> 1. Decide on programming language, data structures, and parallelization
> 2. Write code to parse CLI options, read parm7, rst7, and input files
> 3. Implement basic energy and force evaluation for a small system.
> 4. Add periodicity and neighbor lists.
> 5. Temporarily interface with an external FFT library so we can perform PME
>    (eventually we need to write our own or find one with a non-viral open
>    license).
> 6. Implement time integrators.
> 7. Implement SHAKE and extra particle placements.
> 8. Implement a DFTB2 plugin as proof-of-concept.
> 9. Thermostats and barostats (do we want to just use a Monte Carlo barostat,
>    which doesn't need virials?) or do we actually want to implement the
>    other barostats?
> 10. Decide if the code should be refactored before continuing.

```mermaid
flowchart LR
    S1["1. Language,<br/>data structures,<br/>parallelization"] --> S2["2. CLI, parm7,<br/>rst7, input"]
    S2 --> S3["3. Energy + forces,<br/>small system"] --> S4["4. Periodicity,<br/>neighbor lists"]
    S4 --> S5["5. PME<br/>(external FFT)"] --> S6["6. Integrators"]
    S6 --> S7["7. SHAKE,<br/>extra points"] --> S8["8. DFTB2 plugin<br/>(proof of concept)"]
    S8 --> S9["9. Thermostats,<br/>barostats"] --> S10{"10. Refactor<br/>before going on?"}
```

How the steps map onto the phases:
- **Steps 1–7 and 9** build phase 1, the MM core.
- **Step 8** brings a first QM plugin (phase 3) forward as a proof of
  concept. The plugin interface is then tested against real code before
  thermostats, barostats and the multi-system runs are built on top.
- **Step 10** is a checkpoint after the first working MD code: what the steps
  taught about the design is folded back before phase 2 starts.
- **Step 1** is where the core features listed in the introduction (λ
  weights and term masks, several systems per rank, two evaluation slots)
  enter the data structures, so the later steps do not retrofit them.

Steps 4, 5 and 9 each carry an open question, discussed on its own page: a
box smaller than the cutoff allows on [page 6](06-neighbor-lists.md)
(section 4), the FFT library on [page 7](07-pme-long-range.md), and the
barostats on [page 10](10-thermostats-barostats-ensembles.md).

### How the design pages follow these steps

The design pages follow the development order.
Each page covers what one or two steps need, so a page relies only on the
pages before it:
- **Each consideration is discussed once,** on the earliest page it affects.
  A consideration that affects several parts of the design is split: each
  page discusses the part that is its own and links back to the earlier part.
  For example, an MM → QM/MM change appears on the data-structures page (where
  the replaced terms are stored), on the parallelization page (two rank
  groups) and on the PME page (two charge sets in one pass).
- **Every page ends with a tentative design:** one complete listing that adds
  up the page's suggested choices. The later pages adopt it and build on it,
  rather than sketching their own versions.

| Page | Step | What it settles | Material now on |
|------|------|-----------------|-----------------|
| 1. Scope and roadmap | — | the phase order, the acceptance test, the development order, this map | this page |
| [2. Data structures](02-data-structures.md) | 1 | topology, Hamiltonian and state; parameter builders; what every later step stores | page 2; the data parts of [old page 4](earlier/old-04-input-file-format.md), sections 1–3 and 6 |
| [3. Parallelization](03-parallelization.md) | 1 | ranks, groups and tasks; what is broadcast and what each rank builds; domain decomposition in outline | page 3 (written 2026-12-05, from [old page 4](earlier/old-04-input-file-format.md), sections 7–8, and page 5, sections 3, 7 and 8) |
| [4. Reading the inputs](04-files-input-python.md) | 2 | parm7, rst7, the input file, groupfiles, the command line, Python | [old page 3](04-files-input-python.md) (now in the page 4 file); [old page 4](earlier/old-04-input-file-format.md), sections 5 and 9 |
| [5. Energy, forces and the plugin interface](05-plugins-mpi-and-library-versions.md) | 3, 8 | force providers and how their energies and forces combine; the plugin interface | [old page 4](earlier/old-04-input-file-format.md), sections 2 and 4; [old page 7](09-qm-ml-regions.md), sections 1–3; page 5, sections 1–2, 4–6 and 9 |
| [6. Periodicity and neighbor lists](06-neighbor-lists.md) | 4 | the neighbor list, image shifts, the lists plugins receive | page 6 (with the small-box question, moved there from this page) |
| [7. PME and long-range electrostatics](07-pme-long-range.md) | 5 | PME, the FFT library, several charge sets, the long-range routes for QM | page 7 (the FFT library, moved there from this page, 2026-12-07); [old page 7](09-qm-ml-regions.md), sections 9 and 12 |
| [8. Integrators, constraints and extra points](08-integrators-constraints-extra-points.md) | 6, 7 | time integrators, SHAKE and SETTLE, virtual sites | [old page 4](earlier/old-04-input-file-format.md), section 3 (virtual sites, constraints); mostly new |
| [9. QM and ML regions](09-qm-ml-regions.md) | 8 | coupling, link atoms, several regions, the step schedule | [old page 7](09-qm-ml-regions.md) (now in the page 9 file), sections 4–8 and 10–11 |
| [10. Thermostats, barostats and ensembles](10-thermostats-barostats-ensembles.md) | 9 | thermostats, barostats, replica exchange, protocols | page 10 (the barostats, moved there from this page, 2026-12-07); [old page 4](earlier/old-04-input-file-format.md) (protocols) |

Until a page is rewritten, its material stays where it is now. The old pages
3 and 7 have already moved to their new numbers, 4 and 9, and old page 4,
whose material goes to several new pages, is kept as a source in
[earlier/](earlier/README.md). Step 10 (the
refactoring checkpoint) has no page of its own.

### Which pages each use case touches

Each row is one kind of simulation the design must serve. Each cell names
what that simulation needs from one page, so the row shows every part of the
design one consideration touches. "—" means nothing beyond plain MM.

| Use case | Data | Parallel | Input | Energy, plugins | Neighbor lists | PME | Dynamics | QM/ML regions | Ensembles |
|----------|------|----------|-------|-----------------|----------------|-----|----------|---------------|-----------|
| Plain MM | topology as read, state, one vector per term | broadcast; domain decomposition later | parm7, rst7, input file | the MM force provider | full list with image shifts | PME, FFT library | integrator, SHAKE, extra points | — | thermostat, MC barostat |
| Several systems per rank | shared topology and Hamiltonian, one state each | a group holds several systems | several systems in one input | one plugin instance, several fragments | one list per state | one PME per state | — | — | replicas as systems |
| Alchemical change of atoms (TI, FEP, MBAR) | every end state's particles in one topology; region annotations; control variables | λ windows in groups | regions; the groupfile converter | weights 1 − λ and λ; energies per force provider; dU/dλ | — | charges per end state | — | — | λ exchange, MBAR output |
| Parameter-interpolated TI (PITI) | parameter path (a parameter builder); parameter view in the state | the view is rebuilt on each rank | the path | kernel variants that collect parameter sums | perturbed pairs in a short list | φ at the perturbed atoms | — | — | MBAR energies from the sums |
| Replica exchange, nonequilibrium switching | λ, T and restraint centres in the state; two evaluation slots | exchanges between groups | — | trial evaluations | — | — | — | the plugin's state per slot | exchanges; protocols set λ(t) and add up the work |
| QM/MM | the replaced MM terms in the parameter builder's output; link atoms in the Hamiltonian | a QM task, on the group's ranks or a part of them | `&qmmm` becomes a Hamiltonian | the plugin interface, fragments, embedding | the embedding list | the long-range routes | constraints in the QM region | one region, link atoms | — |
| MM → QM/MM | one topology; kept and replaced term lists; two charge sets | the same ranks, or two groups building lists in tandem | two groupfile lines become one topology and two Hamiltonians | U₀ and U₁ from one pass | one shared list | two charge sets in one pass | — | — | every λ from U₀ and U₁ |
| ML/MM, pure ML | the ML region as a named selection | an ML task | the model files | the ML plugin; library versions | the documented format, with shifts | — | — | ML regions | — |
| Several QM regions, ONIOM | several region annotations, checked for conflicts | several QM tasks | the regions | weights that may be negative | — | composite Ewald | — | fixed-charge iteration; ONIOM | — |

## Starting assumptions (for discussion)

What the suggestions above take as given. These points were settled earlier
(operator, 2026-11-30, unless noted), but they are as open to discussion as
the options.

- **The first users are Amber developers,** running pure MM, QM/MM, ML/MM
  and pure-ML simulations. Used by D1.1 and D1.2, and by the use-case table
  in D1.3.
- **The scale target is multi-node domain decomposition** (MPI across
  nodes). The CPU implementation comes first, with data structures designed
  so that several GPUs or nodes can be added later. Used by D1.1 and by
  [page 3](03-parallelization.md).
- **Initially CPU only;** later, code versions for the various CUDA and HIP
  precision standards. Used by D1.1 (phase 6).
- **A CPU implementation of each step first,** and only then GPU
  optimization, keeping the eventual GPU implementation in mind when the CPU
  code is designed. Used by D1.1 and D1.3.
- **Bit-for-bit reproducibility only for a reference build** (for example
  CPU double precision, or fixed point); fast builds may differ within
  stated tolerances. Used by D1.2, item 3.
- **The development order** (operator, 2026-12-02), quoted in D1.3. Used by
  D1.3 and by the order of the pages.

## Tentative design

The suggested choices of D1.1–D1.3, added up. The plan is this combination;
a different choice in a row changes the parts that cite it.

| Decision | Question | Suggested option |
|---|---|---|
| [D1.1](#d11-the-phase-order) | The phase order | B: CPU first, with the multi-system core in phase 1 |
| [D1.2](#d12-the-first-milestones-acceptance-test) | The first milestone's acceptance test | the four-part test: energies and forces against sander, energy conservation in NVE, reproducibility, several systems per rank |
| [D1.3](#d13-the-development-order-inside-the-first-phases) | The development order inside the first phases | a map, no options: the ten development steps, with pages 2–10 following them |

For example, option A in D1.1 would move GPU work to the front and
several systems per rank to the end, so item 4 of D1.2 would wait and the
page order of D1.3 would change.

```mermaid
flowchart LR
    S["Steps 1–7 and 9<br/>(D1.3)"] --> P1["Phase 1: MM core (CPU)<br/>(D1.1, option B)"]
    P1 --> T{"Acceptance test<br/>(D1.2)"}
    T --> C["Step 10:<br/>refactor checkpoint"]
    S8["Step 8: DFTB2 plugin<br/>(proof of concept)"] --> C
    C --> P2["Phases 2–6"]
```

Page 1 settles an order of work, not structures, so its tentative design
has no code listing; the code is in the tentative designs of the later
pages. What the later pages fill in: each page's own tentative design, in
the order of D1.3's map, and the stated tolerances of D1.2 (per term on
[page 7](07-pme-long-range.md) for PME, and for sums over ranks on
[page 3](03-parallelization.md#d310-sums-over-ranks-and-reproducibility)).

## What else it affects

- Every page. This page orders their work.
- [Page 6](06-neighbor-lists.md): image shifts in the neighbor list for small
  boxes (its section 4, moved there from this page).
- [Page 7](07-pme-long-range.md): the FFT library for PME (moved there from
  this page).
- [Page 10](10-thermostats-barostats-ensembles.md): Monte Carlo or
  virial-based barostats (moved there from this page), with a virial as a
  plugin capability ([page 5](05-plugins-mpi-and-library-versions.md),
  section 5).
