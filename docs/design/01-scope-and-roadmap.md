# 1. Scope, scale and the roadmap

> **Draft (2026-12-02), new page format; the map of the pages (section 3) added and the small-box question moved to page 6, 2026-12-05.**
> **Decided (operator, 2026-11-30):**
> - The first users are Amber developers, running pure MM, QM/MM,
>   ML/MM and pure-ML simulations.
> - The target is multi-node domain decomposition (MPI across nodes).
>   The CPU implementation comes first, with data structures designed so that
>   several GPUs or nodes can be added later.
> - Initially just CPU; later, code versions for the various CUDA/HIP
>   precision standards.
> - A CPU implementation of each step first. Only then optimize with
>   GPUs, keeping the eventual GPU implementation in mind when designing the
>   CPU code.

1. [The phase order](#1-the-phase-order)
2. [The first milestone's acceptance test](#2-the-first-milestones-acceptance-test)
3. [The development order inside the first phases](#3-the-development-order-inside-the-first-phases)
4. [An FFT library for PME](#4-an-fft-library-for-pme)
5. [Barostats: Monte Carlo only, or also the virial-based ones](#5-barostats-monte-carlo-only-or-also-the-virial-based-ones)

Each decision ends with a **suggested choice** for discussion.

**C++ words used on this page,** each defined on the
[C++ words page](CPP_WORDS.md): [base class](CPP_WORDS.md#base-class), [const](CPP_WORDS.md#const),
[container](CPP_WORDS.md#container), [owning pointer](CPP_WORDS.md#owning-pointer),
[reference](CPP_WORDS.md#reference), [span](CPP_WORDS.md#span),
[virtual function](CPP_WORDS.md#virtual-function).

## Introduction

The decisions fix the direction: CPU first, every phase, then GPUs; MPI
across nodes as the scale target; developers as the first users, with all
four kinds of simulation in view. The other pages add one constraint on the
order. Some features must be in the core from the first phase, because adding
them later would mean rewriting every kernel:
- **λ-weighted force providers and term masks**
  ([page 2](02-data-structures.md), sections 4–6);
- **several systems per rank** (page 2, section 10);
- **two evaluation slots** (page 2, section 11).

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

## 1. The phase order

### Option A: the original order (MM, one QM region, one ML region, composites), GPU first

**Benefits**
- Each phase proves one part of the architecture.

**Limitations**
- Starts on the GPU, against the decision to build the CPU version first.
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
- Follows the decisions: CPU first, GPU later.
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
  per-term records, fixed-point-ready accumulation) follows the decision to
  keep the GPU implementation in view.

### Suggested choice: option B

**Why:** it is the decided CPU-first order. It also puts the features every
kernel depends on into phase 1, where they cost the least.

## 2. The first milestone's acceptance test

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
- **Item 3** checks the decided reproducibility.
- **Item 4** proves the main structural change from sander and pmemd: no more
  one system per process.

Speed is measured against pmemd's CPU version but is not part of the
acceptance test for the first CPU phase.

## 3. The development order inside the first phases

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

Steps 5 and 9 each carry an open question; sections 4 and 5 below discuss
them until their pages are written. The open question of step 4 (a box
smaller than the cutoff allows) has moved to
[page 6](06-neighbor-lists.md), section 4.

### How the design pages follow these steps

The design pages follow the development order (being reorganized, 2026-12-05).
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
| [7. PME and long-range electrostatics](07-pme-long-range.md) | 5 | PME, the FFT library, several charge sets, the long-range routes for QM | this page, section 4; [old page 7](09-qm-ml-regions.md), sections 9 and 12 |
| [8. Integrators, constraints and extra points](08-integrators-constraints-extra-points.md) | 6, 7 | time integrators, SHAKE and SETTLE, virtual sites | [old page 4](earlier/old-04-input-file-format.md), section 3 (virtual sites, constraints); mostly new |
| [9. QM and ML regions](09-qm-ml-regions.md) | 8 | coupling, link atoms, several regions, the step schedule | [old page 7](09-qm-ml-regions.md) (now in the page 9 file), sections 4–8 and 10–11 |
| [10. Thermostats, barostats and ensembles](10-thermostats-barostats-ensembles.md) | 9 | thermostats, barostats, replica exchange, protocols | this page, section 5; [old page 4](earlier/old-04-input-file-format.md) (protocols) |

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
| QM/MM | the replaced MM terms in the parameter builder's output; link atoms in the Hamiltonian | a QM task with its own ranks | `&qmmm` becomes a Hamiltonian | the plugin interface, fragments, embedding | the embedding list | the long-range routes | constraints in the QM region | one region, link atoms | — |
| MM → QM/MM | one topology; kept and replaced term lists; two charge sets | the same ranks, or two groups building lists in tandem | two groupfile lines become one topology and two Hamiltonians | U₀ and U₁ from one pass | one shared list | two charge sets in one pass | — | — | every λ from U₀ and U₁ |
| ML/MM, pure ML | the ML region as a named selection | an ML task | the model files | the ML plugin; library versions | the documented format, with shifts | — | — | ML regions | — |
| Several QM regions, ONIOM | several region annotations, checked for conflicts | several QM tasks | the regions | weights that may be negative | — | composite Ewald | — | fixed-charge iteration; ONIOM | — |

## 4. An FFT library for PME

> **Waits for its page:** this question moves to
> [page 7, PME and long-range electrostatics](07-pme-long-range.md) when that
> page is written.

PME needs 3-D FFTs of the charge grid. Step 5 uses an external library for
now; the permanent library must have a non-viral open license, so a GPL
library can only be a temporary stand-in. Multi-node domain decomposition
(the decided scale target) eventually needs a *distributed* 3-D FFT as well.

All options sit behind one small interface (a [base class](CPP_WORDS.md#base-class),
`Fft3d`), so the library can be swapped
without touching PME:

```cpp
// The PME code sees only this; each library is one implementation.
class Fft3d {
public:
    virtual ~Fft3d() = default;
    virtual void forward(std::span<const double> real_grid,
                         std::span<std::complex<double>> k_grid) = 0;
    virtual void backward(std::span<const std::complex<double>> k_grid,
                          std::span<double> real_grid) = 0;
};

std::unique_ptr<Fft3d> make_fft(std::array<int, 3> grid, const FftOptions& opt);
```

### Option A: FFTW now, replaced later

**Benefits**
- The best-known CPU FFT; fast, well tested, and what many MD codes have used.

**Limitations**
- GPL: it cannot stay in a permissively licensed code, so it must be
  replaced, and every build that links it is GPL in the meantime.

**Performance**
- Among the fastest serial and threaded CPU FFTs.

### Option B: a permissive library from the start (for example pocketfft or KissFFT, both BSD)

**Benefits**
- No replacement step: the temporary library can become the permanent one.
- pocketfft is a header-only C++ library (the FFT behind NumPy and SciPy);
  KissFFT is small C.

**Limitations**
- Serial (or simply threaded) only: the distributed FFT for domain
  decomposition still has to come from elsewhere (option C or own code).

**Performance**
- Usually slower than FFTW, by a margin that matters little next to the
  rest of a PME step at the grid sizes MD uses; to be measured.

### Option C: a distributed FFT library (for example heFFTe, BSD)

**Benefits**
- Solves the multi-node case: it splits the 3-D FFT across MPI ranks and
  calls a node-level backend (FFTW, MKL, cuFFT, rocFFT) underneath.

**Limitations**
- A large dependency for step 5, which only needs one node.
- Its node-level backend brings its own license question back.

**Performance**
- Built for many nodes; overkill for a single node.

### Option D: our own FFT

**Benefits**
- Full control: license, data layout, and the PME-specific shortcuts (real
  input, the grid sizes PME chooses).

**Limitations**
- Writing and validating a fast FFT is a project of its own; not something
  for step 5.

**Performance**
- Matching a mature library takes considerable tuning.

### Suggested choice: option B behind the interface, then decide C or D for multi-node

**Why:** a permissive library avoids a GPL interlude and may already be the
permanent single-node answer. The interface keeps FFTW available as an
optional speed reference if anyone wants it. The distributed FFT is only
needed when domain decomposition arrives, and that is when to choose between
a library (C) and own code (D). The license facts above should be confirmed
before the choice is made.

## 5. Barostats: Monte Carlo only, or also the virial-based ones

> **Waits for its page:** this question moves to
> [page 10, thermostats, barostats and ensembles](10-thermostats-barostats-ensembles.md)
> when that page is written.

Barostats differ in what they need from the force providers:
- A **Monte Carlo barostat** proposes a volume change, rescales the
  coordinates, evaluates the **energy** again, and accepts or rejects the
  move. It needs no virial.
- **Virial-based barostats** (Berendsen, and extended-system barostats)
  need the **virial** (pressure tensor) every step, so every force provider must
  report its contribution, including QM and ML plugins under periodic
  boundary conditions.

### Option A: the Monte Carlo barostat only

**Benefits**
- Force providers need only energies and forces; plugins that cannot report a
  virial still work under constant pressure.
- Simple, and correct for the NPT ensemble.

**Limitations**
- Each volume move needs an extra energy evaluation of every force provider; with
  a QM plugin that is an extra QM calculation per attempt.
- No continuous pressure control; volume changes come in accepted jumps.

**Performance**
- Cheap for MM (attempts every few steps); expensive with QM, unless
  attempts are rare.

### Option B: the virial-based barostats too

**Benefits**
- Smooth pressure control; the standard choice in many codes.

**Limitations**
- Every force provider must compute its virial: the MM kernels, PME, and each
  plugin. Many QM codes do not provide a periodic stress tensor, so those
  plugins could not run at constant pressure.
- The virial must be accumulated (and reduced across ranks) every step.

**Performance**
- The virial costs extra work in every kernel, every step.

### Suggested choice: option A first; the virial as an optional force provider capability

**Why:** the Monte Carlo barostat works with every force provider from the first
day. Plugins already report what they support
([page 5](05-plugins-mpi-and-library-versions.md)); "can report a virial"
can be one more capability, and a virial-based barostat added later only for
runs whose force providers all have it.

## What else it affects

- Every page. This page orders their work.
- [Page 6](06-neighbor-lists.md): image shifts in the neighbor list for small
  boxes (its section 4, moved there from this page).
- [Page 5](05-plugins-mpi-and-library-versions.md): a virial as a plugin capability (section 5).
