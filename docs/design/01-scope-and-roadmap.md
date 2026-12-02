# 1. Scope, scale and the roadmap

> **Draft (2026-12-02), new page format.**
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
5. [Small systems: a box smaller than the cutoff allows](#5-small-systems-a-box-smaller-than-the-cutoff-allows)
6. [Barostats: Monte Carlo only, or also the virial-based ones](#6-barostats-monte-carlo-only-or-also-the-virial-based-ones)

Each decision ends with a **suggested choice** for discussion.

## Introduction

The decisions fix the direction: CPU first, every phase, then GPUs; MPI
across nodes as the scale target; developers as the first users, with all
four kinds of simulation in view. The other pages add one constraint on the
order. Some features must be in the core from the first phase, because adding
them later would mean rewriting every kernel:
- **λ-weighted providers and term masks** (pages 4 and 7);
- **several systems per rank** (page 4);
- **two evaluation slots** (page 4).

This page proposes a phase order that respects that constraint.

```mermaid
flowchart LR
    P1["1. MM core (CPU)<br/>topology/state, PME,<br/>providers + weights,<br/>several systems, MPI"]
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
| 1. MM core (CPU) | topology/state split, interleaved state, per-term structs, PME, providers with weights and term masks, several systems per rank, MPI broadcast and groups | 2, 4, 7 |
| 2. Multi-system runs | pmemd-style alchemical changes, TI/FEP/MBAR energies, replica exchange with two evaluation slots, the groupfile converter | 4 |
| 3. One QM plugin | the plugin interface, fragments, the QM task, embedding (cutoff, surface charges), slots and commit | 5, 6, 7 |
| 4. One ML plugin | PyTorch, batching, workers if stacks conflict | 5 |
| 5. Composites | several QM regions (fixed-charge iteration), ONIOM, composite Ewald, MM → QM/MM transformations | 4, 7 |
| 6. GPU backends | the backend interface, SPFP/DPFP, the CPU as reference | — |

**Benefits**
- Follows the decisions: CPU first, GPU later.
- Weights, term masks and several systems per rank are in the kernels from
  the first phase, so nothing is retrofitted.
- Every later phase adds providers or backends to a core that already has the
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

Steps 5, 4 and 9 each carry an open question; sections 4–6 below discuss
them.

## 4. An FFT library for PME

PME needs 3-D FFTs of the charge grid. Step 5 uses an external library for
now; the permanent library must have a non-viral open license, so a GPL
library can only be a temporary stand-in. Multi-node domain decomposition
(the decided scale target) eventually needs a *distributed* 3-D FFT as well.

All options sit behind one small interface, so the library can be swapped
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

## 5. Small systems: a box smaller than the cutoff allows

Today's codes assume the **minimum image convention**: every particle
interacts with at most one image of every other particle. That holds only
while the cutoff is shorter than half the smallest width of the cell, so a
small periodic system with a normal cutoff is refused ("box too small").
The operator asked whether the new code should support explicit images or
replication to get around this.

```mermaid
flowchart LR
    Q{"cutoff < half the<br/>smallest cell width?"}
    Q -->|yes| MI["minimum image:<br/>one image per pair"]
    Q -->|no| R["refuse (today)"]
    Q -->|no| IM["option B: loop over<br/>the image shifts in reach"]
    Q -->|no| SC["option C: build a supercell<br/>large enough"]
```

### Option A: refuse, as today

**Benefits**
- Simplest; the neighbor list and every kernel stay minimum-image only.

**Limitations**
- Small test systems and small periodic QM or ML systems cannot be run with
  realistic cutoffs.

**Performance**
- No cost.

### Option B: explicit image shifts in the neighbor list

Each pair entry carries the lattice shift of the image it means, and pairs
are listed once for every image within the cutoff:

```cpp
struct PairEntry {
    std::int32_t i, j;
    std::array<std::int8_t, 3> shift;   // image of j: r_j + shift * box vectors
};
```

**Benefits**
- The state stays one copy of the cell; only the neighbor list knows about
  images.
- A particle can meet its own images, which a small box needs.
- Large boxes are unaffected: every shift is zero, as today.

**Limitations**
- Every kernel that reads the list must apply the shift (it is one extra
  vector add).
- The real-space Ewald sum and any cutoff-based embedding must use the same
  image list.

**Performance**
- Costs only when the box is small; the extra shift add is cheap.

### Option C: replicate the cell into a supercell

**Benefits**
- The kernels stay minimum-image only; the supercell is just a bigger system.

**Limitations**
- The state is no longer the physical cell: replicas must be kept identical
  (or forces summed back), and the output must be mapped back to the cell.
- QM or ML plugins would see the replicated atoms as real atoms unless told
  otherwise.

**Performance**
- The cost grows with the number of copies, all of them computed.

### Suggested choice: option B, designed into the neighbor list from step 4

**Why:** it keeps one copy of the state and confines images to the neighbor
list, which [page 6](06-neighbor-lists.md) already owns. Adding the shift
field when periodicity is first written (step 4) costs almost nothing; adding
it later touches every kernel. How images interact with plugins belongs on
page 6.

## 6. Barostats: Monte Carlo only, or also the virial-based ones

Barostats differ in what they need from the force providers:
- A **Monte Carlo barostat** proposes a volume change, rescales the
  coordinates, evaluates the **energy** again, and accepts or rejects the
  move. It needs no virial.
- **Virial-based barostats** (Berendsen, and extended-system barostats)
  need the **virial** (pressure tensor) every step, so every provider must
  report its contribution, including QM and ML plugins under periodic
  boundary conditions.

### Option A: the Monte Carlo barostat only

**Benefits**
- Providers need only energies and forces; plugins that cannot report a
  virial still work under constant pressure.
- Simple, and correct for the NPT ensemble.

**Limitations**
- Each volume move needs an extra energy evaluation of every provider; with
  a QM plugin that is an extra QM calculation per attempt.
- No continuous pressure control; volume changes come in accepted jumps.

**Performance**
- Cheap for MM (attempts every few steps); expensive with QM, unless
  attempts are rare.

### Option B: the virial-based barostats too

**Benefits**
- Smooth pressure control; the standard choice in many codes.

**Limitations**
- Every provider must compute its virial: the MM kernels, PME, and each
  plugin. Many QM codes do not provide a periodic stress tensor, so those
  plugins could not run at constant pressure.
- The virial must be accumulated (and reduced across ranks) every step.

**Performance**
- The virial costs extra work in every kernel, every step.

### Suggested choice: option A first; the virial as an optional provider capability

**Why:** the Monte Carlo barostat works with every provider from the first
day. Plugins already report what they support
([page 5](05-plugins-mpi-and-library-versions.md)); "can report a virial"
can be one more capability, and a virial-based barostat added later only for
runs whose providers all have it.

## What else it affects

- Every page. This page orders their work.
- [Page 6](06-neighbor-lists.md): image shifts in the neighbor list (section 5).
- [Page 5](05-plugins-mpi-and-library-versions.md): a virial as a plugin capability (section 6).
