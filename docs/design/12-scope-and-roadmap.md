# 12. Scope, scale and the roadmap

> **Draft (2026-12-02), new page format.**
> **Decided (operator, 2026-11-30):**
> - **Q1:** the first users are Amber developers, running pure MM, QM/MM,
>   ML/MM and pure-ML simulations.
> - **Q2:** the target is multi-node domain decomposition (MPI across nodes).
>   The CPU implementation comes first, with data structures designed so that
>   several GPUs or nodes can be added later.
> - **Q16:** initially just CPU; later, code versions for the various CUDA/HIP
>   precision standards.
> - **Q17:** a CPU implementation of each step first. Only then optimize with
>   GPUs, keeping the eventual GPU implementation in mind when designing the
>   CPU code.

1. [The phase order](#1-the-phase-order)
2. [The first milestone's acceptance test](#2-the-first-milestones-acceptance-test)

Each decision ends with a **suggested choice** for discussion.

## Introduction

The decisions fix the direction: CPU first, every phase, then GPUs; MPI
across nodes as the scale target; developers as the first users, with all
four kinds of simulation in view. The other pages add one constraint on the
order. Some features must be in the core from the first phase, because adding
them later would mean rewriting every kernel:
- **λ-weighted providers and term masks** (pages 7 and 13);
- **several systems per rank** (page 13);
- **two evaluation slots** (page 13).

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
- Starts on the GPU, against the decision (Q17: CPU first).
- Puts multi-system runs and weights last, although the kernels need them
  from the start.

**Performance**
- An early GPU target would fix performance-critical layouts before the CPU
  reference exists to test them against.

### Option B: CPU first, with the multi-system core in phase 1

| Phase | Proves | Pages |
|-------|--------|-------|
| 1. MM core (CPU) | topology/state split, interleaved state, per-term structs, PME, providers with weights and term masks, several systems per rank, MPI broadcast and groups | 0, 7, 13 |
| 2. Multi-system runs | pmemd-style alchemical changes, TI/FEP/MBAR energies, replica exchange with two evaluation slots, the groupfile converter | 13 |
| 3. One QM plugin | the plugin interface, fragments, the QM task, embedding (cutoff, surface charges), slots and commit | 2, 3, 5, 8 |
| 4. One ML plugin | PyTorch, batching, workers if stacks conflict | 2, 6 |
| 5. Composites | several QM regions (fixed-charge iteration), ONIOM, composite Ewald, MM → QM/MM transformations | 4, 7, 8, 13 |
| 6. GPU backends | the backend interface, SPFP/DPFP, the CPU as reference | 9, 10 |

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
  against it (page 9, reference build).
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
   trajectories (page 9). The same run on different numbers of MPI ranks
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

## What else it affects

- Every page. This page orders their work.
