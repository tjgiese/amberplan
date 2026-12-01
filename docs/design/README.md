# Design issues, explained

These pages explain the design questions of the Amber/AmberTools rewrite for
people, not for an AI. Each page covers one issue:

- **The problem in plain words**, with a picture of how the parts of the code
  interact.
- **The options**, each with a short code sketch, what it buys, and what it
  costs.
- **What else it affects**, and which survey questions ask about it.

The code sketches are illustrations, simplified to show the idea. They are
not proposed code.

`ARCHITECTURE.md` remains the working record: the original guidelines, the
reviewers' notes, and the register of open questions. These pages are where to
start if you want to understand an issue before answering the survey.

## The big picture

A simulation step, in the design being discussed, looks like this:

```mermaid
flowchart LR
    T[("Topology<br/>(parm7: atoms, charges,<br/>bonds, parameters)<br/>read-only")]
    S["State per replica<br/>(coordinates, velocities,<br/>box, temperature, λ)"]
    subgraph P["Force providers"]
        MM["MM kernels<br/>(bonds, LJ, PME)"]
        QM["QM plugin"]
        ML["ML plugin"]
    end
    E["Ensemble layer<br/>(integrator, thermostat,<br/>barostat, replica exchange,<br/>λ schedule)"]
    T --> MM & QM & ML
    S --> MM & QM & ML
    MM & QM & ML -->|"energies, forces"| E
    E -->|"new coordinates,<br/>exchanges, MC moves"| S
```

## Pages

| # | Issue | Survey questions | Status |
|---|-------|------------------|--------|
| 1 | [Topology, replicas and sampling methods](01-topology-replicas-sampling.md) | Q22–Q26 | written |
| 2 | Plugin interface: lifecycle, fragments, capabilities | Q18, Q26 | planned |
| 3 | Neighbor lists between the engine and plugins | Q20 | planned |
| 4 | The QM/MM boundary: link atoms and double counting | Q4, Q21 | planned |
| 5 | MPI rank groups and MPI-parallel plugins | Q27, Q28 | planned |
| 6 | ML codes that need different library versions | Q19 | planned |
| 7 | Regions and how they couple | Q3, Q5, Q6 | planned |
| 8 | Long-range electrostatics with QM and ML regions | Q11 | planned |
| 9 | Numerical precision and determinism | Q8, Q9 | planned |
| 10 | GPU portability | Q7 | planned |
| 11 | Files, input and a Python API | Q13–Q15 | planned |
| 12 | Scope, scale and the first milestone | Q1, Q2, Q16, Q17 | planned |
