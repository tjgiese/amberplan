# Design issues, explained

These pages explain the design questions of the Amber/AmberTools rewrite for
people. Every page follows the same pattern:

- **an introduction** to the design issue, with at least one picture;
- **the options**, each explained with small code samples in modern C++ (C++20:
  data in standard containers, owning pointers as smart pointers, raw pointers
  only at C interfaces, no `new`);
- for each option, **Benefits**, **Limitations** and **Performance** lists;
- **a suggested choice** after each decision, with the reasons, for the committee
  to discuss.

Decided questions are stated at the top of their page. The code samples are
illustrations, simplified to show one idea, not proposed code.

`ARCHITECTURE.md` remains the working record and holds the question register.
How the pages are written and updated: [HOW_TO_WRITE.md](HOW_TO_WRITE.md).

## The big picture

A simulation step, in the design being discussed, looks like this:

```mermaid
flowchart LR
    T[("Topology<br/>(particles, charges,<br/>bonded terms, parameters)<br/>read-only, shared")]
    H["Hamiltonian<br/>(which provider computes what,<br/>weights, rank tasks)"]
    S["State per system<br/>(coordinates, velocities,<br/>box, temperature, λ)"]
    subgraph P["Force providers"]
        MM["MM kernels<br/>(bonds, LJ, PME)"]
        QM["QM plugin"]
        ML["ML plugin"]
    end
    E["Ensemble layer<br/>(integrator, thermostat,<br/>barostat, replica exchange,<br/>λ schedule)"]
    T --> MM & QM & ML
    H --> MM & QM & ML
    S --> MM & QM & ML
    MM & QM & ML -->|"energies, forces"| E
    E -->|"new coordinates,<br/>exchanges, MC moves"| S
```

## Pages

| # | Issue | Questions in the register | Status |
|---|-------|------------------|--------|
| 0 | [Data structures: topology, state and replicas](00-data-structures.md) | Q22 | approved (new format), 2026-12-02 |
| 2 | [Plugins: the interface, fragments, and MPI](02-plugin-interface.md) | Q18; Q29 decided | rewritten (new format), 2026-12-02 |
| 3 | [Neighbor lists between the engine and plugins](03-neighbor-lists.md) | Q20 | rewritten (new format), 2026-12-02 |
| 4 | [Several QM regions and polarizable force fields](04-multiple-qm-regions.md) | Q4; Q21 decided | rewritten (new format), 2026-12-02 |
| 5 | [MPI: tasks that share ranks, and plugins with their own MPI](05-mpi-rank-groups.md) | Q27, Q28 | rewritten (new format), 2026-12-02 |
| 6 | [ML codes that need different library versions](06-ml-library-versions.md) | Q19 | rewritten (new format), 2026-12-02 |
| 7 | [Regions, coupling schemes and force composition](07-regions-and-coupling.md) | Q3, Q5, Q6 decided | rewritten (new format), 2026-12-02 |
| 8 | [Long-range electrostatics with QM and ML regions](08-long-range-electrostatics.md) | Q11 decided | rewritten (new format), 2026-12-02 |
| 9 | [Numerical precision and determinism](09-precision-and-determinism.md) | Q8, Q9 decided | rewritten (new format), 2026-12-02 |
| 10 | [GPU portability and the build matrix](10-gpu-portability.md) | Q7, Q16 decided | rewritten (new format), 2026-12-02 |
| 11 | [Files, the existing tools, and Python](11-files-input-python.md) | Q13–Q15 decided | rewritten (new format), 2026-12-02 |
| 12 | [Scope, scale and the roadmap](12-scope-and-roadmap.md) | Q1, Q2, Q16, Q17 decided | rewritten (new format), 2026-12-02 |
| 13 | [Multiple systems, QM/MM, and the input file](13-input-file-format.md) | — | draft, 2026-12-02 |
