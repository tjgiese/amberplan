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

Decided points are stated at the top of their page. The code samples are
illustrations, simplified to show one idea, not proposed code, except each
page's tentative design at the bottom.

`ARCHITECTURE.md` is the earlier working record and will be revised later from
these pages.
How the pages are written and updated: [HOW_TO_WRITE.md](HOW_TO_WRITE.md).
The C++ words the pages use, each defined once: [CPP_WORDS.md](CPP_WORDS.md).
Summaries of the methods and algorithms the pages name (REST2, PITI, ...):
[METHODS.md](METHODS.md).

## The big picture

A simulation step, in the design being discussed, looks like this:

```mermaid
flowchart LR
    T[("Topology<br/>(particles, charges,<br/>bonded terms, parameters)<br/>read-only, shared")]
    H["Hamiltonian<br/>(which force provider computes what,<br/>weights, rank tasks)"]
    S["State per system<br/>(coordinates, velocities,<br/>box, temperature,<br/>control variables λ, …)"]
    subgraph P["Force providers"]
        MM["MM kernels<br/>(bonds, LJ, PME)"]
        QM["QM plugin"]
        ML["ML plugin"]
    end
    E["Ensemble layer<br/>(integrator, thermostat,<br/>barostat, replica exchange,<br/>protocols: λ schedules)"]
    T --> MM & QM & ML
    H --> MM & QM & ML
    S --> MM & QM & ML
    MM & QM & ML -->|"energies, forces"| E
    E -->|"new coordinates,<br/>exchanges, MC moves"| S
```

## Pages

| # | Issue | Status |
|---|-------|--------|
| 1 | [Scope, scale and the roadmap](01-scope-and-roadmap.md) | rewritten (new format); development order added, 2026-12-02; map of the pages and use cases added, 2026-12-05 |
| 2 | [Data structures: topology, Hamiltonian and state](02-data-structures.md) | approved 2026-12-02; reorganized for development step 1 with page 4's data parts, parameter builders and annotations, and a tentative design, 2026-12-05 (draft) |
| 3 | [Files, the existing tools, and Python](03-files-input-python.md) | rewritten (new format), 2026-12-02 |
| 4 | [Multiple systems, QM/MM, and the input file](04-input-file-format.md) | draft, 2026-12-02; control variables and PITI added; masking the shared topology for QM/MM added 2026-12-04 |
| 5 | [Plugins: the interface, MPI, and library versions](05-plugins-mpi-and-library-versions.md) | merged from pages 2, 5 and 6, 2026-12-02 |
| 6 | [Neighbor lists between the engine and plugins](06-neighbor-lists.md) | rewritten (new format), 2026-12-02; small-box section moved here from page 1, 2026-12-05 |
| 7 | [QM and ML regions: coupling, several regions, and long-range electrostatics](07-qm-ml-regions.md) | merged from pages 4, 7 and 8, 2026-12-02 |

Archived pages (no longer maintained) are in [archive/](archive/README.md).

Unstructured thoughts waiting to be worked into the pages: [THOUGHTS.md](THOUGHTS.md).
