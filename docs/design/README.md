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

Nothing on the pages is decided. **Pages 1–3 are the discussion pages;
pages 4–10 are incomplete draft placeholders, not ready for discussion.**
Each question on a rewritten page has a label DX.Y (D2.5 is page 2, section
5). Each rewritten page lists its starting assumptions (for discussion) after its options, and its tentative design names the option suggested for each question (pages 1 and 2 have this form; page 3 is being rewritten into it, and the
other pages get it when they are rewritten). The code samples are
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
| 1 | [Scope, scale and the roadmap](01-scope-and-roadmap.md) | rewritten (new format); development order added, 2026-12-02; map of the pages and use cases added, 2026-12-05; current page form with D1.x labels, FFT and barostat questions moved to pages 7 and 10, 2026-12-07 |
| 2 | [Data structures: topology, Hamiltonian and state](02-data-structures.md) | first version 2026-12-02; reorganized for development step 1 with old page 4's data parts, parameter builders and annotations, and a tentative design, 2026-12-05 (draft); comparisons with the sander/pmemd source, and the MM workspace explained as a compiled local copy, 2026-12-07; D2.2: the Lennard-Jones parameters in the SIMD pair loop (with 12-6-4), exclusions and periodic images in the pair lists, and Google AI's comments with Claude's rebuttal, 2026-12-09 |
| 3 | [Parallelization: groups, tasks and the division of work](03-parallelization.md) | draft, 2026-12-05, written for development step 1 from the [outline](drafts/03-parallelization-outline.md); brought into the current page form (D3.x labels, comparisons with GROMACS, LAMMPS and the sander/pmemd source) 2026-12-07 |
| 4 | [Files, the existing tools, and Python](04-files-input-python.md) | **incomplete placeholder, not ready for discussion** (2026-12-07); rewritten (new format), 2026-12-02, as page 3; moved here 2026-12-05, to become "Reading the inputs" |
| 5 | [Plugins: the interface, MPI, and library versions](05-plugins-mpi-and-library-versions.md) | **incomplete placeholder, not ready for discussion** (2026-12-07); merged from pages 2, 5 and 6, 2026-12-02; its MPI sections (3, 7, 8) are now on page 3 |
| 6 | [Neighbor lists between the engine and plugins](06-neighbor-lists.md) | **incomplete placeholder, not ready for discussion** (2026-12-07); rewritten (new format), 2026-12-02; small-box section moved here from page 1, 2026-12-05 |
| 7 | [PME and long-range electrostatics](07-pme-long-range.md) | **incomplete placeholder, not ready for discussion** (2026-12-07); placeholder, 2026-12-05: where its material is now |
| 8 | [Integrators, constraints and extra points](08-integrators-constraints-extra-points.md) | **incomplete placeholder, not ready for discussion** (2026-12-07); placeholder, 2026-12-05: where its material is now |
| 9 | [QM and ML regions: coupling, several regions, and long-range electrostatics](09-qm-ml-regions.md) | **incomplete placeholder, not ready for discussion** (2026-12-07); merged from pages 4, 7 and 8, 2026-12-02, as page 7; moved here 2026-12-05 |
| 10 | [Thermostats, barostats and ensembles](10-thermostats-barostats-ensembles.md) | **incomplete placeholder, not ready for discussion** (2026-12-07); placeholder, 2026-12-05: where its material is now |

Pages 4, 5, 6 and 9 are not yet rewritten for the new order; page numbers in
their text are the old ones (each says so at the top). Old page 4 (multiple
systems, QM/MM, and the input file) is kept as a source in
[earlier/](earlier/README.md) until its material has moved to the new pages.

Archived pages (no longer maintained) are in [archive/](archive/README.md).

Unstructured thoughts waiting to be worked into the pages: [THOUGHTS.md](THOUGHTS.md).
