# Outline: the new page 2, "Data structures" (development step 1)

> Outline for review, 2026-12-05. Headings with one or two lines each. The
> page is written from this outline once it is agreed. The source of each
> section is in brackets.

## Note block (top of the page)

- Draft status and date.
- **Decided:**
  - from page 1: CPU first with GPUs in view; MPI across nodes (domain
    decomposition) as the scale target;
  - QM and ML regions are fixed at setup;
  - the engine places link atoms.
- **Carried over from the approved page 2 (2026-12-02):**
  - a shared, read-only topology;
  - interleaved coordinates;
  - one vector per term, of small structs;
  - members listed once, for MPI;
  - public data for passive structs.

## Adopted from earlier pages

- Page 1: the scope, and the use-case table's "Data" column. That column is
  the list of things this page's tentative design must serve.

## Introduction

- What step 1 needs: the data every later step reads or writes, designed now
  so that no later step retrofits it.
- Diagram:
  1. the input becomes the **topology**, as read;
  2. **builders** annotate it;
  3. the **MM parameter builder** compiles the annotations into the **MM
     Hamiltonian parameters**, which are stored in the **Hamiltonian**;
  4. the providers read those parameters;
  5. each system has its own **state**, and a protocol sets the state's control
     values.

## Sections (the considerations), in order

1. **What a system is: topology, Hamiltonian and state.** [page 2 §1, page 4 §1]
   - Options:
     - A: one object holds everything;
     - B: topology plus state (the approved page 2);
     - C: three parts:
       - the topology is the input as read;
       - the Hamiltonian holds the builders, the MM Hamiltonian parameters, the
         providers, the weights and the control variables it declares;
       - the state.
   - The table of which data goes in which part.
   - Suggested: C. B is C for a run without model differences.

2. **Coordinates, velocities and forces.** [page 2 §2, approved; one option
   added 2026-12-05 from the Gemini example]
   - Options:
     - A: separate x, y, z arrays (SoA);
     - B: interleaved (approved);
     - C (new): interleaved in the state, plus a kernel-owned packed copy (x, y,
       z, type or charge in 32-byte records), refreshed each step as derived
       data.
   - Suggested: B, with C added later inside the nonbonded kernel if a
     benchmark shows a gain.

3. **The topology's layout.** [page 2 §3, approved, unchanged] One vector per
   term, of small structs, plus a list of what the topology as read holds (the
   parm7 sections).

4. **Control variables: what λ is.** [page 4 §1]
   - The Hamiltonian declares the control variables and holds the rules that
     read them.
   - The state holds their values.
   - What a protocol does with them goes on the ensembles page.

5. **Where the parameters actually used live.** [page 4 §3 masking, and the
   builder design of 2026-12-04]
   - Cases: the MM terms QM/MM removes and the charges it zeroes, an alchemical
     end state, REST2 scaling, PITI.
   - Options:
     - A: sander edits the topology in place;
     - B: the topology as read, with kernels testing flags;
     - C: builders write the MM Hamiltonian parameters, which are stored in the
       Hamiltonian;
     - D: subtract.
   - Only the data part of page 4's cost discussion stays here (the
     vectorization table; linear λ needs only U₀ and U₁). The tandem neighbor
     lists go to the parallelization page, and the two charge sets in one pass
     go to the PME page.
   - Suggested: C. The stored output records what changed, and the recipe is
     kept: each rank rebuilds the output, and so do restarts; it also records
     provenance.

6. **How builders work together.** [new; the operator, 2026-12-04]
   - Options:
     - A: annotate in the topology's index space, then compile once;
     - B: keep the same shape (zero terms, never erase them);
     - C: index maps;
     - D: a fixed order.
   - Suggested: A. The annotations double as a debugging record: which builder
     changed which term, printable or written to a file.

7. **End states that differ in atoms.** [page 4 §2, data part]
   - Several end states in one topology (transformation graphs). Options:
     - A: two end states per topology;
     - B: every end state of the graph in one topology.
   - Suggested: B.
   - Whether end states are mixed in one system or in two is an energy question,
     so it goes to the energy page.

8. **Parameter-interpolated end states (PITI).** [page 4 §2, data part]
   - The parameter path is a builder output in the Hamiltonian. The parameter
     view is in the state, as derived data.
   - The perturbed terms get their own type entries in the MM Hamiltonian
     parameters, not in the topology.
   - The kernel variants and the parameter sums go to the energy page.

9. **Particles that QM/MM adds or treats differently.** [page 4 §3]
   - Virtual sites are topology particles.
   - Link atoms belong to the Hamiltonian's QM/MM coupling.
   - Constraints are settings (the details are on the integrators page).
   - Suggested: particles in the topology, model differences in the
     Hamiltonian.

10. **Several systems per rank, and replicas.** [page 2 §1, page 4 §6]
    - Systems share parts through `shared_ptr<const>`, and a group holds a list
      of systems.
    - How many ranks a group gets is decided on the parallelization page.

11. **What an evaluation produces, and the two evaluation slots.** [page 1
    introduction, page 4 §4, page 5 §5]
    - An evaluation produces:
      - energies per provider (for TI, FEP, MBAR and dU/dλ);
      - forces;
      - the virial, when asked;
      - φ at selected atoms (for PITI and the QM embedding).
    - Options:
      - A: one result per state, with trials overwriting it;
      - B: two slots per state, the committed one and a trial (for replica
        exchange and the MC barostat).
    - Suggested: B. The plugin's side of the slots goes on the plugin page.

12. **Broadcasting with MPI: members listed once.** [page 2 §4, approved]
    - Adds the rule for derived data: the MM Hamiltonian parameters, the
      parameter views and the neighbor lists are rebuilt on each rank and never
      sent.
    - This stays here, not on the parallelization page as my earlier table
      said, because it shapes every structure in the tentative design.

13. **Atom indices when the atoms are divided among ranks.** [new decision,
    2026-12-05, prompted by the Gemini example's local re-sort]
    - Under domain decomposition a rank holds its own atoms, then ghost copies,
      and re-sorts its own atoms at every rebuild. Anything indexed by local
      position must be rebuilt with them.
    - Options:
      - A: replicated data (every rank holds every atom in topology order);
      - B: global ids in the shared data (topology, MM Hamiltonian parameters);
        each rank derives its local atom arrays, a global-to-local map and
        local term lists, rebuilt at each migration;
      - C: terms travel with their atoms between ranks.
    - Suggested: B, with the identity mapping (every atom owned, no ghosts) as
      the first implementation. Kernels only ever see local indices.
    - The communication itself goes to the parallelization page.

14. **Private members or public data.** [page 2 §5, approved, unchanged]

## Tentative design (bottom of the page)

- A diagram: a run holds groups, and a group holds systems. Each system:
  - a shared topology;
  - a shared Hamiltonian;
  - its own state: coordinates, control values, a parameter view, a neighbor
    list and two evaluation slots.
- One listing, in this order:
  1. `Topology`, as read:
     - particles (name, atomic number, mass, charge, type);
     - virtual-site frames;
     - one vector per term (bonds, angles, dihedrals, 1-4 pairs, CMAP);
     - type tables, the LJ table, exclusions, molecules, named selections;
     - `members()` for broadcast.
  2. `Annotations`: tags on terms, charge sets, parameter overrides and paths.
     Each entry names the builder that wrote it.
  3. `Builder`, and the MM parameter builder (the compile step).
  4. `MmParameters`, the MM Hamiltonian parameters: blocks of terms, charge
     sets, the LJ table and exclusions. Each rank derives them.
  5. `Weight`, `ControlId`, and the control-variable declarations.
  6. `ForceProvider` (an outline) and `ProviderUse` (selection, replaced terms,
     weight, task, device).
  7. The QM/MM coupling (link atoms, embedding), and restraints.
  8. `Hamiltonian`.
  9. `State`: coordinates, velocities, box, temperature, time, control values.
     Derived: the parameter view and the neighbor list.
  10. `Evaluation` and its two slots.
  11. `System`, `Group`, `Run`.
- **Each use case on this design:** one row per row of page 1's table, naming
  the members it uses. This is the check that the design is general enough.
- **What the later pages fill in:**
  - the ForceProvider interface and the plugin boundary (the energy and plugins
    page);
  - communicators, the groups' rank ranges, and tasks (parallelization);
  - the neighbor-list format (neighbor lists);
  - the PME request and its charge sets (PME);
  - protocols (ensembles);
  - constraints (integrators).

## What moves from page 4 to later pages, not to this page

- One system or two for end states, and what replica exchange and free-energy
  methods require: the energy page.
- Groupfiles and the input format: the inputs page.
- Rank groups and tasks: the parallelization page.
- The parallel and PME parts of the MM → QM/MM cost tables: the
  parallelization and PME pages.

## Size

The approved page 2 has 819 lines. With page 4's data parts and the tentative
design, the new page will be about 1300 to 1600 lines, trimmed where the
listing at the bottom makes a snippet redundant.
