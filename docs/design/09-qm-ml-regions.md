# 9. QM and ML regions: coupling, several regions, and long-range electrostatics

> **Incomplete: not ready for discussion.** This page is a draft placeholder
> (marked 2026-12-07). It keeps its material in one place until the page is
> rewritten in the current page form ([how the pages are written](HOW_TO_WRITE.md)).
> Its contents are unfinished and may disagree with pages 1–3.

> **Old page numbers.** This page has not yet been rewritten for the new
> page order ([page 1, the development order](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps)). Until 2026-12-05 it was page 7.
> Page numbers in its text are the old ones: old page 3 is now
> [page 4](04-files-input-python.md), old page 4 is
> [kept as a source](earlier/README.md), and old page 7 is now
> [page 9](09-qm-ml-regions.md). The links point to the right files.

> **Draft (2026-12-02), new page format.** Merged on 2026-12-02 from three
> earlier pages: regions and coupling schemes, several QM regions and
> polarizable force fields, and long-range electrostatics with QM and ML
> regions. Builds on [old page 4](earlier/old-04-input-file-format.md), where a system's
> energy model is its **Hamiltonian**: a list of force providers, each with a
> selection, the MM terms it replaces, a weight and a rank task; and on
> [page 5](05-plugins-mpi-and-library-versions.md) (fragments, requests,
> tasks, capabilities).
> **Decided:**
> - electrostatic embedding, additive, ONIOM possible;
> - everything that can run on the GPU runs there;
> - regions are fixed at setup;
> - the engine places link atoms (operator, 2026-12-01);
> - long range (operator, 2026-11-30): both Ewald-type and cutoff embedding,
>   chosen per run; support the composite Ewald method; support a COSMO-like
>   surface of point charges that projects the long-range potential onto
>   charges around the QM region, because that works with most external QM
>   packages.

1. [Regions and couplings as providers](#1-regions-and-couplings-as-providers)
2. [Additive and subtractive composition](#2-additive-and-subtractive-composition)
3. [Force composition: who writes which forces, in which order](#3-force-composition)
4. [Placement on devices](#4-placement-on-devices)
5. [What fixed regions buy](#5-what-fixed-regions-buy)
6. [One QM region in electrostatic embedding](#6-one-qm-region-in-electrostatic-embedding-decided) (decided)
7. [Link atoms](#7-link-atoms-decided) (decided)
8. [Several QM regions, or a polarizable force field](#8-several-qm-regions-or-a-polarizable-force-field)
9. [Long-range electrostatics: the supported routes and what crosses the plugin interface](#9-long-range-electrostatics-the-supported-routes)
10. [The step schedule: can PME and QM overlap?](#10-the-step-schedule)
11. [ML regions](#11-ml-regions)
12. [Which long-range route first](#12-which-long-range-route-first)

Each option has **Benefits**, **Limitations** and **Performance** lists and
each decision ends with a **suggested choice** for discussion. Code samples
are illustrations in modern C++ (C++20), not proposed code.

## Introduction

The point of the rewrite is a fresh code base for GPU acceleration, QM/MM,
ML models, and **composite systems**: several MM, QM and ML regions in one
simulation, interacting with each other. The original guidelines asked for
separate index lists for QM atoms, boundary MM atoms and link atoms (so that
nothing copies the whole system), and for explicit accumulation semantics:
every array that receives forces or energies must say whether it is
overwritten (`=`) or added to (`+=`), especially where QM/MM forces add onto
MM forces.

Earlier drafts described a composite system as a graph of regions and
couplings. Page 4 gives that graph a concrete form:
- a **region** is a selection with a provider that computes it;
- a **coupling** is the set of MM terms a provider replaces, together with
  what its request carries (embedding charges, page 5).

```mermaid
flowchart LR
    S[("State<br/>xyz, box, λ")]
    subgraph H["Hamiltonian (one system)"]
        P1["MM kernels<br/>all particles, minus replaced terms<br/>weight 1, task 'mm', GPU"]
        P2["QM plugin<br/>active site + link atoms<br/>replaces its MM terms<br/>weight 1, task 'qm', CPU"]
        P3["ML plugin<br/>ligand<br/>replaces its MM terms<br/>weight 1, task 'mm', GPU"]
    end
    E[("Evaluation slot<br/>energy, per-provider energies,<br/>force array")]
    S --> P1 & P2 & P3
    P1 -->|"+= w·F"| E
    P2 -->|"+= w·F on QM atoms<br/>and embedding charges"| E
    P3 -->|"+= w·F"| E
```

Three questions follow from that form, and the page takes them in order:

- **Composition** (sections 1–5): how the coupling schemes are written as
  providers, how forces from several providers are combined, and where
  providers run.
- **Several QM regions and polarizable force fields** (sections 6–8): for one
  QM region in a fixed-charge force field, one QM calculation per step is
  self-consistent. With several QM regions, or a polarizable force field, the
  pieces polarize each other. The choice of scheme decides what a QM plugin
  must offer, and whether several QM regions can run at the same time on
  their own rank tasks (page 4).
- **Long-range electrostatics** (sections 9–12): in a periodic box, PME splits
  the Coulomb sum into a short-range real-space part and a smooth long-range
  part on an FFT grid. PME needs fixed charges at the moment it runs. A QM
  region's charge distribution is not fixed: it responds to the potential it
  feels, which includes the periodic environment and its own images. Which
  routes to support is decided. What remains is a design question: each route
  asks something different of a QM plugin and of the step schedule.

## 1. Regions and couplings as providers

The coupling schemes, written as providers:

| Scheme | Provider for the inner region | Replaced MM terms | Request carries |
|--------|------------------------------|-------------------|-----------------|
| Mechanical embedding | QM/ML on the region, in vacuum | bonded terms inside the region; intra-region nonbonded | its atoms only |
| **Electrostatic embedding (decided)** | QM on the region + link atoms | the above, plus region–environment electrostatics | its atoms + embedding charges (page 6) |
| Polarizable embedding | QM + polarizable MM | as electrostatic | plus induced dipoles; an iteration (section 8) |

```cpp
// Electrostatic embedding of an active site, as page 4's provider uses.
const TermMask replaced = TermMask::bonded_within(site)
                        | TermMask::nonbonded_within(site)
                        | TermMask::electrostatics_between(site, everything_else);
h.providers.push_back({mm_kernels(), all, TermMask::except(replaced), Weight::constant(1), "mm"});
h.providers.push_back({qm_plugin("dftb"), site, replaced, Weight::constant(1), "qm"});
// Van der Waals between the site and its environment stays in the MM provider.
```

This replaces the earlier `Region` / coupling-edge objects. Nothing is lost:
- the region graph is the list of providers with their selections;
- each edge is a term mask plus what the request carries.

The index lists the guidelines asked for are the selections and the
embedding list, precomputed at setup (section 5).

### Suggested choice: express every coupling as providers with term masks

**Why:** it is the same structure page 4 uses for alchemical changes. One
mechanism covers composite systems, MM → QM/MM transformations and
subtractive layers (section 2). There is no separate region-graph type to
keep consistent with the Hamiltonian.

## 2. Additive and subtractive composition

**Decided:** additive composition, with the flexibility to implement ONIOM.
With weighted providers, the flexibility costs nothing: subtractive
composition is just a provider with weight −1.

```cpp
// Additive (decided default): E = E_MM(outer, masked) + E_QM(inner, embedded)
// Subtractive (ONIOM):        E = E_low(real) + E_high(model) - E_low(model)
h.providers.push_back({mm_kernels(),    all,   TermMask::all(), Weight::constant(+1), "mm"});
h.providers.push_back({qm_plugin("hf"), model, TermMask::none(), Weight::constant(+1), "qm"});
h.providers.push_back({mm_kernels(),    model, TermMask::none(), Weight::constant(-1), "mm"});
```

**Benefits**
- ONIOM needs no special code path: the same providers, weights and force
  accumulation.
- Mixed schemes (an ONIOM layer inside an additive QM/MM system) are lists of
  providers too.

**Limitations**
- Electrostatic embedding inside ONIOM layers, and link-atom projection of
  the three gradients, need care. That is a property of ONIOM, not of this
  structure.

**Performance**
- The low-level calculation on the model system is an extra MM evaluation of
  a few atoms: negligible next to the high-level one.

### Suggested choice: weights that may be negative; ONIOM as three providers

**Why:** it keeps the decided additive default and makes ONIOM a matter of
input, which is the flexibility the decision asked for.

## 3. Force composition

**The decision:** several providers produce forces for the same particles.
Who writes into which array, with `=` or `+=`, and in what order?

### Option A: each provider writes its own buffer; the engine sums them

```cpp
std::vector<std::vector<double>> per_provider(h.providers.size(),
                                              std::vector<double>(3 * n, 0.0));
for (std::size_t p = 0; p < h.providers.size(); ++p)
    h.providers[p].evaluate(top, state, per_provider[p]);         // writes with =
sum_weighted(per_provider, weights(h, state.lambda), eval.force);
```

**Benefits**
- Each provider's forces are kept separately, which helps debugging and
  per-provider analysis.

**Limitations**
- A full-size force array per provider, mostly zeros for a small QM region.

**Performance**
- One extra pass over 3n numbers per provider per step, and memory per
  provider. For many providers or large systems that is a real cost on a GPU.

### Option B: every provider adds its weighted forces into the slot's one buffer

```cpp
eval.zero();                                                   // the ONLY "="
for (const auto& use : h.providers)                            // input order
    use.provider->accumulate(top, state, use.weight(state.lambda), eval);   // += w·F
spread_virtual_site_forces(top.virtual_sites, eval.force);     // page 4, once
```

The rule is written once: an evaluation slot is zeroed at the start of an
evaluation, and every provider only ever adds, already multiplied by its
weight. A provider on another task (a QM plugin) returns its forces on its
own particles. The MM task's root adds them in the same input order.

**Benefits**
- One force array per evaluation slot (page 4 already has two slots).
- The accumulation semantics the guidelines asked for are one rule for the
  whole engine: zero once, then `+=`.
- A fixed order of addition makes results reproducible for a given task
  layout.

**Limitations**
- Per-provider forces are not kept. Per-provider *energies* are kept (TI,
  FEP and MBAR need them), and a debug option can enable option A.

**Performance**
- No extra arrays and no summing pass. Small providers touch only their own
  particles' forces.

### Suggested choice: option B, with option A as a debug mode

**Why:** it is the fastest and the simplest rule to state. The only reason
for per-provider force buffers is debugging, which a build or run option can
serve.

## 4. Placement on devices

**Decided:** if everything can run on the GPU, everything runs on the GPU.
What runs on the CPU is what can't run on the GPU, or what the input says to
run there.

Placement is therefore a property of each provider use, set by the input with
a default of "GPU if the provider supports it" (a capability, page 5):

```json
{ "method": "qm", "plugin": "orca", "selection": "site", "device": "cpu", "task": "qm" }
```

**Benefits**
- No placement logic to invent; the decision is followed literally.

**Limitations**
- A CPU provider in a GPU run needs the coordinates downloaded and its forces
  uploaded every step.

**Performance**
- The GPU state stays on the device. Only the CPU provider's particles move
  each step, and a QM provider on its own task (page 4) overlaps with the GPU
  MM work, so its transfer cost hides behind the QM calculation.

### Suggested choice: per-provider device in the input, default from the capability

**Why:** it is the decision as stated, made concrete in the one place
(the provider use) that already holds a provider's other settings.

## 5. What fixed regions buy

**Decided:** regions are fixed at setup for the whole run. Everything derived
from them can be computed once:
- term masks;
- per-particle region indices for per-provider energy accumulation;
- the lists of bonded terms each provider owns;
- link-atom definitions.

```cpp
struct ProviderSetup {                 // built once at setup, read-only afterwards
    std::vector<std::int32_t> bond_terms, angle_terms, dihedral_terms;   // owned terms
    std::vector<std::uint8_t> particle_flag;      // in this provider's selection?
    std::vector<LinkAtom>     links;              // engine-placed (section 7)
};
```

**Performance**
- No membership tests in inner loops. Each kernel iterates over the term
  list it owns, built once.
- The embedding list still changes as atoms move (page 6), but it is rebuilt
  with the neighbor list, not every step.

## 6. One QM region in electrostatic embedding (decided)

**Electrostatic embedding** (decided) means the QM code solves for its
electrons in the electrostatic potential of everything outside it. It
computes its own energy and its interaction with that external potential.
For one QM region the exchange with the engine is well understood:

| The QM plugin receives | The QM plugin returns |
|------------------------|-----------------------|
| its atoms' coordinates, plus the link atoms the engine placed (decided, section 7) | the energy: QM self-interaction plus interaction with the external potential |
| the nearby MM point charges and their positions | forces on the QM atoms |
| a description of the long-range potential (section 9) | forces on those nearby MM charges |

The long-range, periodic part of the external potential can reach the QM code
in two ways, both decided for support and explained in section 9: a surface
layer of point charges that the engine computes to reproduce the distant
potential, and composite Ewald, where the engine also provides an FFT grid of
"ambient potential" and the QM code returns its density on a grid. Page 5's
request already carries both.

With **one** QM region in **fixed-charge** MM, nothing more is needed: the MM
charges do not respond to the QM region, so a single QM calculation per step
is self-consistent.

## 7. Link atoms (decided)

When a covalent bond crosses from a QM region into MM, the QM side is capped,
usually with a hydrogen **link atom**. **The engine places the link atoms,
not the QM plugin** (operator, 2026-12-01: "The engine does the link atom
assignments, not the QM region. Everyone knows that."). The plugin receives
them with its own atoms, and the engine splits the forces on them back onto
the real atoms. The engine likewise hands the plugin the nearby MM charges at
their nearest periodic positions.

## 8. Several QM regions, or a polarizable force field

Two cases break the simplicity of section 6:

- **Several QM regions.** For example, two active sites, a ligand and a
  catalytic residue treated separately, or a QM solute plus QM solvent
  molecules. Each region's electrons respond to the other regions' charge
  density, and the other way round.
- **A polarizable force field.** The MM atoms carry induced dipoles (or Drude
  particles: charges on springs) that respond to the electric field around
  them, including the QM region's. The QM region in turn responds to those
  induced dipoles.

In both cases the pieces **polarize each other**: no single piece can be
computed once with the others held fixed and give the right answer. The
design question is how the pieces exchange their response, and therefore what
a QM plugin must be able to do beyond the one-region exchange of section 6.

The candidates the operator has raised:
- polarize each QM region by a fixed-charge analogue of the others;
- let the regions interact through exact atomic-orbital integrals (unclear
  when one region is *ab initio* and the other semiempirical);
- an interface that returns the Fock and overlap matrices for a given density,
  so one coordinator runs a single SCF in which each region is a diagonal
  block of a "super matrix";
- subtractive layers (ONIOM).

```mermaid
flowchart LR
    subgraph eng["Engine"]
        MM["fixed MM charges<br/>+ long-range potential"]
        POL["polarizable MM<br/>(induced dipoles)"]
    end
    QR1["QM region 1<br/>(e.g. DFT)"]
    QR2["QM region 2<br/>(e.g. semiempirical)"]
    MM -->|"potential"| QR1 & QR2 & POL
    QR1 <-->|"?"| QR2
    QR1 <-->|"?"| POL
    QR2 <-->|"?"| POL
```

The arrows marked "?" are the question: what passes along them, and who runs
the loop until everything agrees. Mutual polarization also interacts with the
evaluation slots of page 5: an outer loop that converges several regions must
do so inside each slot.

### Option A: each region sees the others as fixed charges, iterated

Each QM region is polarized by a **fixed-charge analogue** of the other
regions: atomic point charges fitted to each other QM region's density (for
example Mulliken, CM5 or ESP-fitted charges), and the induced dipoles of the
polarizable MM. The engine loops: compute each region in the current charges
of the others, update the charges and dipoles, repeat until they stop
changing.

```cpp
std::vector<Charges> q = initial_guess(regions);       // one set per QM region
for (int it = 0; it < max_outer; ++it) {
    double change = 0.0;
    for (std::size_t k = 0; k < regions.size(); ++k) {
        QmInput in = base_input(state, regions[k]);    // MM, long range (section 9)
        for (std::size_t m = 0; m < regions.size(); ++m)
            if (m != k) in.charges.append(q[m]);       // other QM regions as charges
        in.dipoles = polarizable.induced_dipoles();    // polarizable MM
        QmResult r = regions[k].plugin.eval(in);       // also returns fitted charges
        change = std::max(change, max_diff(q[k], r.charges));
        q[k] = r.charges;
    }
    polarizable.update_dipoles(state, q);              // MM responds to the QM charges
    if (change < tol) break;
}
```

**Benefits**

- Works with any QM plugin that accepts point charges (and dipoles) and
  returns fitted atomic charges. That is most external packages.
- Mixing an *ab initio* region and a semiempirical one raises no special
  problem: they meet only through charges.
- The regions' calculations within one pass are independent, so they can run
  at the same time on different rank groups
  ([page 5](05-plugins-mpi-and-library-versions.md#7-tasks-that-share-ranks)).
- A polarizable force field fits the same loop as one more participant.

**Limitations**

- Point charges are an approximation of a density; at short distances
  between regions the error grows. There is no exchange or charge transfer
  between regions.
- An outer loop of full QM calculations per step: several SCFs per region per
  step unless the charges are extrapolated from previous steps.
- Correct forces need care: if the charges depend on the density, the forces
  include the response of the charge model, or the scheme must be written so
  that this term vanishes. An unconverged outer loop gives energy drift.

**Performance**

- Each outer iteration is a full SCF per region, so the cost is several QM
  calculations per region per step, reduced by extrapolating the charges from
  earlier steps.
- Within a pass the regions are independent: with each region on its own rank
  task (page 4), they run at the same time, and an outer iteration costs as
  much as the slowest region.
- Only charges (and dipoles) move between tasks, a few numbers per atom.

### Option B: regions interact through exact integrals

The regions' densities interact directly, through two-electron integrals
between the atomic orbitals of one region and the other's, not through fitted
charges.

```cpp
// Each region exposes its basis and converged density; a coupling term
// computes their Coulomb interaction exactly.
for (int it = 0; it < max_outer; ++it) {
    for (auto& k : regions) {
        k.external_density = other_densities(regions, k);   // basis + density matrix
        k.plugin.scf(k);                                    // field of the others' densities
    }
    if (converged(regions)) break;
}
double e_coupling = coulomb_between(regions[0].basis, regions[0].P,
                                    regions[1].basis, regions[1].P);
```

**Benefits**

- Exact electrostatics between regions, including at short range.
- A natural route to adding exchange or charge transfer between regions later.

**Limitations**

- Every pair of regions needs integrals between their bases. That works when
  both regions use the same kind of method. **It is not clear what the
  integrals mean when one region is *ab initio* and the other is
  semiempirical**: semiempirical methods use their own model integrals over a
  minimal valence basis, not true integrals over a common basis.
- The plugin interface must carry basis sets and density matrices, and some
  code must compute the cross-region integrals: a large interface that ties
  plugins closely to each other.
- Still an outer loop over regions.

**Performance**

- Cross-region integrals cost far more than point-charge interactions, and
  basis sets and density matrices must move between regions each outer
  iteration: large messages when the regions are on different tasks.
- Still an outer loop of full SCFs.

### Option C: one SCF over a "super matrix"

Each QM plugin offers a lower-level service: **given a density matrix, return
its Fock (Hamiltonian) and overlap matrices**. A separate coordinator plugin
then runs a single SCF for the whole system. Each QM region is one diagonal
block of a system-wide "super matrix"; the coupling between regions goes in
the off-diagonal part, or as a potential added to each block.

```cpp
// The QM plugin's extra capability (C view types as on page 5).
//   int qm_fock(void* h, const double* P, double* F, double* S, double* E);
SuperMatrix F, S, P = initial_density(regions);       // block-diagonal layout
for (int it = 0; it < max_scf; ++it) {
    for (auto& k : regions)
        k.plugin.fock(P.block(k), F.block(k), S.block(k));  // each region's block
    add_interregion_coupling(F, P, regions);          // potential from other blocks
    add_polarizable_mm(F, polarizable);               // optional, same loop
    P = diis.step(F, S);                              // one SCF, one convergence test
    if (diis.converged()) break;
}
for (auto& k : regions) k.plugin.gradient(P.block(k), state.f);  // forces at the end
```

**Benefits**

- One self-consistent loop for everything: mutual polarization is converged
  together, not by an outer loop around separate SCFs.
- The coordinator, with its DIIS and convergence logic, is written once and
  shared by all QM methods.
- Leaves room for richer coupling later (off-diagonal blocks for charge
  transfer).

**Limitations**

- A much deeper plugin interface: Fock, overlap and density matrices (sizes
  grow as the square of the basis), possibly on the GPU, and a gradient call
  that takes a density from outside.
- Many external QM packages do not expose "build the Fock matrix for this
  density" as a callable function.
- The coupling between blocks of different methods still needs a definition
  (the same open point as option B, moved into `add_interregion_coupling`).

**Performance**

- One SCF loop instead of an outer loop around several, which usually means
  fewer Fock builds in total.
- Every SCF iteration gathers each region's Fock and overlap blocks to the
  coordinator: matrices growing with the square of each basis, every
  iteration. Across tasks or nodes, that communication can dominate.
- The regions can't run independently; they move in lockstep with the
  coordinator.

### Option D: subtractive layers (ONIOM)

ONIOM computes the whole system at a low level and corrects a model region at
a high level: E = E<sub>high</sub>(model) + E<sub>low</sub>(real) −
E<sub>low</sub>(model). Several layers nest inside each other rather than
sitting side by side. The decided design is additive but requires that
ONIOM remain possible (section 2).

```cpp
// Each term is an ordinary, independent calculation.
double E = high.energy(model_system)
         + low.energy(real_system)
         - low.energy(model_system);
// forces: the same combination of the three gradients, with link-atom projection
```

**Benefits**

- Any combination of methods; every plugin stays a black box.
- Well established, with known behavior.

**Limitations**

- Needs extra calculations (the low level on the model system).
- Electrostatic embedding inside ONIOM, and periodic boundaries, need extra
  care (how the layers see each other's charges).
- Fits nested layers better than several separate regions side by side.

**Performance**

- Three independent calculations per step, which can run at the same time
  on separate tasks; the low-level model calculation is usually cheap.

### Option E: several strategies, chosen per run

The interface could offer layers of capability, reported through the
capability query
([page 5](05-plugins-mpi-and-library-versions.md#6-how-a-plugin-reports-what-it-supports)):

- **Required:** point charges (and dipoles) in; energy, forces and fitted
  charges out. Enough for one region, for option A and for option D.
- **Optional:** the ambient-potential grid in and the density grid out
  (composite Ewald).
- **Optional:** Fock and overlap for a given density (option C).

**Benefits**: every plugin works at the required level; plugins that can do
more get the better schemes.

**Limitations**: more code paths to test; results depend on which level each
plugin supports, so mixing plugins needs clear rules about which scheme a run
uses.

**Performance**

- Each run pays only for the scheme it uses; the capability report decides
  at setup, so nothing is checked per step.

### Suggested choice: option E, built in the order A and D first, C later as an optional capability

**Why:**
- **The required tier (option A, and ONIOM as option D) works with every
  external QM package** that accepts point charges and returns fitted
  charges. It also runs several regions at the same time on separate rank
  tasks, which fits page 4's process mapping.
- **Option C (one SCF over a super matrix) is the physically better scheme**
  for strongly coupled regions. It needs a Fock-for-density service that few
  external packages offer, so it belongs as an optional capability, first for
  QM codes we control (for example the engine's own semiempirical methods).
- **Option B (exact integrals) is left out for now.** Its meaning across
  *ab initio* and semiempirical methods is the open problem, and option C can
  absorb a defined coupling later.

The outer loop of option A runs inside one evaluation slot (page 5): a trial
evaluation converges its own charges and commits them only if accepted.

## 9. Long-range electrostatics: the supported routes

The decided routes, and what each one asks of the QM provider:

```mermaid
flowchart TB
    S[("State")]
    PME["MM PME<br/>(grid + FFT)"]
    subgraph ROUTES["What the QM provider receives (page 5's request)"]
        R1["cutoff: nearby MM charges"]
        R2["surface: nearby charges +<br/>a surface layer reproducing<br/>the long-range potential"]
        R3["composite Ewald: nearby charges +<br/>the ambient-potential grid"]
    end
    QM["QM plugin"]
    S --> PME
    PME -->|"long-range potential"| R2 & R3
    R1 & R2 & R3 --> QM
    QM -->|"energy, forces on QM atoms<br/>and embedding charges"| F[("force += ")]
    QM -->|"composite Ewald only:<br/>density on the grid"| PME
```

| Route | Request carries (page 5) | Plugin must | Works with |
|-------|--------------------------|-------------|------------|
| **Cutoff** (smoothed) | MM charges within the cutoff, smoothly switched | accept point charges | almost every QM package |
| **Surface charges** (COSMO-like) | nearby MM charges plus a surface layer the engine fits to the long-range potential | accept point charges | almost every QM package |
| **Composite Ewald** | nearby MM charges plus the ambient-potential grid (B-spline lookup) | add the grid potential to its core Hamiltonian (integrated on its quadrature grid); return its density on the engine's grid | QM codes that implement the grid exchange (a capability) |

The two routes that carry the long-range part, in more detail:

- **A surface layer of point charges.** The engine computes a layer of point
  charges around the QM region, chosen so that inside the region they
  reproduce the potential of the distant and periodic charges (a COSMO-like
  surface). The QM code sees only point charges, so **any external QM package
  that accepts point charges works unchanged.**
- **Composite Ewald.** The QM code is embedded in nearby point charges as
  usual, and the engine also provides an FFT grid of **ambient potential**:
  the long-range potential, which can be looked up anywhere in space by
  cardinal B-spline interpolation of the grid.
  - An *ab initio* QM code integrates that potential on a molecular
    quadrature grid, as DFT does for exchange-correlation. Unlike the
    exchange-correlation term, it does not change during the SCF: it is a
    fixed addition to the **core Hamiltonian** (the one-electron part of
    the Fock matrix).
  - For the forces, the QM code evaluates its charge density on the engine's
    grid using cardinal B-splines. The engine transforms that density grid
    into force corrections on the MM atoms.
  - This needs a QM code that can take a grid potential and give back its
    density on a grid, so it is a deeper interface than point charges.

```cpp
EvalRequest req = make_request(system, fragment, slot);
req.embed = nearby_mm_charges(system, fragment, run.qm_cutoff);   // page 6
switch (run.long_range) {
    case LongRange::Cutoff:
        smooth_switch(req.embed, run.qm_cutoff);                   // no jumps at the cutoff
        break;
    case LongRange::SurfaceCharges:
        append(req.embed, surface_layer(pme, system, fragment));  // fitted to the long-range potential
        break;
    case LongRange::CompositeEwald:
        req.ambient_grid = pme.ambient_potential_view(system);    // read-only view
        break;
}
qm.eval(req, result);
if (run.long_range == LongRange::CompositeEwald)
    pme.add_forces_from_density(result.density_grid, eval.force);   // += on MM atoms
```

Because the composite Ewald potential is a **fixed** addition to the core
Hamiltonian, the plugin needs no call back into the engine during its SCF:
one request in, one result out, as for the other two routes.

### Suggested choice: one request type for all three routes; the route is chosen per run and checked against capabilities

**Why:** the decision asked for a per-run choice. Putting all three in one
request keeps one plugin interface: point charges always, the ambient grid
when the plugin reports it can use it. A run that asks for composite Ewald
with a plugin that can't do it is refused at setup.

## 10. The step schedule

**The decision:** does long-range embedding force PME and the QM calculation
to run one after the other?

### Cutoff and surface charges

**Benefits**
- The QM request needs only positions and charges (the surface layer is
  fitted from the MM-only long-range potential), so MM PME and QM run at the
  same time on their own tasks (page 4).

**Limitations**
- The surface layer depends on the MM potential, so the surface fit runs
  after (or as part of) the MM reciprocal step.

**Performance**
- Step time is about max(MM, QM) when the tasks are separate. QM usually
  dominates.

### Composite Ewald

**Benefits**
- The full periodic environment, as in sander's QM/MM-Ewald, without a
  per-SCF-iteration exchange with the engine.

**Limitations**
- The ambient grid must exist before the QM call, and the QM density must
  come back before the MM forces are complete.

**Performance**
- The order becomes: MM PME → QM → density-to-force step. The QM call still
  overlaps the MM real-space and bonded work, but not all of PME.
- Moving the grid to the QM task each step is a 3D array per step; for a 64³
  double grid that is 2 MB, small next to a QM step.

### Suggested choice: accept the ordering for composite Ewald, overlap fully otherwise

**Why:** it is inherent to the method. The schedule simply orders the PME
reciprocal step before the QM call when composite Ewald is chosen. The
cheaper routes keep full overlap.

## 11. ML regions

Many ML potentials carry no charges and act only within their own cutoff:
mechanical embedding (section 1). Others predict geometry-dependent atomic
charges, which can enter long-range electrostatics like any charges, provided
the derivative of the charges with respect to positions reaches the forces.

**Suggested choice:** an ML plugin that predicts charges reports it as a
capability and returns the charges (and their contribution to the forces).
The engine then includes them in PME like MM charges. Otherwise ML regions
use mechanical embedding.

## 12. Which long-range route first

**Suggested order:**
1. cutoff;
2. surface charges;
3. composite Ewald.

**Why:**
- **The first two need only point charges,** which every external QM package
  accepts. They keep full MM/QM overlap.
- **The surface layer delivers long-range electrostatics without plugin
  changes,** which is the reason given for supporting it.
- **Composite Ewald needs the grid capability in the plugin,** so it arrives
  with the first QM code that implements it.

## What else it affects

- [Old page 4](earlier/old-04-input-file-format.md): providers, term masks, weights, tasks;
  virtual-site force spreading; the long-range route is a run setting of the
  QM provider; each QM region is a provider with its own selection and task,
  so option A of section 8 lets regions run at the same time on separate rank
  tasks.
- [Page 5](05-plugins-mpi-and-library-versions.md): requests carry embedding
  charges, the ambient grid and the returned density grid; device support,
  "composite Ewald", "predicts charges" and the capability layers of section 8
  are capabilities; how matrices, grids and charge lists cross the boundary
  is decided there; option C of section 8 needs the coordinator to gather
  every region's block each SCF iteration.
- [Page 6](06-neighbor-lists.md): the embedding list and the nearby-charge
  list; which MM charges count as "nearby" uses the engine's neighbor list.
