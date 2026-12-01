# 7. Regions and how they couple

Survey questions: **Q3** (coupling schemes), **Q5** (regions on different
devices), **Q6** (regions that change during a run).

## The concern, in the operator's words

The purpose of the rewrite, as the operator stated it (2026-11-29):

> The purpose of the rewrite is to create a fresh code base that better
> supports GPU acceleration, QM/MM, machine learning models, and composite
> systems composed of multiple MM, QM, and machine learning regions that can
> interact with each other.

And two of the original guidelines that touch regions directly:

> Maintain distinct index lists/masks for QM atoms, active/boundary MM atoms,
> and link atoms to avoid unnecessary full-system copies.

> **Explicit Accumulation Semantics:** Clearly document and name whether
> force/energy arrays are overwritten (`=`) or accumulated (`+=`), especially
> where QM/MM forces add onto classical MM forces.

## The problem in plain words

A **composite system** is one simulation in which different groups of atoms
are described by different models: most of the system by a classical MM force
field, an active site by a quantum (QM) method, perhaps a ligand or a solvent
shell by a machine-learning (ML) potential.

One way to describe such a system is a **region graph**:

- A **region** is a set of atoms with one model (MM, a QM method, an ML
  potential), its numerical precision, and the device it runs on.
- A **coupling** is an edge between two regions. It says how the two regions
  "see" each other.
- A **boundary** is the set of rules for covalent bonds cut between regions
  (link atoms, moved or removed charges, which MM bond terms are kept). How
  several QM regions and a polarizable force field see each other has its own
  page ([page 4](04-multiple-qm-regions.md)).

The common coupling schemes are:

| Scheme | What the QM/ML region sees of its surroundings | Data that must flow each step |
|--------|-----------------------------------------------|-------------------------------|
| Mechanical embedding | nothing; QM–MM interactions are plain MM terms | coordinates in, forces out |
| Electrostatic embedding | the MM point charges, inside its own Hamiltonian | also MM charges and positions in; forces on MM atoms out |
| Polarizable embedding | MM charges plus induced dipoles that respond to the QM region | also an iteration between the QM density and the MM dipoles |

Separately, the total energy can be **composed** in two ways:

- **Additive**: E = E_QM(inner) + E_MM(outer) + E_coupling(inner, outer).
- **Subtractive** (ONIOM style): E = E_MM(whole system) + E_QM(inner) −
  E_MM(inner). The low-level model sees everything; the high-level model
  corrects the inner part.

The architecture has to know which schemes it must support, because each one
needs different data to flow between regions, and because it decides who
writes into which force array, and in what order (**force composition**).

## The picture: one step in a three-region system

```mermaid
flowchart LR
    S["State<br/>(coordinates, box)"]
    subgraph regions["Regions"]
        MM["MM region<br/>(GPU)"]
        QM["QM region<br/>(CPU or GPU)"]
        ML["ML region<br/>(GPU)"]
    end
    C1{{"QM–MM coupling<br/>(electrostatic)"}}
    C2{{"ML–MM coupling<br/>(mechanical)"}}
    F[("Force buffer<br/>every term adds +=")]
    S --> MM & QM & ML
    MM -->|"MM charges,<br/>positions"| C1
    C1 -->|"external<br/>potential"| QM
    ML --- C2
    C2 --- MM
    MM -->|"+="| F
    QM -->|"+= on QM<br/>and MM atoms"| F
    ML -->|"+="| F
```

Each region computes its own energy and forces. A coupling decides what extra
input a region receives from its neighbour (for electrostatic embedding: the
MM charges) and which terms are left out elsewhere so nothing is counted twice.
All contributions are added into one force buffer.

The code sketches below are illustrations, simplified to show one idea; they
are not proposed code.

## Coupling schemes (Q3)

Q3 is an open question: which schemes are needed first, and which can come
later. The main possibilities, as they would look in the code:

### Mechanical embedding

The QM or ML model computes its region in vacuum. QM–MM electrostatics and van
der Waals interactions are ordinary MM terms with the QM atoms' MM charges.

```cpp
struct Region {
    std::string          name;
    std::vector<int>     atoms;     // indices into the State arrays
    std::unique_ptr<Model> model;   // MM, QM or ML behind one interface
};

void step_forces(const State& s, std::vector<Region>& regions, Forces& f) {
    f.zero();
    for (auto& r : regions)
        r.model->accumulate_forces(s, r.atoms, f);   // vacuum energy, +=
    // QM–MM and ML–MM pairs are part of the MM nonbonded list:
    mm_nonbonded.accumulate_forces(s, cross_region_pairs, f);
}
```

**Benefits**

- Simplest data flow: every model sees only its own atoms.
- Works with any QM or ML model, including ML potentials trained in vacuum.
- No new interface beyond "coordinates in, energy and forces out".

**Limitations**

- The QM electrons are not polarized by the environment, which is poor for
  reactions in enzymes or charged active sites.
- The QM atoms need MM charges, which may not suit the chemistry being
  studied (charges change as bonds break).

### Electrostatic embedding

The MM charges enter the QM Hamiltonian (or the ML model's input) as an
external potential. The QM calculation then returns forces on the MM atoms as
well as on its own atoms.

```cpp
struct EmbeddingInput {                // built by the coupling each step
    std::vector<int>    mm_atoms;      // MM atoms within the embedding range
    std::vector<double> mm_charge;     // their charges (e)
    std::vector<double> x, y, z;       // their positions (Å)
};

void QmMmCoupling::accumulate_forces(const State& s, Forces& f) {
    EmbeddingInput in = gather_mm_charges(s, qm_region, cutoff);
    // QM sees the MM charges; it returns forces on QM atoms AND on in.mm_atoms
    qm->accumulate_forces(s, qm_region.atoms, in, f);
    // the MM nonbonded list must skip QM–MM Coulomb pairs (already in QM)
    mm_nonbonded.exclude_coulomb(qm_region.atoms);
}
```

**Benefits**

- The standard for QM/MM in biomolecules; sander's QM/MM works this way.
- The QM region responds to its environment (polarization, field effects).

**Limitations**

- More data crosses the interface each step (charges and positions of nearby
  MM atoms), and forces come back on atoms the QM code does not own.
- The MM side must leave out exactly the interactions the QM side includes;
  getting this wrong double counts.
- Most ML potentials cannot take external charges; only some models are built
  for it.
- With PME, the question of long-range embedding follows (page 8).

### Polarizable embedding

The MM region carries induced dipoles (or other polarizable sites) that respond
to the QM density, and the QM density responds to them. The two are iterated
to self-consistency inside one step.

```cpp
void PolarizableCoupling::accumulate_forces(const State& s, Forces& f) {
    std::vector<double> mu(3 * mm_sites.size(), 0.0);  // induced dipoles
    for (int it = 0; it < max_iter; ++it) {
        Field e_qm = qm->field_at(mm_sites, s);         // QM field on MM sites
        auto mu_new = mm_pol.induce(e_qm, s);           // MM dipoles respond
        qm->set_external_multipoles(mm_sites, mu_new);  // QM sees them
        if (converged(mu, mu_new)) break;
        mu = std::move(mu_new);
    }
    qm->accumulate_forces(s, f);
    mm_pol.accumulate_forces(s, mu, f);
}
```

**Benefits**

- Most physical: both sides respond to each other.
- Fits polarizable force fields (for example AMOEBA-style models) as the MM
  region.

**Limitations**

- An iteration between two models inside each step: the QM code must accept
  multipoles and report fields, which few plugins offer.
- Expensive, and convergence and energy conservation need care.
- Requires a polarizable MM force field, which is a project in itself.

### Additive vs subtractive composition

This choice is independent of the embedding. The sketch shows a subtractive
(ONIOM-style) composition expressed as weighted terms.

```cpp
// Additive: each region once, plus an explicit coupling term.
h.add(mm_model, region_outer,  Weight::constant(1.0));
h.add(qm_model, region_inner,  Weight::constant(1.0));
h.add(qm_mm_coupling, {region_inner, region_outer});

// Subtractive (ONIOM): whole system at low level, correct the inner part.
h.add(mm_model, region_all,    Weight::constant( 1.0));
h.add(qm_model, region_inner,  Weight::constant( 1.0));
h.add(mm_model, region_inner,  Weight::constant(-1.0));  // remove double count
```

**Benefits of additive**

- Each atom's interactions are computed once; no wasted MM work.
- The usual form for QM/MM with electrostatic embedding.

**Limitations of additive**

- The coupling term must be written for each pair of models.

**Benefits of subtractive**

- Needs no special coupling code: only regions with weights +1 and −1.
- Extends naturally to three layers (QM in ML in MM).
- The same weighted-region machinery serves alchemical runs (page 1).

**Limitations of subtractive**

- The inner region is computed twice at the low level.
- The low-level model must be able to describe the inner region (MM
  parameters for a reacting group may not exist).
- Electrostatic embedding inside ONIOM needs extra care to avoid double
  counting.

## Regions on different devices (Q5)

Q5 is open: may two regions run on different devices at the same time, and
who decides? The main possibilities:

### One device per run, regions in sequence

```cpp
for (auto& r : regions) r.model->accumulate_forces(s, r.atoms, f);  // one after another
```

- **Benefits**: simple; no synchronization between devices; results do not
  depend on timing.
- **Limitations**: a slow QM region on the CPU leaves the GPU idle; the time
  per step is the sum of all regions.

### Regions on different devices, overlapped by a scheduler

```cpp
// The scheduler (§0 layer 6) knows each region's device at setup.
auto mm_done = gpu_stream.launch([&]{ mm.accumulate_forces(s, f_gpu); });
auto qm_done = cpu_pool.submit ([&]{ qm.accumulate_forces(s, f_cpu); });
mm_done.wait();
qm_done.wait();
f_gpu += copy_to_device(f_cpu);   // one reduction point per step
```

- **Benefits**: the step costs roughly the slowest region, not the sum;
  QM codes that run only on the CPU and ML models that run only on the GPU
  can coexist.
- **Limitations**: each region needs its own force buffer (or a defined
  reduction order); copies between host and device each step; the order of
  the final sum must be fixed if runs are to be reproducible (page 9).

### Who decides placement

- **The input** names a device per region: explicit and predictable, but users
  must know their hardware.
- **The engine** decides from what each model reports it can run on: easier
  for users, but harder to predict and to test.
- With MPI, the same question appears as rank groups per provider (Q27,
  [page 5](05-mpi-rank-groups.md)).

## Regions that change during a run (Q6)

In **adaptive QM/MM**, atoms (typically water molecules) move into and out of
the QM region during a run. Energies must stay smooth as an atom crosses, which
adaptive methods do by blending, so an atom can be partly in both regions for a
while.

### Q6-A: regions fixed at setup

```cpp
struct Region {
    const std::vector<int> atoms;    // set once at setup, never changed
};
```

**Benefits**

- Simplest: index lists, neighbor-list exclusions and GPU buffers are sized
  once.
- Plugins can allocate everything in their setup call.

**Limitations**

- No adaptive QM/MM, and adding it later may mean reworking every structure
  that assumed fixed membership.

### Q6-B: regions can change from the first release

```cpp
struct Region {
    std::vector<int>    atoms;       // rebuilt when membership changes
    std::vector<double> blend;       // 0..1 per atom, for smooth crossing
    int                 version = 0; // bumped on change; providers re-setup
};

if (adaptive.update(s, qm_region)) {   // atoms entered or left
    qm_region.version++;
    qm->reinit_fragment(qm_region);    // plugin must accept a new atom set
    mm_nonbonded.rebuild_exclusions();
}
```

**Benefits**

- Supports solvent entering a reactive site, proton transfer through water,
  and similar problems.
- Data structures are built for change from the start.

**Limitations**

- Every provider, plugins included, must accept a new atom count during a
  run; GPU buffers must grow or be sized for the maximum.
- Exclusions and link atoms must be rebuilt; blending adds terms to every
  force calculation.
- More to build and test before the first release.

### Q6-C: fixed first, designed for change

```cpp
struct Region {
    std::vector<int> atoms;          // fixed in release 1
    int version = 0;                 // field present, always 0 for now
};
// Providers receive the region through a call that could be repeated later:
qm->init_fragment(qm_region);        // release 1 calls it once
```

**Benefits**

- The first release stays simple; the interfaces already allow a later
  re-setup call.

**Limitations**

- "Designed for" is a promise that is only tested when the feature arrives;
  some assumptions will slip in unnoticed.
- Plugins written for release 1 may not handle a repeated setup call.

## What else it affects

- [Topology, replicas and sampling methods](01-topology-replicas-sampling.md):
  alchemical regions A and B are weighted regions in the same graph.
- [Several QM regions and polarizable force fields](04-multiple-qm-regions.md):
  how embedded regions polarize each other (Q4); the engine places link atoms (Q21, decided).
- [MPI rank groups](05-mpi-rank-groups.md): placement on ranks as well as devices
  (Q27).
- [Long-range electrostatics](08-long-range-electrostatics.md): electrostatic
  embedding under PME (Q11).
- [Numerical precision and determinism](09-precision-and-determinism.md):
  precision per region (Q9) and the order of the final force sum (Q8).
- [Scope and roadmap](12-scope-and-roadmap.md): which schemes the first
  phases need (Q17).

## The survey questions

- **Q3** Which coupling schemes must the first releases support, and which can
  come later?
- **Q5** Should two regions be able to run on different devices (for example
  QM on CPU and MM on GPU) at the same time? If yes, what should decide where
  each region runs?
- **Q6** Do regions need to change during a run: fixed at setup, changeable
  from the first release, or fixed first with data structures designed for
  change?
