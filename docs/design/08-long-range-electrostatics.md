# 8. Long-range electrostatics with QM and ML regions

Survey question: **Q11** (QM and ML regions under PME, a cutoff, or both).

The operator has not written about this issue yet; the page explains it from
the architecture record (§9).

## The problem in plain words

Biomolecular simulations run in a periodic box: the simulated cell is
repeated in every direction, so a molecule near one face interacts with the
copies of molecules near the opposite face. Coulomb interactions decay
slowly (as 1/r), so cutting them off at, say, 10 Å causes visible artefacts,
especially for charged or very polar systems. **Particle mesh Ewald (PME)**
solves this. It splits the Coulomb sum into:

- a **real-space** part: short-range pairs within a cutoff, computed directly;
- a **reciprocal-space** part: the smooth long-range remainder, computed by
  spreading charges onto a grid and using fast Fourier transforms (FFTs);
- small correction terms (self energy, excluded pairs).

PME needs **fixed point charges** at the moment it runs. MM charges are
fixed. QM charges are not: the QM electron density depends on the
electrostatic potential it feels, and that potential includes the periodic
images of the QM region itself. ML models may predict charges that depend on
the geometry too.

So a QM or ML region can treat the long-range environment in two broad ways:

| Approach | What the QM/ML region feels | Coupling to the PME machinery |
|----------|-----------------------------|-------------------------------|
| **Ewald embedding** (sander's QM/MM-Ewald) | all MM charges and their periodic images, plus the images of its own charges | the QM calculation needs the PME potential at its atoms, possibly during every SCF iteration |
| **Cutoff embedding** | MM charges within a cutoff of the QM region; nothing beyond | none: MM PME runs on its own; QM–MM electrostatics beyond the cutoff are dropped |

In sander, QM/MM-Ewald is selected with `qm_ewald` in the `&qmmm` namelist,
`qm_pme` chooses PME for the reciprocal part, and `qmcut` sets the real-space
QM–MM cutoff (as described in the Amber manual; details of the
implementation are not re-checked here). With `qm_ewald = 0` the QM region
sees only the MM charges inside `qmcut`.

For ML regions the question is newer. Many ML potentials have no charges at
all and act only within their own cutoff; others predict atomic charges that
could enter PME. How ML/MM codes treat long-range electrostatics today varies
by model and is not surveyed here.

## The picture: one step with Ewald embedding

```mermaid
flowchart TB
    S["State<br/>(coordinates, box)"]
    MMq[("MM charges<br/>(fixed)")]
    PME["PME<br/>(grid + FFT)"]
    QM["QM SCF"]
    Qq[("QM charges<br/>(change each<br/>SCF iteration)")]
    F[("Forces +=")]
    S --> PME
    MMq --> PME
    PME -->|"potential at<br/>QM atoms"| QM
    QM --> Qq
    Qq -->|"images of QM charges:<br/>update each iteration?"| PME
    QM -->|"QM forces"| F
    PME -->|"reciprocal forces<br/>on all atoms"| F
```

The loop between PME and the QM SCF is what couples the two. With a cutoff,
the arrow from PME to the QM region disappears: PME handles MM–MM only, and the
QM region receives a list of nearby MM charges instead.

The code sketches below are illustrations, simplified to show one idea; they
are not proposed code.

## The options

### Q11-A: QM and ML regions take part in PME (Ewald embedding)

```cpp
// MM part of the potential: computed once per step.
std::vector<double> phi_mm = pme.potential_at(s, mm_charges, qm.atoms);

std::vector<double> q_qm = qm.initial_charges();
for (int it = 0; it < max_scf; ++it) {
    // potential from periodic images of the QM charges themselves
    std::vector<double> phi_qm = ewald.qm_image_potential(s, qm.atoms, q_qm);
    for (std::size_t i = 0; i < phi_mm.size(); ++i)
        qm.external_potential[i] = phi_mm[i] + phi_qm[i];
    q_qm = qm.scf_iteration();                    // new charges from density
    if (qm.converged()) break;
}
qm.accumulate_forces(s, f);                       // QM atoms
pme.accumulate_reciprocal_forces(s, all_charges_with(q_qm), f);  // all atoms
```

**Benefits**

- Consistent with the MM part: every charge sees the full periodic
  environment, so charged active sites and ions behave correctly.
- Matches sander's QM/MM-Ewald, so results can be compared with existing
  work.
- No artefacts from a QM–MM cutoff (abrupt changes as MM atoms cross it).

**Limitations**

- The QM code must accept an external potential from the engine at each SCF
  iteration, not just a list of point charges. Few external QM codes offer
  this; it ties the plugin interface to PME.
- The step schedule becomes serial: PME must run before and during the QM
  SCF, so PME and QM cannot simply overlap on different devices (page 7, Q5).
- PME must accept charges that change within a step, and the virial gains
  extra terms.
- For ML regions it only applies to models that produce charges, and the
  gradient of those charges with respect to positions must also be handled.

### Q11-B: QM and ML regions see MM charges only within a cutoff

```cpp
// MM–MM long range: ordinary PME, QM atoms excluded or with fixed MM charges.
pme.accumulate_forces(s, mm_charges, f);

// QM sees nearby MM charges as point charges (electrostatic embedding).
EmbeddingInput in = gather_mm_charges(s, qm.atoms, qm_cutoff);   // e.g. 10 Å
in.charge = smooth_switch(in.charge, in.distance, qm_cutoff);    // avoid jumps
qm.accumulate_forces(s, in, f);    // forces on QM atoms and on in.atoms
```

**Benefits**

- Simple interface: any QM code that accepts point charges works, which is
  most of them.
- The QM calculation and PME are independent, so they can run at the same
  time on different devices.
- Works for ML models that accept external charges, or none.

**Limitations**

- Long-range QM–MM electrostatics are missing; this can bias charged systems
  and reaction energetics.
- Atoms crossing the cutoff cause discontinuities unless smoothed; smoothing
  changes the physics near the cutoff.
- Results differ from sander's QM/MM-Ewald runs, so comparisons need care.

### Q11-C: both, chosen per run

```cpp
enum class LongRange { Ewald, Cutoff };

struct QmMmCoupling {
    LongRange long_range = LongRange::Cutoff;   // from the input file
    double    cutoff     = 10.0;                // Å
};

// At setup: refuse what the plugin cannot do.
if (c.long_range == LongRange::Ewald && !qm.caps.external_potential)
    throw SetupError("QM plugin cannot take an Ewald potential; use cutoff");
```

**Benefits**

- Users choose accuracy or speed per study; plugins without potential support
  still run with a cutoff.
- Allows checking the effect of the long-range treatment on one system.

**Limitations**

- Two code paths, both of which must be validated against reference results.
- The plugin interface must describe both inputs (point charges, and an
  external potential), and the capability query (Q18) must report which is
  supported.
- The scheduler needs two step orders: overlapped for cutoff, serial for
  Ewald.

## What it means for the data structures

Whichever option is chosen:

- PME must know which charges are fixed (MM) and which change during a step
  (QM, perhaps ML), and when they change.
- The plugin interface needs a way to pass either point charges or a
  potential (or both); units and sign conventions must be stated.
- Energies split by region (Q26, page 1) must define where the long-range
  QM–MM energy is counted: in the QM region, in PME, or in the coupling.

## What else it affects

- [Regions and how they couple](07-regions-and-coupling.md): electrostatic
  and polarizable embedding (Q3); overlapping QM and MM on different devices
  (Q5).
- [Plugin interface](02-plugin-interface.md): the capability query (Q18) reports
  whether a plugin accepts an external potential.
- [Several QM regions and polarizable force fields](04-multiple-qm-regions.md):
  how the surface charge layer and composite Ewald reach a QM plugin, and what
  changes with several QM regions or a polarizable force field (Q4); link atoms
  are placed by the engine (Q21, decided).
- [Numerical precision and determinism](09-precision-and-determinism.md):
  PME and SCF iterations both affect reproducibility (Q8).

## The survey question

- **Q11** How should QM and ML regions interact with long-range
  electrostatics: take part in PME (Ewald embedding, as in sander's
  QM/MM-Ewald), see the MM charges only within a cutoff, or both, chosen per
  run?
