# 8. Long-range electrostatics with QM and ML regions

> **Draft (2026-12-02), new page format.** Builds on
> [page 2](02-plugin-interface.md) (requests and capabilities),
> [page 4](04-multiple-qm-regions.md) (electrostatic embedding) and
> [page 7](07-regions-and-coupling.md) (providers).
> **Decided (operator, 2026-11-30, Q11):** both Ewald-type and cutoff
> embedding, chosen per run; support the composite Ewald method; support a
> COSMO-like surface of point charges that projects the long-range potential
> onto charges around the QM region, because that works with most external QM
> packages.

1. [The supported routes and what crosses the plugin interface](#1-the-supported-routes)
2. [The step schedule: can PME and QM overlap?](#2-the-step-schedule)
3. [ML regions](#3-ml-regions)
4. [Which route first](#4-which-route-first)

Each option has **Benefits**, **Limitations** and **Performance** lists and
each decision ends with a **suggested choice** for discussion. Code samples
are illustrations in modern C++ (C++20).

## Introduction

In a periodic box, PME splits the Coulomb sum into a short-range real-space
part and a smooth long-range part on an FFT grid. PME needs fixed charges at
the moment it runs. A QM region's charge distribution is not fixed: it
responds to the potential it feels, which includes the periodic environment
and its own images.

Which routes to support is decided. What remains is a design question: each
route asks something different of a QM plugin and of the step schedule.

```mermaid
flowchart TB
    S[("State")]
    PME["MM PME<br/>(grid + FFT)"]
    subgraph ROUTES["What the QM provider receives (page 2's request)"]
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

## 1. The supported routes

| Route | Request carries (page 2) | Plugin must | Works with |
|-------|--------------------------|-------------|------------|
| **Cutoff** (smoothed) | MM charges within the cutoff, smoothly switched | accept point charges | almost every QM package |
| **Surface charges** (COSMO-like) | nearby MM charges plus a surface layer the engine fits to the long-range potential | accept point charges | almost every QM package |
| **Composite Ewald** | nearby MM charges plus the ambient-potential grid (B-spline lookup) | add the grid potential to its core Hamiltonian (integrated on its quadrature grid); return its density on the engine's grid | QM codes that implement the grid exchange (a capability) |

```cpp
EvalRequest req = make_request(system, fragment, slot);
req.embed = nearby_mm_charges(system, fragment, run.qm_cutoff);   // page 3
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

The composite Ewald potential enters the QM calculation as a **fixed**
addition to the core Hamiltonian. So the plugin needs no call back into the
engine during its SCF: one request in, one result out, as for the other two
routes.

### Suggested choice: one request type for all three routes; the route is chosen per run and checked against capabilities

**Why:** the decision asked for a per-run choice. Putting all three in one
request keeps one plugin interface: point charges always, the ambient grid
when the plugin reports it can use it. A run that asks for composite Ewald
with a plugin that can't do it is refused at setup.

## 2. The step schedule

**The decision:** does long-range embedding force PME and the QM calculation
to run one after the other?

### Cutoff and surface charges

**Benefits**
- The QM request needs only positions and charges (the surface layer is
  fitted from the MM-only long-range potential), so MM PME and QM run at the
  same time on their own tasks (page 13).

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

## 3. ML regions

Many ML potentials carry no charges and act only within their own cutoff:
mechanical embedding (page 7). Others predict geometry-dependent atomic
charges, which can enter long-range electrostatics like any charges, provided
the derivative of the charges with respect to positions reaches the forces.

**Suggested choice:** an ML plugin that predicts charges reports it as a
capability and returns the charges (and their contribution to the forces).
The engine then includes them in PME like MM charges. Otherwise ML regions
use mechanical embedding.

## 4. Which route first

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

- [Page 2](02-plugin-interface.md): the request's embedding charges, ambient
  grid and returned density grid; "composite Ewald" and "predicts charges"
  are capabilities.
- [Page 3](03-neighbor-lists.md): the nearby-charge list.
- [Page 4](04-multiple-qm-regions.md): several QM regions under each route.
- [Page 13](13-input-file-format.md): tasks; the route is a run setting of the
  QM provider.
