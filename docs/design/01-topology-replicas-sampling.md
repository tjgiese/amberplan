# 1. Topology, replicas and sampling methods

Survey questions: **Q22** (topology and state), **Q23** (alchemical layout),
**Q24** (where replicas run), **Q25** (which methods first), **Q26**
(energy-only and per-region energies).

## The concern, in the operator's words

> One of my main concerns is the datastructure used to hold the parm7 and
> coordinate data. How do algorithms like monte carlo barostats, temperature and
> Hamiltonian replica exchange, and alchemical free energy simulations effect
> the way that we would organize the data. Do we want to store multiple
> topologies (like how multisander uses MPI to instantiate 2 copies of the
> system with different Hamiltonians)? Or do we want to store a single topology
> like pmemd so the common atoms in the two topologies are stored once to avoid
> recomputation? Or do we want to support both strategies? And how then does
> this effect the way we design the internal data structures?

## The problem in plain words

A simulation holds two kinds of data:

- **Topology**: what the parm7 file describes. Atoms, their charges and
  types, bonds, angles, torsions, exclusions, force-field parameters. In plain
  MD it never changes.
- **State**: what changes every step. Coordinates, velocities, the box, the
  forces just computed.

Plain MD needs one of each. Several important methods need **more than one
copy of the system at once**, each copy differing a little:

| Method | What differs between copies | What the method needs from the data |
|--------|----------------------------|-------------------------------------|
| Monte Carlo barostat | a trial box size vs the current one | save the state, try a new box, compare energies, keep or restore |
| Temperature replica exchange (T-REMD) | temperature only | many states, one Hamiltonian |
| Hamiltonian replica exchange (H-REMD, REST2, umbrella windows) | some parameters or restraints | each replica's coordinates evaluated with its neighbour's parameters |
| Alchemical free energy (TI, FEP, MBAR) | λ, which morphs molecule A into B | energy and dE/dλ at the current λ, and energies at other λ values |

How the code stores "the system" decides how cheap or expensive each of these
is, and whether it is possible at all without rewriting the core later.

## The picture: what one exchange or λ step touches

```mermaid
flowchart TB
    subgraph shared["Stored once"]
        T["Topology<br/>(common atoms,<br/>parameters)"]
    end
    subgraph r0["Replica 0"]
        S0["State 0<br/>coords, box, T₀ or λ₀"]
    end
    subgraph r1["Replica 1"]
        S1["State 1<br/>coords, box, T₁ or λ₁"]
    end
    T --> S0
    T --> S1
    S0 <-->|"exchange:<br/>swap T or λ labels"| S1
```

In T-REMD the exchange only swaps the temperature labels: no coordinates move,
and the topology is identical. In H-REMD and alchemical runs the replicas also
differ in parts of the Hamiltonian, and that is where the two strategies the
operator names (multisander and pmemd) part ways.

## The two strategies for an alchemical change

### Strategy A: independent copies (multisander style)

Each end state is a complete system with its own topology. multisander runs
them as separate MPI processes and mixes their energies and forces every step:

```cpp
// Two complete systems, one per end state (each could be its own process).
System sys_A = load("ligand_A.parm7");
System sys_B = load("ligand_B.parm7");   // a full second copy

for (int step = 0; step < nsteps; ++step) {
    sys_B.coords = sys_A.coords;          // keep both copies identical
    Result rA = sys_A.compute();          // every atom, every term
    Result rB = sys_B.compute();          // again: every atom, every term

    // mix: E(λ) = (1-λ) E_A + λ E_B
    double E     = (1 - lambda) * rA.energy + lambda * rB.energy;
    double dEdl  = rB.energy - rA.energy;           // for TI
    forces       = (1 - lambda) * rA.forces + lambda * rB.forces;
    integrate(sys_A, forces);
}
```

**Benefits**

- Simple: each copy is an ordinary system; every force term, plugin and
  analysis tool works unchanged.
- General: the two end states may differ in anything (atom count, force field,
  even a QM region in one and not the other).
- Natural fit for MPI: one copy per process or GPU.

**Limitations**

- About twice the cost: the 99% of atoms common to both states (protein,
  water) are computed twice.
- Twice the memory for topology and neighbor lists.
- The copies must be kept exactly in step (same coordinates, same box), every
  step, or the mixing is wrong.
- Energies at other λ values (for MBAR) are cheap here (they are just other
  mixes of E_A and E_B), but only because everything was computed twice.

### Strategy B: shared atoms (pmemd style)

One system. Atoms common to both states are stored and computed once. Only the
changing atoms appear twice, as **region A** (present at λ = 0) and **region B**
(present at λ = 1). A and B never interact with each other, and their
interactions are scaled by (1 − λ) and λ, with "softcore" terms so that atoms
can appear and disappear smoothly:

```cpp
// One system. Regions: common (weight 1), A (weight 1-λ), B (weight λ).
System sys = load("complex_with_A_and_B.parm7");   // B atoms are extra atoms
Region common = sys.region("common");
Region A      = sys.region(":LIG_A");
Region B      = sys.region(":LIG_B");
sys.exclude(A, B);                                  // A and B never see each other

for (int step = 0; step < nsteps; ++step) {
    Energies e = sys.compute_by_region(lambda);     // common terms computed once
    double E    = e.common + (1 - lambda) * e.A + lambda * e.B;
    double dEdl = e.B - e.A + e.softcore_dl;        // softcore adds its own λ term
    integrate(sys, sys.forces());
}
```

**Benefits**

- Fast: the common part is computed once; only the few changing atoms cost
  extra.
- One copy of the coordinates: nothing to keep in step.
- Energies at other λ values can be obtained by recombining the stored region
  energies, without recomputing the common part.

**Limitations**

- Every force term must understand regions, weights, A–B exclusions and
  softcore. That includes external QM and ML plugins.
- Harder to support end states that differ in more than a few atoms or in the
  model used (for example QM in one end state only).
- The topology format has to describe both end states in one file.

### Strategy C: support both

The design can treat the two strategies as two arrangements of the same
pieces:

- Strategy B is **one Hamiltonian with weighted regions**: common (weight 1),
  A (1 − λ), B (λ).
- Strategy A is **two replicas** whose energies and forces the ensemble layer
  mixes.

```cpp
// The same building blocks, two arrangements.
// B: one replica, one Hamiltonian, weighted regions.
Hamiltonian h;
h.add(mm_kernels, region_common, Weight::constant(1.0));
h.add(mm_kernels, region_A,      Weight::lambda([](double l){ return 1 - l; }));
h.add(mm_kernels, region_B,      Weight::lambda([](double l){ return l; }));

// A: two replicas, each a plain Hamiltonian; the ensemble layer mixes them.
Ensemble ens;
ens.add_replica(Hamiltonian::from("ligand_A.parm7"));
ens.add_replica(Hamiltonian::from("ligand_B.parm7"));
ens.mix_linear(lambda);   // E = (1-λ) E_0 + λ E_1, forces likewise
```

**Benefits**: users pick the fast layout when it applies and the general one
when it does not; both share one engine.

**Limitations**: two code paths to test; the data structures must allow both a
shared topology and per-replica topologies (Q22-C).

## What each sampling method asks of the data structures

### Monte Carlo barostat

```cpp
Snapshot saved = state.snapshot();          // coordinates + box: must be cheap
double E_old   = h.energy(state);           // energy only, no forces
state.scale_box(trial_volume);              // moves molecule centers, not atoms
double E_new   = h.energy(state);
if (!metropolis_accept(E_old, E_new, ...)) state.restore(saved);
```

- Needs a **cheap snapshot and restore** of coordinates and box.
- Needs an **energy-only** path through every force provider (faster than
  energy plus forces). This is survey question Q26.
- Needs **molecule definitions** in the topology (the box scaling moves whole
  molecules).
- Neighbor lists and the PME grid must cope with a changed box.
- Needs **no virial**. A plugin that cannot compute a virial can still run at
  constant pressure with a Monte Carlo barostat, though not with a
  virial-based one.

### Temperature replica exchange

```cpp
// many states, one topology, one Hamiltonian
std::vector<State> replicas(n);             // each its own coordinates and T
for (auto& r : replicas) h.compute(r);      // could be batched on one GPU (Q24)
attempt_exchanges(replicas);                // swaps T labels, not coordinates
```

- Topology stored once; one state per replica.
- Exchanges are cheap: they swap labels.
- The main design choice is **where replicas run**: one per GPU over MPI (as
  pmemd.cuda does), or many batched together on one GPU, which is much faster
  for small systems but changes the memory layout (Q24).

### Hamiltonian replica exchange

```cpp
// replica i's coordinates, evaluated with replica j's Hamiltonian
double E_ij = hamiltonians[j].energy(replicas[i].state);
```

- Needs **cross-energies**: each replica's coordinates evaluated under its
  neighbour's parameters.
- Cheap if replicas differ in a few terms and energies are kept split by term
  or region: only the differing terms are re-evaluated.
- Expensive if each replica is a full independent copy: a full energy
  evaluation per neighbour.

### Alchemical free energy (TI, FEP, MBAR)

- TI needs dE/dλ every step; FEP and MBAR need the energy at several λ values,
  often every few steps.
- With energies kept **per region**, the energy at any λ is a recombination of
  numbers already computed (Strategy B), except for softcore terms, which
  depend on λ inside the term.

## Consequences for the data structures

Whichever options are chosen, the methods above point to a few structural
decisions:

1. **Keep topology and state apart.** The topology is read-only during a run
   (except through declared parameter changes); the state is per replica.
2. **Give every atom a stable index**, including the extra region-B atoms, so
   every state has the same array layout.
3. **Keep energies split** by force provider and region, not only as one total,
   so exchanges and free-energy analysis need no extra force evaluations.
4. **Decide the replica layout**: one state object per replica, or
   replica-major arrays (`coords[replica][atom]`) when many small replicas share
   one GPU.
5. **Neighbor lists belong to a state** (coordinates differ between replicas);
   the exclusions they use come from the shared topology.

```cpp
// One possible shape (illustration only). Classes own their data in C++
// containers; raw pointers appear only when data is handed to a C interface
// (a plugin, an external library, a GPU kernel).
struct Topology {                     // read-only during a run, shared by all replicas
    std::vector<double>   charge;     // SoA: one array per property
    std::vector<int>      type;
    std::vector<Bond>     bonds;
    std::vector<Angle>    angles;
    std::vector<Torsion>  torsions;
    ExclusionList         exclusions;
    std::vector<Molecule> molecules;  // for MC barostat scaling
    std::vector<Region>   regions;    // common, A, B, QM, ML ...
};

struct State {                        // one per replica
    std::vector<double> x, y, z, vx, vy, vz, fx, fy, fz;
    Box          box;
    double       temperature = 300.0;
    double       lambda = 0.0;
    NeighborList nlist;               // depends on this replica's coordinates
};

struct EnergyTerms {                  // kept per provider and region
    std::vector<double> by_region;
    double dE_dlambda = 0.0;
};

// At a C interface (plugin, GPU kernel), pass views, not ownership:
plugin.eval(handle, state.x.size(), state.x.data(), state.y.data(), state.z.data(),
            /* ... */ state.fx.data(), state.fy.data(), state.fz.data());
```

## The survey questions

- **Q22** One shared topology, a full copy per replica, or shared by default
  with copies when needed?
- **Q23** Shared atoms (pmemd style), independent copies (multisander style),
  or both?
- **Q24** One replica per process or GPU, many batched on one GPU, or both?
- **Q25** Which of these methods must the first release support, and which can
  come later?
- **Q26** Must every force provider, plugins included, give energy-only results
  and energies per region?
