# 4. Several QM regions and polarizable force fields

Survey questions: **Q4** (how embedded regions polarize each other),
**Q21** (link atoms). Builds on the decided **Q3** (electrostatic embedding,
additive, ONIOM possible) and **Q11** (long-range electrostatics), on
[page 7](07-regions-and-coupling.md) and [page 8](08-long-range-electrostatics.md).

## The concern, in the operator's words

> When doing electrostatic embedding, the QM region solves for the electronic
> configuration in the presence of an external electrostatic potential. In a
> traditional QM/MM calculation, it computes the self-interaction of the QM
> region and the interaction with the external potential represented by MM
> point charges. It returns the energy, the force of the QM atoms, and the
> forces of the nearby explicit point charges. Different methods could be
> implemented for the long-range contribution to the external potential. One
> way to do it is to have the main program calculate a surrounding surface
> layer of point charges that are chosen to represent the potential from the
> distant (and periodic) potential. Another way to do it is via the composite
> Ewald method, which acts like a normal QM/MM electrostatic embedding scheme,
> but it also provides an FFT grid of "ambient potentials" that can look up
> the value of the external potential at any point in space by using cardinal
> B-spline interpolation. If the QM region was an ab initio method, one would
> incorporate the long-range electrostatic potential by integrating it on a
> molecular quadrature grid, like a DFT calculation, but unlike a DFT
> calculation, it contributes a static perturbation to the core Hamiltonian
> matrix. Furthermore, when calculating the forces, the QM method must
> evaluate the QM charge density on a new grid using cardinal B-splines. The
> composite Ewald method can transform that FFT grid of QM charge density into
> force corrections applied to the MM atoms.
>
> I'd say the real question here is: what to do if there are multiple QM
> regions? What to do if there's a polarizable force field? One option is to
> polarize each QM region by a fixed-charge analogue of the other QM (or
> polarizable MM) fragments. Other strategies would require the QM regions to
> explicitly interact with each other via "exact" atomic orbital integrals
> (which isn't entirely clear when one QM method is ab initio and the other is
> semiempirical). Another idea is to have an interface to the QM regions that
> literally returns the Fock/Hamiltonian and overlap matrices when given a
> density matrix, so that a separate plugin can run a single SCF procedure in
> which the various QM regions correspond to block diagonals of a "super
> matrix" for the entire system. There are other possibilities as well. And
> maybe there are very different strategies that people might be interested
> in, like ONIOM.

## The settled part: one QM region in electrostatic embedding

**Electrostatic embedding** (decided, Q3) means the QM code solves for its
electrons in the electrostatic potential of everything outside it. For one QM
region the exchange with the engine is well understood:

| The QM plugin receives | The QM plugin returns |
|------------------------|-----------------------|
| its atoms' coordinates (plus link atoms, Q21) | the energy: QM self-interaction plus interaction with the external potential |
| the nearby MM point charges and their positions | forces on the QM atoms |
| a description of the long-range potential (below) | forces on those nearby MM charges |

The long-range, periodic part of the external potential can reach the QM code
in two ways, both decided for support (Q11):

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
// One QM region (illustration only, not proposed code).
QmInput in;
in.atoms   = region.coords(state);                  // QM atoms + link atoms
in.charges = nearby_mm_charges(state, region);      // explicit point charges
if (run.long_range == LongRange::SurfaceCharges)
    in.charges.append(surface_layer(state, region)); // engine-computed layer
else if (run.long_range == LongRange::CompositeEwald)
    in.ambient = ewald.ambient_potential_grid();    // FFT grid, B-spline lookup

QmResult r = qm.eval(in);                           // energy, QM forces, MM-charge forces
if (run.long_range == LongRange::CompositeEwald)
    ewald.add_mm_forces_from_density(r.density_grid, state.f);  // += on MM atoms
```

With **one** QM region in **fixed-charge** MM, nothing more is needed: the MM
charges do not respond to the QM region, so a single QM calculation per step
is self-consistent.

## The open part: several QM regions, or a polarizable force field

Two cases break that simplicity:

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
a QM plugin must be able to do beyond the one-region exchange above.

```mermaid
flowchart LR
    subgraph eng["Engine"]
        MM["fixed MM charges<br/>+ long-range potential"]
        POL["polarizable MM<br/>(induced dipoles)"]
    end
    Q1["QM region 1<br/>(e.g. DFT)"]
    Q2["QM region 2<br/>(e.g. semiempirical)"]
    MM -->|"potential"| Q1 & Q2 & POL
    Q1 <-->|"?"| Q2
    Q1 <-->|"?"| POL
    Q2 <-->|"?"| POL
```

The arrows marked "?" are the question: what passes along them, and who runs
the loop until everything agrees.

## The options

The code on this page is illustration, simplified to show one idea each. It
is not proposed code.

### Q4-A: each region sees the others as fixed charges, iterated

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
        QmInput in = base_input(state, regions[k]);    // MM, long range, as above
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
  at the same time on different rank groups ([page 5](05-mpi-rank-groups.md)).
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

### Q4-B: regions interact through exact integrals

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

### Q4-C: one SCF over a "super matrix"

Each QM plugin offers a lower-level service: **given a density matrix, return
its Fock (Hamiltonian) and overlap matrices**. A separate coordinator plugin
then runs a single SCF for the whole system. Each QM region is one diagonal
block of a system-wide "super matrix"; the coupling between regions goes in
the off-diagonal part, or as a potential added to each block.

```cpp
// The QM plugin's extra capability (C view types as on page 2).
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
  (the same open point as Q4-B, moved into `add_interregion_coupling`).

### Q4-D: subtractive layers (ONIOM)

ONIOM computes the whole system at a low level and corrects a model region at
a high level: E = E<sub>high</sub>(model) + E<sub>low</sub>(real) −
E<sub>low</sub>(model). Several layers nest inside each other rather than
sitting side by side. The decision on Q3 keeps the design additive but
requires that ONIOM remain possible.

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

### Q4-E: several strategies, chosen per run

The interface could offer layers of capability, reported through the
capability query ([page 2](02-plugin-interface.md), Q18):

- **Required:** point charges (and dipoles) in; energy, forces and fitted
  charges out. Enough for one region, for Q4-A and for Q4-D.
- **Optional:** the ambient-potential grid in and the density grid out
  (composite Ewald).
- **Optional:** Fock and overlap for a given density (Q4-C).

**Benefits**: every plugin works at the required level; plugins that can do
more get the better schemes.

**Limitations**: more code paths to test; results depend on which level each
plugin supports, so mixing plugins needs clear rules about which scheme a run
uses.

## Link atoms (Q21)

When a covalent bond crosses from a QM region into MM, the QM side is capped,
usually with a hydrogen **link atom**. Q21 asks who places the link atoms and
supplies periodic images of nearby MM charges to a plugin: **the engine**
(every plugin sees the same boundary; plugins stay simple), **each plugin**
(a QM code can use its own boundary treatment), or **the engine by default,
with a plugin able to declare it does its own** (both, at the cost of two
paths to test).

## What else it affects

- [Page 7](07-regions-and-coupling.md), **Q3** (decided): electrostatic
  embedding, additive, ONIOM possible.
- [Page 8](08-long-range-electrostatics.md), **Q11** (decided): the surface
  charge layer and composite Ewald, the two long-range routes above.
- [Page 2](02-plugin-interface.md), **Q18**: which of the capability layers a
  plugin offers; **Q29** (decided): how matrices, grids and charge lists
  cross the boundary.
- [Page 5](05-mpi-rank-groups.md), **Q27**: Q4-A lets regions run at the same
  time on separate rank groups; Q4-C needs the coordinator to gather every
  region's block each SCF iteration.
- [Page 3](03-neighbor-lists.md): which MM charges count as "nearby" uses the
  engine's neighbor list.

## The survey questions

- **Q4** When there are several QM regions, or a polarizable force field, how
  should the regions polarize each other: fixed-charge analogues iterated to
  self-consistency, exact integrals between regions, a single SCF over a
  super matrix, subtractive layers (ONIOM), or several of these chosen per
  run?
- **Q21** Who should place link atoms and supply periodic images to a plugin:
  the engine, each plugin, or the engine by default with a plugin able to do
  its own?
