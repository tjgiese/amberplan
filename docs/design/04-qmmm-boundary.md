# 4. The QM/MM boundary: link atoms and double counting

Survey questions: **Q4** (who prevents double counting), **Q21** (who places
link atoms and periodic images).

## The concern, in the operator's words

The operator's guidelines touch the boundary in two places, on how the atoms
are indexed and on how forces are combined:

> * Maintain distinct index lists/masks for QM atoms, active/boundary MM atoms, and link atoms to avoid unnecessary full-system copies.

> * **Explicit Accumulation Semantics:** Clearly document and name whether force/energy arrays are overwritten (`=`) or accumulated (`+=`), especially where QM/MM forces add onto classical MM forces.

## The problem in plain words

In QM/MM, a small region (an active site, a ligand) is treated by a quantum
method, and the rest by the MM force field. An ML potential can play the QM
role in the same way. Where the two regions meet, three things need care.

**Double counting.** Some interactions would be counted twice if nothing
removes them:

- an MM bond, angle or torsion whose atoms are all inside the QM region
  (the QM calculation already includes it);
- MM Lennard-Jones and Coulomb terms between QM atoms (the same);
- in **electrostatic embedding** (the MM charges enter the QM Hamiltonian as
  point charges), the MM Coulomb term between a QM atom and an MM atom,
  which the QM energy now contains.

Terms that span the boundary (one QM atom, one MM atom) are usually kept as
MM terms, but exactly which are kept is a choice each QM/MM scheme makes.

**Cut covalent bonds.** When a bond crosses the boundary, the QM side has a
dangling bond. The usual fix is a **link atom**: an extra atom, usually a
hydrogen, placed on the line between the QM atom and the MM atom it was
bonded to. It caps the QM region. It is not a real atom: the force the QM
calculation puts on it is passed on to the QM and MM atoms it sits between
(by the chain rule, since its position is computed from theirs). The MM atom
next to the cut may also need its charge moved or removed, so a point charge
does not sit almost on top of the link atom.

**Periodic images.** In a periodic box, the QM region must see the nearest
copy of each MM charge around it, or the whole periodic lattice through
Ewald summation (page 8, planned; question Q11).

The questions are **who owns these corrections**. Q4 asks where the
double-counting removal lives. Q21 asks whether the engine or the plugin
places link atoms and supplies periodic images.

| Correction | Typical owner today, in one code |
|------------|----------------------------------|
| Remove MM terms inside the QM region | the QM/MM driver in the MD engine |
| Place link atoms, pass forces back | the QM/MM driver, or the QM code |
| Move or zero charges near the cut | the QM/MM driver |
| Nearest images of MM charges | the MD engine |

(The right column is a general description of common practice, not a
survey of particular codes.)

## The picture

```mermaid
flowchart TB
    subgraph QM["QM region (plugin)"]
        QA["QM atoms"]
        LA["link atom<br/>(capping H)"]
    end
    subgraph MM["MM region (engine)"]
        MA["MM atoms<br/>point charges"]
    end
    BND["Boundary rules<br/>which MM terms to drop,<br/>where to put link atoms,<br/>which charges to move"]
    F[("Force arrays<br/>fx, fy, fz")]
    BND -.->|"drop MM terms<br/>inside QM"| MM
    BND -.->|"place on<br/>QM–MM bond"| LA
    MA -->|"charges + nearest<br/>images"| QA
    QA -->|"forces +="| F
    LA -->|"force split onto<br/>its QM and MM atoms"| F
    MA -->|"forces +="| F
```

Every arrow from the box "Boundary rules" is a correction someone has to
own. Q4 and Q21 ask who.

## Who removes double counting (Q4)

The code on this page is illustration, simplified to show one idea each. It
is not proposed code. Objects own their data in C++ containers; raw pointers
appear only in calls to a plugin.

### Q4-A: the coupling object between two regions

Each pair of regions that interact has a coupling object (see the region
graph in ARCHITECTURE §2). It knows both sides, so it removes what both would
compute.

```cpp
struct ElectrostaticEmbedding : Coupling {      // couples region a (MM) and b (QM)
    void setup(Hamiltonian& h, const Topology& top) override {
        h.mm_bonded().drop_terms_within(region_b);         // bonds/angles all in QM
        h.mm_nonbonded().exclude_pairs(region_b, region_b);
        h.mm_nonbonded().exclude_coulomb(region_a, region_b); // QM sees MM charges
        links_ = place_link_atoms(top.bonds_crossing(region_a, region_b));
    }
    std::vector<LinkAtom> links_;
};
```

**Benefits**

- One object per boundary holds all of that boundary's rules; easy to test
  against a reference energy.
- Models stay simple: an MM model or QM plugin knows nothing about its
  neighbours.
- Different boundaries can use different schemes (mechanical here,
  electrostatic there).

**Limitations**

- With three or more regions meeting, two couplings may each try to remove the
  same term; someone must check they do not both remove it.
- The coupling must know the internals of both models (which MM terms exist).

### Q4-B: each region's model

Each model is told which neighbours it has and removes the terms it shares
with them.

```cpp
void MMModel::setup(const Topology& top, const RegionGraph& g) {
    for (const Region& other : g.neighbours(my_region_)) {
        if (other.model_kind() == ModelKind::QM) {
            bonded_.drop_terms_within(other);
            nonbonded_.exclude_pairs(other, other);
            if (g.coupling(my_region_, other).is_electrostatic())
                nonbonded_.exclude_coulomb(my_region_, other);
        }
    }
}
// A QM plugin, likewise, would place its own link atoms (see Q21-B).
```

**Benefits**

- Each model is self-contained and owns everything about its own terms.
- A new model type brings its own boundary rules with it.

**Limitations**

- The rules for one boundary are spread over two models, and each model must
  know about every kind of neighbour it may meet.
- An external plugin would have to implement removal rules too, so the
  plugin interface grows (see Q21-B).
- Harder to see, in one place, that nothing is counted twice or not at all.

### Q4-C: a separate boundary component, shared by all couplings

One component owns every boundary correction in the system. Couplings ask it
for corrections; models stay unaware.

```cpp
class Boundary {
public:
    void build(const Topology& top, const RegionGraph& g);   // all regions at once
    const std::vector<TermId>&   dropped_mm_terms() const { return dropped_; }
    const std::vector<LinkAtom>& link_atoms()       const { return links_; }
    const std::vector<ChargeFix>& charge_fixes()    const { return fixes_; }
    void distribute_link_forces(std::vector<double>& fx, std::vector<double>& fy,
                                std::vector<double>& fz) const;   // chain rule, +=
private:
    std::vector<TermId> dropped_;
    std::vector<LinkAtom> links_;
    std::vector<ChargeFix> fixes_;
};
```

**Benefits**

- One place to verify that, across all regions, every term is counted exactly
  once; handles three or more regions meeting.
- Link atoms, charge fixes and term removal share one view of the topology.

**Limitations**

- A central component that must understand every coupling scheme; adding a
  scheme means changing it.
- Less obvious which coupling a correction belongs to when debugging one
  boundary.

## Who places link atoms and periodic images (Q21)

### Q21-A: the engine

The engine (its coupling or boundary component) places the link atoms, picks
the nearest images of MM charges, and hands the plugin a ready-made list: QM
atoms plus link atoms, and external charges with their image positions. It
then splits the link-atom forces back onto real atoms.

```cpp
QmInput in = boundary.build_qm_input(state);  // engine-owned std::vectors:
// in.x/y/z: QM atoms then link atoms; in.ext_q, in.ext_x/y/z: MM charges, imaged
plugin.eval(handle, in.n_atoms(), in.x.data(), in.y.data(), in.z.data(),
            in.ext_q.size(), in.ext_q.data(), in.ext_x.data(), in.ext_y.data(),
            in.ext_z.data(), &energy,
            in.fx.data(), in.fy.data(), in.fz.data(),          // QM + link atoms
            in.ext_fx.data(), in.ext_fy.data(), in.ext_fz.data());
boundary.scatter_forces(in, state.fx, state.fy, state.fz);  // link-atom split, +=
```

**Benefits**

- Every plugin sees the same boundary, so two QM codes or a QM and an ML
  model can be swapped and compared fairly.
- Plugins stay simple: they compute a molecule in a field of point charges.
- Periodic images use the engine's box handling, the same as its neighbor
  list ([page 3](03-neighbor-lists.md)).

**Limitations**

- The engine must implement each link-atom scheme a user wants; a QM code
  with its own, better boundary treatment cannot use it.
- Some boundary methods (frozen orbitals, special capping potentials) need
  the QM code's internals, not just extra atoms.

### Q21-B: each plugin

The engine passes the plugin its atoms, the cut bonds and the box. The plugin
places its own link atoms and builds its own images.

```cpp
std::vector<std::int64_t> qm_idx  = region.atom_indices();
std::vector<std::int64_t> cut_pairs = top.bonds_crossing_flat(region);  // qm, mm, ...
plugin.eval_full(handle, state.x.size(),
                 state.x.data(), state.y.data(), state.z.data(), state.box.data(),
                 qm_idx.size(), qm_idx.data(),
                 cut_pairs.size() / 2, cut_pairs.data(),
                 topology.charge.data(),
                 &energy, state.fx.data(), state.fy.data(), state.fz.data()); // +=
```

**Benefits**

- A QM code can use its own boundary methods, including ones that need its
  internals.
- The engine needs no link-atom code.

**Limitations**

- Each plugin must implement link atoms, charge fixes and periodic images,
  and may do them differently; results then differ between plugins for
  reasons unrelated to the QM method.
- The plugin needs the whole system's coordinates and charges, not just its
  region.
- Double-counting removal (Q4) must then agree with what each plugin did.

### Q21-C: the engine by default, a plugin may declare it does its own

```cpp
PluginCaps caps = plugin.capabilities();     // page 2
if (caps.handles_own_boundary) {
    boundary.skip_link_atoms_for(region);    // engine still drops MM terms (Q4)
    run_full_system_eval(plugin, state, region);       // as in Q21-B
} else {
    run_qm_input_eval(plugin, boundary, state, region); // as in Q21-A
}
```

**Benefits**: simple plugins get a consistent boundary for free; plugins with
their own boundary methods can use them.

**Limitations**: two paths to test; the engine and a self-handling plugin must
agree on which MM terms the engine still removes, or a term is lost or
counted twice.

## What else it affects

- **Q3** (coupling schemes in scope): mechanical, electrostatic or
  polarizable embedding change what counts as double counting.
- **Q11** (QM/ML regions under PME): periodic images become the whole Ewald
  lattice when QM charges take part in PME.
- **Q6** (regions that change during a run): with adaptive QM/MM, link atoms
  and dropped terms change during the run, which favours whoever can rebuild
  them cheaply.
- [Page 2](02-plugin-interface.md), **Q18**: "handles its own boundary" would
  be a capability.
- [Page 3](03-neighbor-lists.md), **Q20**: periodic shifts in a neighbor list
  and periodic images for a QM region are the same information.
- [Page 1](01-topology-replicas-sampling.md): a QM region present in only one
  alchemical end state makes the boundary itself depend on λ.

## The survey questions

- **Q4** Where should the boundary corrections live: in the coupling object
  between two regions, in each region's model, or in a separate boundary
  component shared by all couplings?
- **Q21** Who should place link atoms and supply periodic images to a plugin:
  the engine, each plugin, or the engine by default with a plugin allowed to
  declare that it handles them itself?
