# Old page 4: Multiple systems, QM/MM, and the input file

> **Kept as a source (2026-12-05).** This was page 4 until the pages were put
> in development order. Its material is being split over the new pages, as
> [page 1's map](../01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps)
> shows; once every part has moved, this page goes. Page numbers in its text
> are the old ones: old page 3 is now [page 4](../04-files-input-python.md)
> and old page 7 is now [page 9](../09-qm-ml-regions.md).
>
> Sections 7 and 8 are now sections 1 and 2 of
> [page 3](../03-parallelization.md).

> **Draft (2026-12-02, section 3 extended 2026-12-04).** Written from the
> operator's comments of 2026-12-02 and 2026-12-04
> (`docs/sources/operator-session-2026-12-02.md`,
> `docs/sources/operator-session-2026-12-04.md`). It overlaps with
> the MPI sections of
> [page 5 (plugins, MPI and library versions)](../05-plugins-mpi-and-library-versions.md#7-tasks-that-share-ranks)
> and with [page 4 (files, input, Python)](../04-files-input-python.md); those
> parts will be folded into this page or trimmed once this draft is agreed.
>
> **Being reorganized (2026-12-05):** the data parts of sections 1–3 and 6
> (topology, Hamiltonian and state; control variables; end states and PITI;
> the MM terms the QM region replaces; virtual sites; several systems per rank)
> now live on [page 2](../02-data-structures.md), with builders and annotations.
> They will be removed here when this page is rewritten.

This page is about runs that hold more than one system: alchemical free
energy (several λ windows, two or more end states) and replica exchange. It asks what
a "system" is when some systems use QM/MM, and how the user describes all of
it in the input, including how the MPI ranks are divided among systems and
among the parts of each system.

1. [What a system is: topology, Hamiltonian and state](#1-what-a-system-is),
   and [what λ is: control variables and protocols](#control-variables-what-λ-is)
2. [Alchemical end states](#2-alchemical-end-states), including
   [parameter-interpolated end states (PITI)](#parameter-interpolated-end-states-piti)
3. [What QM/MM changes](#3-what-qmmm-changes)
4. [What replica exchange and free-energy methods require](#4-what-replica-exchange-and-free-energy-methods-require)
5. [Reading the existing Amber inputs](#5-reading-the-existing-amber-inputs)
6. [Several systems in one run, and on one rank](#6-several-systems-in-one-run)
7. [Dividing the ranks into groups](#7-dividing-the-ranks-into-groups)
8. [Assigning ranks inside a group to tasks](#8-assigning-ranks-inside-a-group-to-tasks)
9. [The new input format](#9-the-new-input-format)

As on [page 2](../02-data-structures.md), each option has **Benefits**,
**Limitations** and **Performance** lists, and each decision ends with a
**suggested choice** for discussion. Code samples are modern C++ (C++20):
data in standard containers, owning pointers as smart pointers, raw pointers
and handles only at the MPI and plugin C interfaces, and no `new`.

## Introduction

Today a run with several systems is described by a **groupfile**: one line per
system, each line the command line of a separate sander or pmemd instance.
This follows from how sander and pmemd are built:

- **One system per process.** Both keep the system in global (module) memory,
  so a process can hold only one. Twelve λ windows need at least twelve MPI
  processes, even on a GPU node with four cores whose GPU could hold all
  twelve.
- **Uniform groups.** pmemd's MPI mode splits the ranks into equal groups, one
  per groupfile line. That fits when every system costs the same. It stops
  fitting when one system is pure MM and another is QM/MM.
- **No division inside a system.** When one system mixes a cheap method and an
  expensive one (MM with ab initio QM), all of its ranks run the same code.
  The QM part might use hundreds of cores while the MM part scales to about 32.

In C++ a system is an object ([page 2](../02-data-structures.md)), so none of
these limits is necessary. QM/MM adds one more question that the pure-MM
programs never had to answer: two systems can contain **the same atoms but a
different energy model**. In an MM → QM/MM free-energy calculation, the end
states differ not in which atoms exist but in how their energy is computed.
That separates "what the molecule is" (the topology) from "how its energy is
computed" (the Hamiltonian), and both of those from "where it is now" (the
state).

```mermaid
flowchart TB
    subgraph IN["Input file"]
        SYS["systems: topology +<br/>Hamiltonian + λ, T"]
        GRP["groups: size,<br/>which systems"]
        TSK["tasks: which ranks<br/>run which providers"]
    end
    subgraph RUN["Run"]
        T[("Topology<br/>(shared, read-only)")]
        H1["Hamiltonian MM"]
        H2["Hamiltonian QM/MM"]
        S1["State λ=0"]
        S2["State λ=1"]
    end
    SYS --> T & H1 & H2 & S1 & S2
    GRP -->|"MPI_Comm_split<br/>per group"| R1["group communicators"]
    TSK -->|"MPI_Comm_split<br/>per task"| R2["task communicators<br/>(MM: 2 ranks, QM: 30 ranks)"]
    H2 -.->|"its QM provider<br/>runs on"| R2
```

## 1. What a system is

**The decision:** what makes up one system in a multi-system run, and which
parts can systems share?

| Part | Holds | Changes during the run? | Shared between systems? |
|------|-------|------------------------|-------------------------|
| **Topology** | every particle (real atoms and virtual sites), charges, types, bonded terms, MM parameters, exclusions, molecules, named selections ("ligand", "QM water") | no | yes, when the particles are the same |
| **Hamiltonian** | the force providers: which method (MM kernels, a QM plugin, an ML plugin) acts on which selection, which MM terms each one replaces, how its weight depends on a control variable (constant, 1 − λ, λ), restraints (their form, atoms, force constants and which control variable they depend on), interpolated parameters (PITI), the QM/MM coupling (embedding, link atoms) | no (regions are fixed at setup, decided) | yes, when the energy model is the same |
| **State** | coordinates, velocities, box, temperature, time, the current values of the control variables (λ, …), evaluation slots | yes | never |

```cpp
struct System {
    std::shared_ptr<const Topology>    topology;      // what the molecule is
    std::shared_ptr<const Hamiltonian> hamiltonian;   // how its energy is computed
    State                              state;         // where it is now
};

struct ForceProvider {                                // MM kernels, a QM plugin, an ML plugin
    virtual ~ForceProvider() = default;
    virtual void evaluate(const Topology&, const State&, Evaluation&, bool forces) = 0;
};

struct ProviderUse {
    std::unique_ptr<ForceProvider> provider;
    Selection particles;      // which particles it acts on
    TermMask  replaces;       // which MM terms it replaces (e.g. electrostatics inside the QM region)
    Weight    weight;         // a rule: constant, 1 - λ or λ, of a named control variable
    std::string task;         // which rank task runs it (section 8)
};

struct Hamiltonian { std::vector<ProviderUse> providers; };
```

λ appears in two rows, in two roles. The Hamiltonian holds the **rule**: a
provider is weighted by 1 − λ, by λ, or by a constant. The state holds the
**number** the rule is evaluated at, for example λ = 0.35. In general the
Hamiltonian is the function U(r; λ, t): its form, and how it depends on λ and
on time. The state holds the arguments, which change during a run: r, v, the
box, λ and t. A quick test: if two systems could share it while differing in
it, it belongs to the state. That is why an exchange of λ between replicas is
a swap of two numbers between states, while all replicas share one
Hamiltonian.

Sharing follows from the table:
- **Temperature replica exchange:** one topology and one Hamiltonian, shared
  by all systems.
- **Hamiltonian replica exchange with changed parameters or restraints:**
  separate Hamiltonians (or separate topologies, when MM parameters differ).
- **MM → QM/MM:** one topology, two Hamiltonians.

**Benefits**
- The model can change without the molecule changing, which is what MM → QM/MM
  and ML/MM transformations need.
- Each part is shared exactly as far as it is the same, through
  `shared_ptr<const ...>`.
- QM and ML settings stay out of the topology, which keeps the parm7 meaning
  of "topology" intact.

**Limitations**
- One more object for kernels and plugins to receive. In practice a provider
  receives the topology and the state, and the Hamiltonian is what calls it.

**Performance**
- The Hamiltonian is walked once per step (a few providers), through virtual
  calls at the orchestration level. The inner loops are inside each provider
  and see only spans of contiguous data, as on page 2.

### Suggested choice: three parts, each shared independently

**Why:** QM/MM free-energy calculations need two systems with identical
particles and different energy models. Neither "the topology is the
Hamiltonian" (pmemd, sander) nor "each system owns everything" (one object per
system) expresses that without duplication or special cases. Three parts do.
The Hamiltonian holds polymorphic providers, so it is broadcast with page 2's
rule for `unique_ptr<Base>` members (a type tag, then the object).

### Control variables: what λ is

**The decision:** is λ one number in the state, or one of several named
control variables, and where does a λ that changes during the run come from?

In most alchemical simulations λ is fixed for the whole run: it selects one
potential-energy function. Other methods change it during the run.
Nonequilibrium switching (Jarzynski's equality, the Crooks fluctuation
theorem) drives λ from 0 to 1 over a trajectory and records the work.
Restraints can also depend on λ or on time, for example a restraint that is
switched on as a ligand vanishes, or a pulling restraint whose centre moves.
Umbrella sampling uses windows that differ only in a restraint's centre.

```mermaid
flowchart LR
    subgraph H["Hamiltonian (shared): U(r; c, t)"]
        P1["MM, region A<br/>weight 1 − λ_vdw"]
        P2["restraint d0, k<br/>k(λ_restr)"]
    end
    subgraph S["State (per system)"]
        C["control variables<br/>λ_vdw = 0.4<br/>λ_restr = 1.0<br/>d0 = 3.5 Å"]
        X["r, v, box, t"]
    end
    PR["protocol (ensemble layer)<br/>λ(t), d0(t)"] -->|"sets values each step,<br/>accumulates work"| C
    S --> H
```

#### Option A: one λ in the state

```cpp
struct State {
    std::vector<double> xyz, vel;
    Box box;
    double temperature = 300.0, time = 0.0;
    double lambda = 0.0;               // the only control variable
};
```

**Benefits**
- The familiar form of sander and pmemd; one number to swap in λ exchange.

**Limitations**
- Separate schedules for electrostatics and van der Waals, or a restraint
  switched by its own variable, need special cases.
- A time-dependent restraint must read the time and carry its own schedule,
  so the schedule ends up in the Hamiltonian, which should be fixed.
- Umbrella windows are separate Hamiltonians, so exchanging between them is a
  Hamiltonian exchange rather than a swap of numbers.

**Performance**
- No difference from option B in the inner loops: a weight is evaluated once
  per provider per step.

#### Option B: named control variables in the state; protocols drive them

```cpp
using ControlId = std::size_t;              // index into the run's list of control names

struct State {
    std::vector<double> xyz, vel;
    Box box;
    double temperature = 300.0, time = 0.0;
    std::vector<double> control;             // λ_elec, λ_vdw, λ_restr, d0, ... (current values)
};

struct Weight { WeightKind kind; ControlId var; };   // constant, 1 - c, c, ...

struct HarmonicRestraint {                   // E = k (d - d0)², k in kcal/mol/Å²
    std::array<int, 2> atoms;
    ControlId k_scale;                       // k = k_full · c[k_scale]
    ControlId center;                        // d0 = c[center]
    double k_full;
};

struct Protocol {                            // in the ensemble layer, not the Hamiltonian
    virtual ~Protocol() = default;
    virtual void advance(State&, double dt) = 0;   // set c(t) for the next step
};

// Nonequilibrium switching: each λ step adds the work U(r; c_new) - U(r; c_old).
void LinearSwitch::advance(State& s, double dt) {
    std::vector<double> c_new = s.control;
    c_new[lambda] = std::min(1.0, s.control[lambda] + rate * dt);
    work += energy_at(s, c_new) - energy_at(s, s.control);   // or ∫ dU/dλ dλ
    s.control = std::move(c_new);
}
```

**Benefits**
- The Hamiltonian stays the fixed function U(r; c, t). The same Hamiltonian
  serves fixed-λ TI, FEP and MBAR, nonequilibrium switching, and umbrella
  windows.
- Separate schedules per energy term (λ_elec, λ_vdw), restraints with their
  own variable, and moving restraint centres need no special cases.
- Anything that is exchanged between replicas is a state value: λ exchange,
  temperature exchange, and replica exchange umbrella sampling are all swaps
  of numbers between states. This agrees with page 2, which already places
  restraint and umbrella centres in the state.
- A schedule λ(t) belongs to a protocol in the ensemble layer, the same place
  as a thermostat; a time-dependent restraint is a protocol that moves its
  control variable.

**Limitations**
- The input must name the control variables and say which provider or
  restraint reads which (section 9).
- MBAR then needs a schedule in several variables (one point per window of
  the joint schedule), which the analysis must accept.

**Performance**
- A short vector per state; weights and restraint parameters are evaluated
  once per provider per step, outside the inner loops.
- Nonequilibrium work needs the energy at the new and old control values, or
  dU/dλ, on each λ step. With per-provider energies (section 4), that is a
  recombination for weighted providers, not a second force evaluation.

#### Suggested choice: option B

**Why:** it keeps the line between the Hamiltonian and the state clean. The
Hamiltonian is the function, the state is its arguments, and anything that
changes during a run or differs between replicas is an argument. It costs
nothing in the kernels, and it covers nonequilibrium methods and
time-dependent restraints without making the Hamiltonian mutable. Option A is
option B with one control variable.

## 2. Alchemical end states

**The decision:** how is a transformation between two end states expressed?

The pmemd style weights **atom regions**: common atoms (weight 1), region A
(weight 1 − λ), region B (weight λ), with softcore. With a Hamiltonian made of
providers, the same idea generalizes: the λ weights apply to **providers and
term sets**, and changing atoms becomes one special case.

```mermaid
flowchart LR
    subgraph ONE["One system, weighted providers"]
        P1["MM, all kept terms<br/>weight 1"]
        P2["term set A<br/>weight 1 − λ"]
        P3["term set B<br/>weight λ"]
    end
    subgraph TWO["Two systems, mixed"]
        HA["Hamiltonian A"] --> MX["ensemble layer:<br/>(1 − λ) E_A + λ E_B"]
        HB["Hamiltonian B"] --> MX
    end
    ATOMS["changing atoms:<br/>A = terms involving region A atoms"] -.-> ONE
    MODEL["changing model:<br/>A = MM terms on the ligand<br/>B = QM on the ligand"] -.-> ONE
```

### Option A: two systems, mixed by the ensemble layer (multisander style)

```cpp
System a{top, hamiltonian_mm,   state_a};
System b{top, hamiltonian_qmmm, state_b};    // same topology, other model
// each step: b.state.xyz = a.state.xyz; evaluate both; mix with λ
```

**Benefits**
- Any two end states: different atoms, different models, different methods.
- No λ weights inside providers: each system is an ordinary system.

**Limitations**
- The coordinates of the two systems must be kept identical every step.

**Performance**
- Everything common to both end states is computed twice. For a change of a
  few atoms in a solvated protein that is nearly double cost.

### Option B: one system, weights on providers and term sets (pmemd style, generalized)

```cpp
// Changing atoms (classic pmemd): A and B are the terms involving each region.
h.providers.push_back({mm_kernels(), all,      TermMask::except_regions_ab(), Weight::constant(1)});
h.providers.push_back({mm_kernels(), region_a, TermMask::involving(region_a), Weight::one_minus_lambda(), /*softcore*/});
h.providers.push_back({mm_kernels(), region_b, TermMask::involving(region_b), Weight::lambda(), /*softcore*/});
```

**Benefits**
- One set of coordinates, nothing to keep in step.
- Energies at other λ values are recombinations of the per-provider energies
  (except softcore terms).

**Limitations**
- Every provider must report its energy separately and accept a weight;
  MM kernels must support term masks and softcore.

**Performance**
- The common part is computed once, so a step with a few changing atoms costs
  little more than plain MD.
- Term masks are precomputed per term in the topology's term lists (a small
  flag per bond, angle, pair class), not tested per interaction at run time.

### Suggested choice: option B as the fast path, option A as the general one

**Why:** option B is what Amber users expect from pmemd for changing atoms,
and the weights must be in the kernels from the start, because adding them
later would touch every kernel. Once providers report separate, weighted
energies, option A needs no new support: it is two systems with ordinary
Hamiltonians. Section 3 shows both for a change of model.

### Several end states in one topology (transformation graphs)

**The decision:** does a topology hold only the two end states of one
transformation (λ = 0 and λ = 1), or every end state of a transformation
graph?

Relative free-energy studies connect many ligands in a **transformation
graph**: each ligand is a node, and each simulated transformation is an edge
(a → b, then b → c, and so on). Today each edge is simulated on its own
topology with exactly two end states. Nothing then guarantees that the
ensemble of ligand b at the end of edge a → b is the same as the ensemble of
ligand b at the start of edge b → c: the two simulations never see each other.

The idea (operator, 2026-12-02): a topology that contains **all** the end
states of the graph. For the edge being simulated, its two end states carry
the λ dependence as usual. Every other end state is a dummy ("vanished")
state that is independent of λ. Its ligand stays in the system, so its
positions are tracked, but it does not take part in the transformation.

```mermaid
flowchart LR
    A(("a")) -->|"edge a → b<br/>(simulated now)"| B(("b"))
    B --> C(("c"))
    A --> D(("d"))
    C --> D
    subgraph TOP["one topology, all end states"]
        WA["a: weight 1 − λ"]
        WB["b: weight λ"]
        WC["c: vanished, independent of λ"]
        WD["d: vanished, independent of λ"]
    end
```

#### Option A: two end states per topology (today)

**Benefits**
- The familiar pmemd form; only the atoms of one edge are in the system.

**Limitations**
- Each edge is an independent simulation, so the end-state ensembles of
  different edges are not tied to each other.
- The positions of the other ligands of the graph are not known.

**Performance**
- The smallest system for each edge.

#### Option B: every end state of the graph in one topology

The topology lists the end states; the run names the edge. Each end state is
a region with a weight, as in option B of this section above:

```cpp
struct EndState {
    std::string name;      // ligand a, b, c, ...
    AtomRange region;      // its atoms in the topology
};

struct Edge { std::size_t from, to; };   // indices into top.end_states

for (std::size_t k = 0; k < top.end_states.size(); ++k) {
    const Weight w = (k == edge.from) ? Weight::one_minus_lambda()
                   : (k == edge.to)   ? Weight::lambda()
                   :                    Weight::vanished();   // independent of λ
    const auto& r = top.end_states[k].region;
    h.providers.push_back({mm_kernels(), r, TermMask::involving(r), w, /*softcore*/});
}
```

**Benefits**
- The positions of the ligands of the other edges are tracked in every
  simulation.
- It offers a pathway to transformation graphs whose end-state ensembles are
  consistent from edge to edge.
- It is the same weight machinery as the two-state case: two end states are
  the special case of a graph with one edge.

**Limitations**
- The topology must describe several end states and say which of them are
  vanished; the input names the edge for each run (section 9).
- What "vanished" keeps needs a definition for the committee: which terms of
  a vanished end state stay on (its own bonded terms, so it keeps a sensible
  geometry) and which are off (its interactions with the rest of the system).
- Softcore and the term masks must handle more than two regions.

**Performance**
- The vanished end states add atoms but few interactions: with their
  interactions with the rest turned off, they cost little beyond their own
  terms.
- The term masks stay precomputed per term, as in the two-state case.

#### Suggested choice: option B in the topology design, option A as its one-edge case

**Why:** the topology has to carry λ-weighted regions from the first phase
anyway (page 1). Allowing any number of end states, rather than exactly two,
costs little when the data structures are first designed, and it keeps open
the consistent-ensemble transformation graphs. A plain two-state
transformation is then just a graph with one edge.

### Parameter-interpolated end states (PITI)

**The decision:** how is a transformation expressed when the MM
*parameters*, not the energies, depend on λ?

Option B above mixes energies: U(r; λ) = (1 − λ) U(r; p0) + λ U(r; p1), where
p0 and p1 are the two sets of MM parameters. Parameter-interpolated
thermodynamic integration (PITI) makes the parameters functions of λ instead,
p(λ) = f(λ, p0, p1), and keeps the usual energy, U(r; p(λ)). Often
f(λ, p0, p1) = (1 − λ) p0 + λ p1, but not always. Amber stores the
Lennard-Jones Aᵢⱼ and Bᵢⱼ, while one would normally interpolate ε and Rmin
(or σ), so the stored parameters change non-linearly. For the electrostatic
energy, Eelec = ½ Σₐ qₐ φₐ, where qₐ is the λ-scaled charge of atom a and φₐ
the electrostatic potential at atom a. Then dU/dλ = Σₐ φₐ dqₐ/dλ. For MBAR,
however, the energy at every λ of the schedule would formally need one Ewald
sum per λ, which is why the electrostatics might be scaled linearly in the
energy instead, only to ease that on-the-fly analysis. (Operator, 2026-12-02,
paraphrased.)

PITI needs the gradient of the energy with respect to the parameters, but
only for the few perturbed atoms and terms, and it must not slow down the
regular kernels.

```mermaid
flowchart LR
    HP["Hamiltonian: parameter path<br/>p0, p1, f per perturbed entry"] -->|"when λ changes:<br/>p(λ), dp/dλ"| PV["state: parameter view<br/>(derived, per system)"]
    T[("Topology<br/>(read-only)")] --> PV
    PV --> K["kernels<br/>(unchanged)"]
    K -->|"forces"| F["integrator"]
    K -->|"on output steps only:<br/>sums for perturbed terms,<br/>φ at perturbed atoms"| A["dU/dλ and U(λ_k)<br/>for every λ_k"]
```

#### Option A: one topology per λ window, with interpolated parameters

```cpp
for (double lam : schedule) {
    auto top = std::make_shared<Topology>(*base);
    apply_interpolated_parameters(*top, path, lam);     // p(λ) written into a copy
    systems.push_back(System{std::move(top), hamiltonian, State{}});
}
```

**Benefits**
- Nothing new in the kernels or the state: each window is an ordinary system.

**Limitations**
- dU/dλ needs finite differences or a second topology per window.
- MBAR needs the energy at every λ_k, which means one full evaluation (with
  its Ewald sum) per λ_k on each output step.
- Replicas at different λ cannot share a topology, and a λ exchange swaps
  whole topologies.

**Performance**
- A topology copy per window, and Nλ energy evaluations per MBAR output step.

#### Option B: a parameter path in the Hamiltonian, a parameter view in the state

The topology gives the perturbed terms their own type entries (a new
`BondType`, a new LJ type), so no unperturbed term shares them. The
Hamiltonian holds a **parameter path**: for each perturbed entry, p0 and p1 in
natural variables (ε and Rmin, k and r0, q) and an interpolation rule. Each
state holds a **parameter view**: pointers to the type tables and the charges
that its kernels read. An unperturbed state points at the topology's tables.
A PITI state points at its own small copy, recomputed from the path whenever
its λ changes. The view is derived data, like the neighbor list: it is never
exchanged, because an exchange swaps λ and the view is recomputed.

```cpp
struct ParameterPath {                      // in the Hamiltonian
    struct LJEntry { int type; double eps0, rmin0, eps1, rmin1; Interp rule; };
    std::vector<LJEntry> lj;                 // also bonds, angles, torsions, charges
    ControlId var;                           // which control variable is λ
};

struct ParameterView {                      // in the state; derived
    std::span<const BondType> bond_types;   // topology's tables, or the state's copy
    std::span<const double>   charges;
    const LJTable*            lj;
};

// When λ changes: A = ε R¹², so dA/dλ = R¹² dε/dλ + 12 ε R¹¹ dR/dλ.
void refresh(ParameterView&, OwnedTables&, const ParameterPath&, double lambda);
```

**dU/dλ and MBAR from a few sums.** Every Amber term is linear in some
function of its parameters:
- Lennard-Jones: E = A/r¹² − B/r⁶ is linear in A and B.
- Bond: E = k (r − r0)², k in kcal/mol/Å², equals k r² − 2 k r0 r + k r0²,
  which is linear in (k, k r0, k r0²).
- Torsion: E = V (1 + cos(nφ − γ)), V in kcal/mol, is linear in V cos γ and
  V sin γ.

So on output steps the kernels collect a few sums for the perturbed entries
only: for each perturbed LJ type pair, Σ r⁻¹² and Σ r⁻⁶ over its pairs; for
each perturbed bond, Σ r² and Σ r. The energy at every λ_k of the schedule,
and dU/dλ, are then dot products with p(λ_k) and dp/dλ, for any
interpolation rule, with no further force evaluations. Softcore terms are not
linear in their parameters and are handled as in option B of this section
above.

**Electrostatics without one Ewald sum per λ.** Split the charges into the
unperturbed ones (c) and the m perturbed atoms. Then exactly

E(λ) = E_cc + Σₐ qₐ(λ) φᶜₐ + ½ Σₐ Σ_b qₐ(λ) q_b(λ) G_ab

where φᶜₐ is the potential of the unperturbed charges at perturbed atom a,
and G is the m × m Ewald interaction matrix of the perturbed atoms (periodic
images, self term, exclusions). φᶜ is one extra output of the regular PME: the
reciprocal-space gather of φ uses the same B-splines as the force gather. G is
small enough to sum directly. So MBAR energies at every λ_k need no extra PME,
and linear energy scaling is not needed for the analysis. One caveat: φᶜ from
PME and G from a direct Ewald sum agree only to PME accuracy.

**Specialized kernels without the preprocessor.** The extra outputs are
compile-time variants of the same kernel, chosen at run time once per step:

```cpp
enum Extra : unsigned { None = 0, ParamStats = 1, AtomPotential = 2 };

template <class Prec, unsigned Extras>
void nonbond_kernel(const PairList& pairs, const ParameterView& p,
                    std::span<const typename Prec::CoordT> xyz,
                    std::span<typename Prec::AccT> force,
                    ParamStats* stats, std::span<double> phi) {
    for (const auto& [i, j] : pairs) {
        // ... the usual LJ and Coulomb, identical in every variant ...
        if constexpr (Extras & ParamStats)    { /* stats->add(type_pair(i, j), inv_r12, inv_r6); */ }
        if constexpr (Extras & AtomPotential) { /* phi[i] += q[j] * erfc(beta * r) / r; */ }
    }
}

using Kernel = decltype(&nonbond_kernel<P, None>);
constexpr std::array<Kernel, 4> variants{
    &nonbond_kernel<P, 0>, &nonbond_kernel<P, 1>, &nonbond_kernel<P, 2>, &nonbond_kernel<P, 3>};
```

The pair list is split: the pairs that involve perturbed atoms form a short
separate list (pmemd keeps its TI region apart in a similar way
(unverified)). The long list always runs `nonbond_kernel<P, None>`; only the
short list runs a variant with extras, and only on steps that record dU/dλ or
MBAR energies.

**Benefits**
- The topology stays shared and read-only; replicas at different λ share it.
- Forces use the regular kernels through the parameter view.
- dU/dλ and the energies at every λ of the schedule come from sums over the
  perturbed terms, for any interpolation rule, including the electrostatics.
- The physics of each kernel is written once; `if constexpr` replaces
  `#ifdef` blocks, as the coding guidelines suggest.

**Limitations**
- Perturbed terms need their own type entries in the topology.
- Every kernel family must be able to report its parameter sums for a
  selection of terms, and PME must be able to return φ at selected atoms.
- Each extra flag doubles the kernel instances per precision policy, so the
  set of flags must stay small.

**Performance**
- The regular kernels are untouched: the `None` instance compiles to the plain
  kernel, and the long pair list never tests "is this pair perturbed?", which
  would cause branch divergence on GPUs.
- The extras run on output steps only, on the short list, for the m perturbed
  atoms: a small cost next to a step.
- A PITI state's own type tables are small (hundreds of entries); its own
  charge array costs n doubles.

#### Suggested choice: option B

**Why:** it adds PITI without touching the regular kernels. The topology
stays shared, the Hamiltonian stays a fixed function (the path), and the state
carries only λ and a derived view, as the control-variable rule in section 1
asks. Its sums make dU/dλ and MBAR cheap for any interpolation rule, which is
exactly where option A is expensive.

## 3. What QM/MM changes

QM/MM adds four things that MM-only multi-system runs never meet.

### The end states can differ in model, not atoms

For MM → QM/MM of a ligand L, the topology is the same at both ends:

| Provider | Selection | Replaces | Weight (one-system form) |
|----------|-----------|----------|--------------------------|
| MM kernels | everything | nothing, except the terms below | 1 |
| MM kernels | L | L's internal bonded and electrostatic terms, and L–environment electrostatics | 1 − λ |
| QM plugin | L's real atoms, with link atoms | the same terms, now computed by QM with the environment's charges as embedding | λ |

L's Lennard-Jones interactions with the environment stay in the first row.
QM/MM keeps them as MM terms at both ends.

```cpp
auto qm = std::make_unique<QmPlugin>(load_plugin("libdftb.so"), qm_settings);
h_one.providers.push_back({mm_kernels(), all, TermMask::except(qm_replaced(L)), Weight::constant(1), "mm"});
h_one.providers.push_back({mm_kernels(), L,   qm_replaced(L),                   Weight::one_minus_lambda(), "mm"});
h_one.providers.push_back({std::move(qm), L,  qm_replaced(L),                   Weight::lambda(), "qm"});
```

The two-system form (section 2, option A) uses the same rows split into two
Hamiltonians: rows 1+2 at weight 1 for system A, rows 1+3 at weight 1 for
system B. The QM provider runs in its own rank task (section 8), because it
costs far more than the MM part.

### The MM terms the QM region replaces: a shared topology, masked

**The decision:** where does the removal of the QM region's MM terms live,
when both end states of an MM → QM/MM change share one topology?

Today, sander turns on QM/MM by **editing the topology in memory** after it
reads the prmtop:
- the MM charges of the QM atoms are set to zero, so the MM electrostatics
  (including the Ewald sum) no longer see them; the QM calculation now
  represents those atoms;
- bonded terms whose atoms all lie in the QM region are deleted;
- with link atoms, the charge near the boundary can be redistributed over
  nearby MM atoms (sander's `adjust_q` option).

In a multisander MM → QM/MM free-energy run, two rank groups read the **same
prmtop**. One group computes the plain MM energy with the topology as read.
The other edits its copy as above and adds the QM energy. At run time the two
groups hold different topologies for identical particles. Section 1's premise
is that both end states share one topology. So the edit has to live
somewhere else, and this subsection asks where. It also asks what the masking
costs in the inner loops, because a careless mask would cost vectorization.

```mermaid
flowchart TB
    subgraph TODAY["sander / multisander today"]
        P[("prmtop")] --> C1["group 1: topology as read<br/>MM energy U₀"]
        P --> C2["group 2: topology edited in memory<br/>(QM charges 0, QM bonded terms deleted)<br/>MM + QM energy U₁"]
    end
    subgraph PROPOSED["one topology, a view per provider"]
        T[("Topology<br/>terms ordered by region,<br/>never edited")]
        T --> V0["MM view for U₀:<br/>all term blocks, charges as read"]
        T --> V1["MM view for U₁:<br/>term blocks outside L,<br/>L charges 0, boundary adjusted"]
        T --> Q["QM provider for U₁:<br/>L atoms + link atoms,<br/>embedding charges"]
        V1 -. "its potential at L" .-> Q
    end
```

What the edit does, written as data:

| Edit | Data it changes | Expressed, without editing the topology, as |
|------|-----------------|---------------------------------------------|
| bonded terms inside the QM region removed | the bond, angle and dihedral lists | a contiguous block of each term list (terms ordered by region at setup) |
| QM–QM and QM–MM electrostatics removed | the charges seen by the pairs and by PME | a second charge array with L's charges set to zero. PME sums over all charges at once, so pairs can't be skipped there |
| nonbonded pairs inside L removed ([page 9](../09-qm-ml-regions.md#1-regions-and-couplings-as-providers)) | the pairs between L's atoms | left out of the shared pair list; U₀ adds them back in a small loop over L |
| Lennard-Jones between L and its environment kept | nothing | — |
| boundary charge redistribution (link atoms) | the values of a few MM charges | the same second charge array |

So the edit is two kinds of data: **which terms** a provider evaluates, and
**which charges** its electrostatics sees. Neither is a property of the
molecule. Both are properties of one provider in one Hamiltonian, which is
section 1's `ProviderUse::replaces`.

**Who masks?** There is no separate "masking provider". Each provider use
carries its mask, and at setup the provider turns the mask into the data its
kernels read. The options differ in when that happens and what is stored.

#### Option A: a modified copy of the topology per end state (sander today)

```cpp
auto top_mm   = std::make_shared<const Topology>(read_parm7("complex.parm7"));
auto top_qmmm = std::make_shared<const Topology>(qm_edited(*top_mm, ligand));  // L charges 0, bonded terms inside L removed
System a{top_mm,   hamiltonian_mm,   state_a};
System b{top_qmmm, hamiltonian_qmmm, state_b};   // same particles, different topology
```

**Benefits**
- The MM kernels need no masks: they loop over a topology's arrays, as in
  sander.
- Results can be compared with today's sander term by term.

**Limitations**
- Two topologies that must agree in every particle and index while differing
  in charges and term lists. Nothing in the types says which differences are
  allowed, so a mistake shows up as a wrong energy, not an error.
- The terms common to both end states can still be computed once: the two
  systems agree which of them computes each shared term and pass the result
  to the other. But the shared terms have to be found by comparing the two
  topologies term by term at setup. Nothing states them.
- The edited copy looks like a molecule, but its charges aren't physical. If
  it is written to a file or handed to analysis, it misleads.
- Both topologies are broadcast with MPI.

**Performance**
- Inner loops: plain loops over contiguous arrays, the same as unmasked MM.
- A second copy of the parameters on every rank that holds both systems:
  tens of MB for 100 000 atoms.
- multisander computes everything twice (two neighbor lists, two PME sums,
  bonded terms and Lennard-Jones twice). With the shared terms assigned once
  and one neighbor list for both (see "What it costs" below), the duplicate
  work drops to what really differs.

#### Option B: one topology; kernels test flags every step

```cpp
for (const Bond& b : top.bonds) {
    if (!mask.keeps(b)) continue;                  // tested per term, per step
    add_bond(b, s.xyz, out);
}
// pairs: e += mask.charged(i) * mask.charged(j) * q[i] * q[j] / r;
```

**Benefits**
- No copies of anything.
- A mask could change during the run at no cost.

**Limitations**
- Every MM kernel carries the test, including kernels written later.
- The reciprocal-space sum can't skip pairs, so PME needs a charge array
  anyway. The flags cover only part of the edit.

**Performance**
- A branch in the loop body. On CPUs it either prevents vectorization or
  turns into masked SIMD lanes that do wasted work, and it gets in the way of
  unrolling. On GPUs, threads of one warp take different branches near the QM
  region.
- QM regions are fixed at setup (decided), so the flexibility is never used.

#### Option C: one topology, terms ordered by region; each provider holds a view

A **view** here is a `std::span`: a pointer and a length into an array it
doesn't own. A kernel that takes a span runs the same loop over the same
contiguous memory as a kernel that takes the whole `std::vector`. The
provider doesn't sort anything. The topology's term lists are ordered once at
setup, and each provider holds spans into them.

```cpp
// Setup, once, before the topology is shared: order each term list by region,
// so the terms inside L form one contiguous block. Term order doesn't change the physics.
auto mid = std::stable_partition(bonds.begin(), bonds.end(),
                                 [&](const Bond& b) { return !all_inside(L, b); });
const auto n_outside = static_cast<std::size_t>(mid - bonds.begin());

// A view owns no term data: spans into the topology, plus the charges its electrostatics sees.
struct MmView {
    std::span<const Bond>   bonds;      // likewise angles, dihedrals
    std::span<const double> charge;     // the topology's charges, or a derived array
};

std::span<const Bond> all(top->bonds);
MmView for_u0  {all,                     top->charge};        // the MM end state: every term
MmView for_u1  {all.first(n_outside),    *charge_without_L};  // the QM/MM end state
MmView replaced{all.subspan(n_outside),  top->charge};        // the terms the QM replaces

void bond_kernel(std::span<const Bond> bonds, std::span<const Vec3> x,
                 std::span<Vec3> f, double& energy);          // one plain loop, for every view
```

`charge_without_L` is the one array a view really copies: the topology's
charges with L's set to zero and the boundary redistributed, built once at
setup and held by the Hamiltonian as `shared_ptr<const std::vector<double>>`.
With several masks (several QM regions, a transformation graph), the terms
are ordered by which masks contain them, so each view is a short list of
spans.

What the ordering is and isn't:
- **It happens once,** when the topology is finalized at setup, before it is
  shared. It reorders the topology's own term lists in place. A view doesn't
  sort or copy anything: making a span costs two numbers, a start and a
  length.
- **There is no copy of the terms.** The topology holds one bond list,
  ordered [terms outside L | terms inside L]. The U₀ view covers the whole
  list and the U₁ view covers the first block. Both point into the same
  array.
- **It isn't there to save time by skipping work.** L's few terms are a tiny
  fraction of the list. It is there so that each term is computed once
  without a branch in the loop. The first block is computed once and counts
  for both U₀ and U₁; the second block counts for U₀ only. Excluding a few
  terms with a test on every term would cost a branch on all of them, and
  excluding them with a separate copy would cost memory.
- **Only term lists are reordered, never atoms.** Atom indices, the
  coordinate array and the charge arrays' indexing are the same in both
  Hamiltonians. The nonbonded pair list is a list of atom pairs built from
  the coordinates, so it doesn't depend on term order and both end states
  share it. (A neighbor list may also sort atoms spatially for cache reuse.
  That sort serves both end states alike, because they have the same
  coordinates.)

Both forms of section 2 use the same topology:
- **two-system form:** system A's MM provider uses the U₀ view; system B's
  uses the U₁ view, plus the QM provider;
- **one-system form:** the providers of the table above, each with its view.

The groupfile converter (section 5) maps today's run directly: two groupfile
lines that read the same prmtop, one of them with `&qmmm`, become one topology
and two Hamiltonians.

**Benefits**
- One topology, as section 1 requires. The split between shared and replaced
  terms is stated by the mask, not found by comparing two topologies.
- The kernels see the same contiguous arrays as unmasked MM, so
  vectorization, unrolling and GPU coalescing are those of plain MM.
- Only the charge array is a real copy. It is derived on every rank, never
  broadcast (page 2's rule for derived data), and can't be mistaken for the
  molecule.
- The views can be checked against sander's in-memory edit, term by term.

**Limitations**
- The MM kernels must take spans rather than the topology's vectors. That
  costs nothing if it is done from the start.
- The order of the topology's terms depends on the regions of the
  Hamiltonians that use it. That is an order, not a meaning, but it means the
  topology is finalized after the Hamiltonians are read.
- The mask rules (which boundary terms are kept, how charge is redistributed)
  have to be written once and tested. sander's rules are the reference.
- The summation order differs from sander's, so comparisons agree to
  round-off, not bit for bit.

**Performance**
- Bonded terms: no copy, no indirection, the same loops as unmasked MM.
- Memory: one charge array per distinct mask, under 1 MB for 100 000 atoms,
  shared by every λ window with that mask.
- Setup: one stable partition per term list.

#### Option D: subtract instead of mask

```cpp
// U₁'s MM part = E_MM(everything) - E_MM(terms the QM replaces)
h.providers.push_back({mm_kernels(),      all, TermMask::all(),  Weight::constant(+1), "mm"});
h.providers.push_back({mm_kernels(),      L,   qm_replaced(L),   Weight::constant(-1), "mm"});
h.providers.push_back({qm_plugin("dftb"), L,   TermMask::none(), Weight::constant(+1), "qm"});
```

This is the subtractive (ONIOM) composition of
[page 9](../09-qm-ml-regions.md#2-additive-and-subtractive-composition).

**Benefits**
- The main MM provider never masks anything.
- The replaced MM energy is an explicit number, which is useful for
  debugging.

**Limitations**
- The second provider still needs a view of the replaced terms (option C), so
  masking isn't avoided, only moved.
- Large terms (L's internal electrostatics and 1-4 terms) are computed and
  then subtracted. With fixed-point GPU accumulators, the cancellation costs
  precision.

**Performance**
- The same two charge sets as the other options, plus the subtracted terms.

#### What it costs: vectorization, λ, and the work done once

**Vectorization.** A mask can reach the inner loop in three ways:

| How the mask reaches the loop | Inner loop | Effect on SIMD and unrolling |
|---|---|---|
| a flag per term (option B) | `if (!keep[t]) continue;` | a branch: masked lanes or no vectorization on CPUs, divergence on GPUs |
| a list of term indices | `const Bond& b = bonds[idx[k]];` | no branch, but one more gather per term (bonded loops already gather coordinates by atom index) |
| a contiguous block (option C) or an edited copy (option A) | `for (const Bond& b : view.bonds)` | the plain loop: the same vectorization and unrolling as unmasked MM |

Masking costs nothing in the loop when it is resolved into contiguous data
at setup. Options A and C have the same inner loops. They differ in where
that contiguous data comes from: a second topology, or a block of the one
topology plus one charge array.

**λ.** An MM → QM/MM change uses a linear schedule, U(λ) = (1 − λ)U₀ + λU₁.
With U₀ and U₁ from one evaluation, every λ and dU/dλ = U₁ − U₀ come at no
cost. So the two-system and one-system forms compute exactly the same thing:
U₀ and U₁ each step. Neither form is faster in its λ dependence. The only
question is how much of the work behind U₀ and U₁ is done once.
(Transformations of changing atoms with softcore aren't linear in λ; there
the one-system form's per-provider weights matter. MM → QM/MM is not such a
case.)

**What can be done once, in option A or option C:**
- **Neighbor list.** Both end states have the same particles and the same
  coordinates, so their pair lists are identical, and one list serves both.
  If the two systems run on the same ranks, it is built once. If they run in
  different rank groups, each group builds it, in tandem through the same
  spatial decomposition, or one group builds it and sends it. The pairs
  inside L stay out of the shared list (table above).
- **Terms common to both end states** (bonded terms outside L, and every
  Lennard-Jones pair except L's internal ones): computed once and added to
  both U₀ and U₁. In option A, which terms are common is found by comparing
  the topologies. In option C, it is the complement of the mask.
- **Electrostatics.** U₀ and U₁ differ in the charges (q and q′), so two
  charge sets are needed every step.
  - On the same ranks, one pass handles both: each pair distance is computed
    once, with two accumulators. In PME the B-spline weights are computed
    once, both grids are spread, transformed together as one complex FFT and
    interpolated in one pass.
  - In separate rank groups, they are two PME sums.
  - The potential of q′ at the QM atoms is the QM embedding, so the QM
    provider gets it from the same pass
    ([page 9](../09-qm-ml-regions.md#9-long-range-electrostatics-the-supported-routes)).

| Per step, MM → QM/MM | multisander today | option A or C, shared work done once |
|---|---|---|
| coordinate sets | 2, copied every step | 1 on the same ranks; 2 across rank groups |
| neighbor lists | 2, built independently | 1, or built in tandem across groups |
| bonded terms, Lennard-Jones | twice | once, plus L's few internal terms |
| electrostatics | 2 PME sums | 1 pass with 2 charge sets on the same ranks; 2 PME sums across groups |
| QM | once | once |
| every λ, dU/dλ | from U₀ and U₁ | from U₀ and U₁ |

When the QM calculation dominates (ab initio, DFT), these MM savings mostly
buy fewer ranks and less memory, not a faster step. When it doesn't (DFTB, an
ML potential), the MM part is a real fraction of the step, and doing the
shared work once pays off directly.

#### When a modified copy of the topology is the right thing

The rule: **a subset is a view, changed values are a derived array, and a
whole copy is an export.**
- **Charges** change in value, so they are a derived array: the one real copy
  option C makes, one per distinct mask.
- **The end states differ in particles or in physical MM parameters** (atoms
  appear, types or charges change for physical reasons). Then the topologies
  really are different, or one topology holds every end state's particles
  ([several end states in one topology](#several-end-states-in-one-topology-transformation-graphs)).
  That isn't masking.
- **A provider needs a whole topology in its own format**, for example an
  external MM engine behind the plugin interface, or a legacy code. It gets a
  copy built from the view, owned by that plugin, at setup.
- **Files**, for comparison with sander or for a tool that expects an edited
  prmtop: exported on request, clearly named, and never read back as the
  system.

#### Suggested choice: option C (term blocks as spans, one derived charge array per mask), with the shared work done once; option A only as an export

**Why:** with the masks resolved into contiguous data at setup, options A and
C have the same inner loops. With the shared work assigned once, they have
the same step cost. Performance doesn't decide between them. What decides is
where the knowledge lives:
- In option C, the mask states which terms the QM replaces. The shared terms,
  the shared neighbor list and the second charge array all follow from it on
  every rank, with no second topology to keep consistent, broadcast, or
  mistake for the molecule.
- In option A, the same knowledge has to be recovered by comparing two
  topologies.

Option B's flags cost vectorization for a flexibility nobody uses. Option D
needs the same views and loses precision to cancellation. Option A's copy
stays useful as an exported file for checking the views against sander.

### Virtual sites: TIP4P/Ew and other extra-point models

TIP4P/Ew water has a massless charge site M, placed from O, H1 and H2 each
step. QM codes generally don't accept such sites as QM atoms. If a water
becomes QM, the topology still stays shared:

- **Topology:** every particle, with its kind. M is a **virtual site** with
  zero mass, a charge, and a construction rule from O, H1 and H2. (parm7
  stores M as a zero-mass "atom"; the reader turns it into a virtual site.)
- **State:** virtual sites are never integrated. Before any provider runs,
  they are rebuilt from their frame atoms. That's the same in both end states.
- **Hamiltonian:**
  - The QM provider receives only the **real atoms** of its selection (O, H1
    and H2 of the QM water), so M never reaches the QM code as an atom.
  - Every other charge, including the M sites of the surrounding MM waters,
    reaches the QM code as an embedding point charge, which QM codes accept.
  - The QM water's own M charge belongs to the MM electrostatic terms that the
    QM replaces: present at λ = 0, off at λ = 1 (weight 1 − λ in the
    one-system form). The QM density then represents that water's whole charge
    distribution. Its Lennard-Jones (on O) stays with the MM terms that are
    kept.
- **Forces:** after all providers' weighted forces are summed, the force on
  each virtual site is passed back to its frame atoms through the
  construction rule (chain rule). This happens once per step, the same at
  every λ.

```cpp
struct VirtualSite {
    int site;                        // particle index of M
    std::array<int, 3> frame;        // O, H1, H2
    std::array<double, 3> weights;   // M = w0 O + w1 H1 + w2 H2 (TIP4P/Ew: linear)
};

void step_forces(const System& s, Evaluation& out) {
    build_virtual_sites(s.topology->virtual_sites, s.state.xyz);    // positions of M
    for (const auto& use : s.hamiltonian->providers)
        add_weighted(use, *s.topology, s.state, out);               // QM sees real atoms only
    spread_virtual_site_forces(s.topology->virtual_sites, out.force);  // M → O, H1, H2
}
```

Giving the QM end state its own topology with a 3-site water would make the
two end states differ in particle count. The one-system form would then be
impossible, and the two-system form would need a coordinate mapping every
step. Keeping M in one shared topology avoids both.

### Link atoms and constraints

- **Link atoms** are the mirror image of virtual sites: particles the QM
  provider needs that are not in the topology. The engine places them
  (decided), so they belong to the Hamiltonian's QM/MM coupling and exist only
  for the QM provider.
- **Constraints.** A rigid TIP4P water (SETTLE) that becomes QM usually should
  not stay rigid in its QM end state. Which constraints apply is a modeling
  choice, so it belongs with the Hamiltonian or the integrator settings, not
  the topology. In the one-system form, a constraint that differs between end
  states is a known difficulty, to be discussed separately.

### Suggested choice: model differences in the Hamiltonian, particles in the topology

**Why:** with this split, every QM/MM case above is expressed without a
second topology:
- an MM → QM/MM change;
- the MM terms the QM region replaces (a view per provider, not an edited copy);
- a QM water with an M site;
- link atoms;
- different constraints.

The topology lists particles and MM parameters, which are identical at both
ends. The Hamiltonian says who computes what, at which weight, and the input
file (section 9) says which ranks run each provider.

## 4. What replica exchange and free-energy methods require

This is a checklist, not a choice: what these methods need from the
structures above and from every force provider.

| Method | Needs | Implication |
|--------|-------|-------------|
| Hamiltonian replica exchange, Monte Carlo moves (barostat, others) | energies **and** forces of both candidates; the accepted one continues with its own forces | two evaluation slots per system; the algorithm selects one, with no recomputation |
| TI | dE/dλ every step | per-provider energies plus softcore derivatives (section 2) |
| FEP, MBAR | energies at other λ values, **no forces** | an energy-only path in every provider; per-provider energies recombined, softcore terms re-evaluated |
| Temperature replica exchange | exchanges swap temperatures | temperature is state |
| Nonequilibrium switching (Jarzynski, Crooks) | λ (or another control variable) changed every step; the work recorded | a protocol in the ensemble layer sets the control values (section 1); energies at the old and new values, or dU/dλ, recombined from per-provider energies |
| Umbrella sampling, replica exchange umbrella sampling | windows differ only in a restraint centre; exchanges swap windows | restraint centres are control variables in the state (section 1) |
| PITI | dU/dλ through dp/dλ; energies at every λ for MBAR | parameter sums for the perturbed terms and φ at the perturbed atoms, on output steps only (section 2) |

```cpp
struct Evaluation {
    double energy = 0.0;
    std::vector<double> force;               // 3 * nparticle
    std::vector<double> provider_energy;     // one per ProviderUse, for TI/FEP/MBAR
};

struct ExchangeSlots {
    std::array<Evaluation, 2> eval;          // [current, trial]
    int current = 0;
};

// Hamiltonian exchange attempt: evaluate the trial into the spare slot,
// then keep whichever the algorithm chooses.
void attempt(System& s, ExchangeSlots& slots, const Hamiltonian& partner /* , ... */) {
    Evaluation& trial = slots.eval[1 - slots.current];
    evaluate(partner, *s.topology, s.state, trial, /*forces=*/true);
    if (metropolis_accept(slots.eval[slots.current].energy, trial.energy /* , ... */))
        slots.current = 1 - slots.current;   // trial forces become live
}
```

**Performance notes**
- Two evaluation slots cost one more force array per system (3n doubles),
  small next to neighbor lists and PME grids. Switching slots costs nothing.
- In QM/MM runs the QM provider dominates every evaluation. The energy-only
  path helps FEP/MBAR only for the MM providers, because a QM energy costs
  nearly as much as energy plus forces.

## 5. Reading the existing Amber inputs

**Already decided:** read parm7, rst7, NetCDF, DISANG and mdin
unchanged, and add a new input format with a converter from mdin.

### Suggested choice: read groupfiles through the converter

A groupfile becomes a new-format input with one group per line: equal sizes,
one system each, one task using all of the group's ranks. That reproduces
pmemd's behavior exactly. Users then edit the generated input to use what
the groupfile can't express.

```cpp
RunPlan from_groupfile(const std::vector<std::string>& lines, int world_size) {
    RunPlan plan;
    const int size = world_size / static_cast<int>(lines.size());   // pmemd's rule
    for (const auto& line : lines) {
        const MdinRun run = parse_command_line(line);   // -i, -p, -c, -o ...
        plan.systems.push_back(system_from_mdin(run));
        plan.groups.push_back({.name = run.name, .size = size,
                               .systems = {plan.systems.size() - 1},
                               .tasks = {{"all", 0, size}}});
    }
    return plan;
}
```

**Why:** old inputs keep working, and the engine reads only one plan format.
The converter is the single place that knows groupfile rules.

## 6. Several systems in one run

**The decision:** can one group, and so one rank, hold more than one system?

### Option A: one system per group (the groupfile model)

**Benefits**
- Identical to today.

**Limitations**
- Twelve λ windows need at least twelve ranks.

**Performance**
- A GPU node with few cores can't run more windows than it has cores, even
  when the GPU has room for all of them.

### Option B: a group holds a list of systems

```cpp
struct GroupPlan {
    std::string name;
    int size = 1;                           // ranks in this group
    std::vector<std::size_t> systems;       // indices into RunPlan::systems
    std::vector<TaskPlan> tasks;            // section 8
};
for (auto& sys : my_systems) step(sys);     // stepped in turn, or batched on a GPU
```

**Benefits**
- Many λ windows on one GPU node with few cores.
- Exchanges between systems of one group need no MPI messages.

**Limitations**
- The step loop handles several systems per rank. With no global state
  (page 2) that is natural.

**Performance**
- Systems in a group share its ranks. On a GPU, small systems can be batched
  to fill the device. On CPUs, one system per group is usually faster, and
  the user can still choose that.

### Suggested choice: option B

**Why:** it removes the one-system-per-process limit, the main reason
groupfiles exist, and costs nothing when the user asks for one system per
group.

## 7. Dividing the ranks into groups

**The decision:** how are the ranks divided among groups?

### Option A: equal groups (pmemd's rule)

**Benefits**
- Nothing to specify.

**Limitations**
- Wrong whenever systems differ in cost: an MM system next to a QM/MM one.

**Performance**
- Cheap groups finish each step and wait for the expensive one.

### Option B: a size per group, given in the input

```cpp
Communicator split_into_groups(const RunPlan& plan, const Communicator& world) {
    int color = 0, first = 0;
    for (int g = 0; g < static_cast<int>(plan.groups.size()); ++g) {
        if (world.rank() < first + plan.groups[g].size) { color = g; break; }
        first += plan.groups[g].size;
    }
    return world.split(color, world.rank());           // MPI_Comm_split inside
}

class Communicator {                                    // owns an MPI communicator
public:
    Communicator split(int color, int key) const {
        MPI_Comm out = MPI_COMM_NULL;
        MPI_Comm_split(comm_, color, key, &out);        // C interface
        return Communicator(out);
    }
    int rank() const { int r = 0; MPI_Comm_rank(comm_, &r); return r; }
    ~Communicator() { if (owned_ && comm_ != MPI_COMM_NULL) MPI_Comm_free(&comm_); }
    Communicator(Communicator&& o) noexcept
        : comm_(std::exchange(o.comm_, MPI_COMM_NULL)), owned_(o.owned_) {}
    Communicator(const Communicator&) = delete;         // freeing twice would be a bug
private:
    explicit Communicator(MPI_Comm c, bool owned = true) : comm_(c), owned_(owned) {}
    MPI_Comm comm_ = MPI_COMM_NULL;
    bool owned_ = true;
};
```

At start-up the group sizes must add up to the job's rank count, or the run
stops with a message naming both numbers.

**Benefits**
- Ranks match cost: 32 for the QM/MM system, 2 for an MM reference.

**Limitations**
- The user must know roughly what each system costs.

**Performance**
- Ranks go where the work is. Idle time depends on how well the groups are
  balanced.

### Option C: sizes chosen automatically from estimated costs

**Benefits**
- No tuning by the user.

**Limitations**
- Cost models for QM, ML and MM methods on different hardware are hard to get
  right, and a wrong hidden estimate is worse than a visible choice.

**Performance**
- Only as good as the cost model.

### Suggested choice: option B; option C perhaps later as a helper that suggests sizes

**Why:** the user knows the cost of an ab initio QM region far better than any
model we could ship. Explicit sizes are predictable and easy to check.

## 8. Assigning ranks inside a group to tasks

**The decision:** inside one group, can different ranks run different
providers of the Hamiltonian?

This matters most in QM/MM. MM for a solvated protein may scale to about 32
ranks, while an ab initio QM region in the same system can use hundreds. If
every rank of the group runs every provider, one of them runs at the wrong
scale.

### Option A: every rank of the group runs every provider

**Benefits**
- One communicator per group.

**Limitations**
- The group size must suit every provider at once.

**Performance**
- With 200 ranks the MM part spends most of its time communicating. With 32,
  the QM part runs several times slower than it could.

### Option B: tasks with virtual rank ranges inside the group

The input names the tasks of a group and gives each a range of the group's
**virtual** ranks ("ranks 0–1 of this group"), mapped onto real MPI ranks at
start-up. Each `ProviderUse` names its task (section 1). The engine splits
the group communicator once per task and gives each provider its task's
communicator.

```cpp
struct TaskPlan {
    std::string name;      // matches ProviderUse::task: "mm", "qm", ...
    int first = 0;         // first virtual rank within the group
    int count = 1;
};

Communicator split_into_tasks(const GroupPlan& g, const Communicator& group) {
    int color = -1;
    for (int t = 0; t < static_cast<int>(g.tasks.size()); ++t)
        if (group.rank() >= g.tasks[t].first &&
            group.rank() <  g.tasks[t].first + g.tasks[t].count) { color = t; break; }
    return group.split(color < 0 ? MPI_UNDEFINED : color, group.rank());
}
```

Each step the tasks' results meet on the group communicator. The QM task sends
its energy and the forces on QM and link atoms to the MM task, which sums
everything and integrates. Tasks may also overlap: a rank can belong to several tasks, which it then
runs one after another in the order the input lists them (the same order on
every rank, so collectives stay matched). For example, MM on ranks 0–7 and QM
on ranks 0–127. Then the code above becomes one split per task.
[Page 5](../05-plugins-mpi-and-library-versions.md#7-tasks-that-share-ranks) discusses the trade-off.

**Benefits**
- Each provider runs at the rank count it scales to.
- The layout is written once, in virtual ranks, for any machine.

**Limitations**
- Providers in different tasks exchange data every step, through a defined
  interface (page 5's plugin interface must allow it).

**Performance**
- The QM task gets the ranks it can use, and the MM task doesn't waste ranks
  on communication.
- MM and QM forces come from the same coordinates, so the two tasks run at the
  same time. A step then takes as long as the slower task, not the sum.

### Suggested choice: option B, tasks with virtual rank ranges

**Why:** it is the only option that lets a cheap method and an expensive one
share a system without one of them running at the wrong scale. A group with
one task covering all its ranks is exactly option A.

## 9. The new input format

**Already decided:** a new structured input format (JSON), with a
converter from mdin. Here is what an input with the features above could look
like: an MM → QM/MM transformation in two λ windows plus an MM reference. The
key names are illustrations, not proposed final names.

```json
{
  "topologies": [ { "name": "complex", "file": "complex.parm7" } ],
  "selections": [ { "name": "L", "mask": ":LIG" } ],
  "hamiltonians": [
    { "name": "mm_to_qmmm",
      "providers": [
        { "method": "mm", "selection": "all",
          "except": "qm_replaced(L)", "weight": "1",       "task": "mm" },
        { "method": "mm", "selection": "L",   "terms": "qm_replaced(L)",
          "weight": "1-lambda", "task": "mm" },
        { "method": "qm", "plugin": "dftb", "selection": "L",
          "replaces": "qm_replaced(L)", "weight": "lambda", "task": "qm" } ] },
    { "name": "mm", "providers": [ { "method": "mm", "selection": "all", "task": "mm" } ] }
  ],
  "systems": [
    { "name": "w0.25", "topology": "complex", "hamiltonian": "mm_to_qmmm",
      "coordinates": "eq.rst7", "lambda": 0.25 },
    { "name": "w0.75", "topology": "complex", "hamiltonian": "mm_to_qmmm",
      "coordinates": "eq.rst7", "lambda": 0.75 },
    { "name": "ref",   "topology": "complex", "hamiltonian": "mm",
      "coordinates": "eq.rst7" }
  ],
  "groups": [
    { "name": "window_a", "size": 34, "systems": ["w0.25"],
      "tasks": [ { "name": "mm", "ranks": [0, 1] }, { "name": "qm", "ranks": [2, 33] } ] },
    { "name": "window_b", "size": 34, "systems": ["w0.75"],
      "tasks": [ { "name": "mm", "ranks": [0, 1] }, { "name": "qm", "ranks": [2, 33] } ] },
    { "name": "reference", "size": 2, "systems": ["ref"],
      "tasks": [ { "name": "mm", "ranks": [0, 1] } ] }
  ]
}
```

One topology is read once and shared by all three systems. Two systems share
the `mm_to_qmmm` Hamiltonian and differ only in λ, which is state. The QM/MM
windows get 34 ranks each, 32 of them for QM. The MM reference gets 2.

```cpp
struct RunPlan {                       // what the JSON input becomes
    std::vector<TopologyPlan>    topologies;
    std::vector<SelectionPlan>   selections;
    std::vector<HamiltonianPlan> hamiltonians;
    std::vector<SystemPlan>      systems;
    std::vector<GroupPlan>       groups;
    template <class F> void visit_members(F&& f) {      // page 2, section 4
        f(topologies); f(selections); f(hamiltonians); f(systems); f(groups);
    }
};
```

**Benefits**
- One file describes the whole run, which today takes a groupfile plus one
  mdin per line, and expresses what those can't: shared topologies,
  Hamiltonians that differ in model, several systems per rank, unequal groups,
  and per-provider rank counts.
- The nesting (topologies, Hamiltonians, systems, groups, tasks) is natural in
  JSON and awkward in Fortran namelists.

**Limitations**
- A second format to document next to mdin; the converter keeps the old one
  working.
- Users must learn the three-part model (topology, Hamiltonian, state).

**Performance**
- Read once by rank 0 and broadcast as a `RunPlan` (page 2, section 4). It has
  no effect on the speed of the run.

### Suggested choice: the structure above, names to be settled

**Why:** it follows the three-part model of section 1 directly, so the input
says what the engine does: which molecule, which energy model, which state,
and which ranks run which provider. The groupfile converter writes the same
structure, so the engine has one code path.

## What else it affects

- [Page 2, data structures](../02-data-structures.md): systems are objects; the
  topology and the Hamiltonian are shared read-only through
  `shared_ptr<const ...>`; the plan and the Hamiltonian's polymorphic
  providers are broadcast with the member visitor and the pointer rules. The
  control variables and a PITI parameter view are state; perturbed terms get
  their own type entries in page 2's per-term tables.
- [Page 4, files, input and Python](../04-files-input-python.md): the file
  formats and the Python interface; the input-format part moves here.
- [Page 5, plugins](../05-plugins-mpi-and-library-versions.md): a provider
  receives its task's communicator, reports its energy separately and accepts
  a λ weight; QM plugins receive real atoms plus embedding charges, never
  virtual sites.
- [Page 5, the MPI sections](../05-plugins-mpi-and-library-versions.md#7-tasks-that-share-ranks):
  groups and tasks here are the user-facing side of the rank groups discussed
  there.
- [Page 9, QM and ML regions](../09-qm-ml-regions.md): each QM region is
  a provider in the Hamiltonian with its own selection and task.
