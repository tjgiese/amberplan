# 2. Data structures: topology, Hamiltonian and state

> **Draft (2026-12-05), reorganized for development step 1** (see
> [page 1, the development order](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps)).
> This page gathers every consideration that shapes the data structures: the
> first page 2 (discussed with the operator, 2026-12-02) and the data parts of
> [old page 4](earlier/old-04-input-file-format.md). It ends
> with the [tentative design](#tentative-design) that the later pages adopt.
>
> **Discussion material, not decisions.** The suggested choices below are
> proposals for the planners to discuss; none is approved. The
> [starting assumptions](#starting-assumptions-for-discussion) they rest on
> are listed after the sections, and the
> [tentative design](#tentative-design) names the option suggested for each
> question. Each section compares its question with how GROMACS, LAMMPS and
> sander/pmemd handle it: GROMACS and LAMMPS as their own documentation
> describes them (GROMACS's SIMD pair kernel, in D2.2, as its source code
> shows it), sander and pmemd as the Amber source code shows them (a
> recent developer version; file paths are given from the top of the Amber
> tree). GROMACS and LAMMPS are left out of D2.6, and GROMACS out of D2.12
> and D2.14, because their documentation was not checked on those
> questions. Carried over from
> the first page 2 (2026-12-02): interleaved coordinates
> (D2.2, which gains one option), one vector per term of small [structs](CPP_WORDS.md#struct-and-class)
> (D2.3), members listed once for MPI (D2.12), public data for
> passive structs (D2.14).
>
> **Added 2026-12-09, in D2.2:** how the Lennard-Jones parameters reach the
> SIMD lanes (with 12-6-4), Google AI's comments on the packed layouts and
> Claude's rebuttal, and the suggested choice extended from them.

1. [D2.1 What a system is: topology, Hamiltonian and state](#d21-what-a-system-is)
2. [D2.2 Coordinates, velocities and forces in memory](#d22-coordinates-velocities-and-forces)
3. [D2.3 How the topology is organized](#d23-topology-and-parameters)
4. [D2.4 Control variables: what λ is](#d24-control-variables-what-λ-is)
5. [D2.5 Where the parameters actually used live](#d25-where-the-parameters-actually-used-live)
6. [D2.6 How parameter builders work together](#d26-how-parameter-builders-work-together)
7. [D2.7 End states that differ in atoms](#d27-end-states-that-differ-in-atoms)
8. [D2.8 Parameter-interpolated end states (PITI)](#d28-parameter-interpolated-end-states-piti)
9. [D2.9 Particles that QM/MM adds or treats differently](#d29-particles-that-qmmm-adds-or-treats-differently)
10. [D2.10 Several systems per rank, and replicas](#d210-several-systems-per-rank-and-replicas)
11. [D2.11 What an evaluation produces, and two evaluation slots](#d211-what-an-evaluation-produces-and-two-evaluation-slots)
12. [D2.12 Broadcasting objects with MPI, including pointer members](#d212-broadcasting-with-mpi)
13. [D2.13 Atom indices when the atoms are divided among ranks](#d213-atom-indices-when-the-atoms-are-divided-among-ranks)
14. [D2.14 Private members and accessors, or public data](#d214-private-members-and-accessors-or-public-data)

Then the [starting assumptions](#starting-assumptions-for-discussion) the
suggestions rest on, and the [tentative design](#tentative-design): the
suggested option of each question, and the structures they give in one
listing.

Each option has **Benefits**, **Limitations** and **Performance** lists, and
each decision ends with a **suggested choice** for discussion. Code samples
are modern C++ (C++20): data in standard [containers](CPP_WORDS.md#container),
[owning pointers](CPP_WORDS.md#owning-pointer) (smart pointers),
[raw pointers](CPP_WORDS.md#raw-pointer) and [handles](CPP_WORDS.md#handle) only at the MPI and
plugin C interfaces, and no manual allocation (`new`). The samples in
D2.1–D2.14 are illustrations, simplified to show one idea. The tentative design at the bottom is the exception: it is
proposed code, complete enough for the later pages to build on.

**C++ words used on this page,** each defined on the
[C++ words page](CPP_WORDS.md): [alignas](CPP_WORDS.md#alignas), [base class](CPP_WORDS.md#base-class), [const](CPP_WORDS.md#const),
[container](CPP_WORDS.md#container), [handle](CPP_WORDS.md#handle), [invariant](CPP_WORDS.md#invariant),
[owning pointer](CPP_WORDS.md#owning-pointer), [polymorphic](CPP_WORDS.md#polymorphic),
[raw pointer](CPP_WORDS.md#raw-pointer), [reference](CPP_WORDS.md#reference),
[serialization](CPP_WORDS.md#serialization), [span](CPP_WORDS.md#span),
[struct and class](CPP_WORDS.md#struct-and-class), [template](CPP_WORDS.md#template),
[trivially copyable](CPP_WORDS.md#trivially-copyable), [view](CPP_WORDS.md#view),
[virtual call](CPP_WORDS.md#virtual-call), [virtual function](CPP_WORDS.md#virtual-function).

## Introduction

**Adopted from earlier pages:**
- [Page 1](01-scope-and-roadmap.md): the scope and the phase order, and the
  use-case table's "Data" column, which lists what this page's design must
  serve.

Development step 1 decides the language (C++20), the data structures and the
outline of the parallel strategy. Step 2 then reads parm7, rst7 and the input
into these structures, step 3 computes energies and forces from them, and
every later step adds to them. A field that a later step needs but cannot find
means changing every kernel that touches the structure. So this page collects,
from every use case on page 1, what the data must hold, before any code is
written.

Today's Amber programs are limited by their Fortran heritage: sander and pmemd
keep everything in global memory, so one MPI rank holds exactly one system. A
run with several systems (λ windows, replicas) needs a groupfile that starts
one sander or pmemd instance per system, each with an equal share of the
ranks. pmemd's single topology with common atoms and softcore regions makes
alchemical changes fast, while multisander's independent copies are general
but compute the common atoms twice. QM/MM in sander edits the topology in
memory after reading it, so the same prmtop means different things in
different rank groups.

In C++ a system is an object, so nothing forces one system per rank. The
design proposed here separates three things: the **topology** (the input as
read: what the molecule is), the **Hamiltonian** (how its energy is computed,
including the MM parameters actually used, which **parameter builders** derive from the
topology once at setup), and the **state** (where the system is now:
coordinates, velocities, box, temperature, the values of λ and the other
control variables). Most decisions on this page follow from that split:

- the memory layout of the state, which every kernel touches every step;
- the organization of the topology and of the parameters built from it, read
  constantly but written almost never;
- how parameters change between end states without changing the topology;
- how all of it reaches other MPI ranks, and how it is divided among them.

```mermaid
flowchart TB
    F[("parm7 / rst7 /<br/>input file")] -->|"read once on rank 0,<br/>then broadcast"| T
    subgraph shared["Stored once, read-only during the run"]
        T["Topology<br/>(the input as read)"]
        subgraph H["Hamiltonian"]
            B["parameter builders<br/>(the recipe:<br/>QM region, end states,<br/>REST2, PITI path)"]
            M["MM Hamiltonian parameters<br/>(their output: term blocks,<br/>charge sets)"]
            P["force providers<br/>with weights"]
        end
    end
    T --> B
    B -->|"annotate, then<br/>compile once"| M
    M --> P
    subgraph s0["System 0"]
        S0["State 0<br/>coordinates, velocities,<br/>box, T₀, λ₀"]
    end
    subgraph s1["System 1"]
        S1["State 1<br/>coordinates, velocities,<br/>box, T₁, λ₁"]
    end
    P --> S0 & S1
    PR["protocol<br/>(ensemble layer)"] -->|"sets λ(t)"| S0
    S0 <-->|"exchange: swap T or λ"| S1
```

### Two kinds of components: parameter builders and force providers

This page uses two words for two different jobs. Neither is an Amber term, so
here is what each one means.

**A force provider** is one piece of code that
computes an energy and its forces for one part of the model. Examples: the MM
kernels (bonded terms, nonbonded pairs, PME), a QM program such as DFTB+
called through the plugin interface, or an ML potential. Every force provider is
called the same way: the engine hands it the current coordinates and box
(from the state) and a place to write its results, and the force provider writes its
energy and adds its forces there. The Hamiltonian holds a list of force providers,
each with the atoms or terms it acts on and a weight (a constant, 1 − λ, or
λ). At every step the engine calls each force provider on that list and adds up
their weighted energies and forces.

The purpose is to separate *what computes an energy* from *what uses it*. The
integrator, the thermostat, replica exchange and the free-energy output see
only the summed energy and forces, plus the energy of each force provider for TI and
MBAR. They never need to know whether a force came from MM, QM or ML. That is
what lets QM/MM, MM → QM/MM and ML/MM runs be assembled from the same parts,
and lets a new QM or ML package be added without changing the integrator. In
sander terms: `force()` calls the bonded routines, the Ewald routines and the
QM/MM routine one after the other, in an order written into the code. A
force provider is one of those routines made into a separate unit that is called
the same way as all the others. Which force providers run, and with which weights,
comes from the input instead of being written into `force()`.

**A parameter builder** runs once, at setup, before the first step, and never computes
an energy. It reads the topology and decides which MM terms and charges are
actually used. For example, the QM-region parameter builder marks the bonds, angles and
dihedrals inside the QM region as replaced by QM, and makes a set of charges
with the region's charges zeroed. The parameter builders' output is the **MM
Hamiltonian parameters**, which the MM force providers then compute with. In sander
terms, a parameter builder does what sander's QM/MM setup does when it edits the prmtop
data in memory after reading it. Here the topology stays as read, and the
edits are stored separately in the Hamiltonian, where they also remain as a
record of what changed (D2.5 and D2.6).

Every parameter builder produces MM Hamiltonian parameters and nothing else:
which terms are kept or replaced, which charges, which parameters are changed
or interpolated (PITI). It never places atoms; the structure comes from
tleap, before the run, and the engine places link atoms during the run. What
a QM or ML force provider needs (its atoms, its link-atom rule, its
embedding) is written into the Hamiltonian directly from the input, not by a
parameter builder.

| | Parameter builder | Force provider |
|-|---------|----------|
| When it runs | once, at setup | at every energy evaluation (every step) |
| What it reads | the topology | the state (coordinates, box), and the MM Hamiltonian parameters or its own atoms |
| What it produces | the MM Hamiltonian parameters | an energy and forces |
| Examples | QM-region parameter builder, alchemical end-state parameter builder, [REST2 scaling](METHODS.md#rest2), [PITI](METHODS.md#piti) path | the MM kernels, a QM plugin, an ML plugin |

In the code, `ParameterBuilder` and `ForceProvider` are each a C++
[base class](CPP_WORDS.md#base-class): a list
of functions that every parameter builder (or every force provider) must supply, so the engine
can call any of them the same way. `ForceProviderUse` is one entry in the
Hamiltonian's list: which force provider, on which atoms or term blocks, at which
weight. The tentative design at the bottom of this page shows all three.

### The use case these choices serve

The suggestions have to meet two requirements. They also rest on a few
starting assumptions (CPU first, MPI, fixed regions, ...), which are listed
[after the sections](#starting-assumptions-for-discussion), once the options
they affect have been shown.

- **High performance is a requirement.** Where convenience and speed conflict
  in the inner loops, speed wins. Outside the inner loops (setup, I/O,
  orchestration), clarity wins.
- **Every use case of page 1 must fit:** plain MM, several systems per rank,
  alchemical changes of atoms, PITI, replica exchange and nonequilibrium
  switching, QM/MM, MM → QM/MM, ML/MM, and several QM regions.

## D2.1 What a system is

**The decision:** what makes up one system in a multi-system run, and which
parts can systems share? A value that changes during a run, or differs between
replicas, must not live in a shared part; otherwise every replica needs its
own copy, and every change risks touching data that other replicas share.

### Option A: one object holds everything

```cpp
struct System {                            // sander style: one big object
    std::vector<double> charges, xyz, vel;
    std::vector<Bond> bonds;
    double lambda = 0.0, temperature = 300.0;
};
std::vector<System> replicas(8);           // eight full copies of everything
```

**Benefits**
- Simple: one object to pass around.

**Limitations**
- Replicas copy the topology. Keeping the copies identical is the program's
  job.
- No type tells the reader which members are fixed and which change.
- Two end states with the same atoms but different energy models (MM and
  QM/MM) need two full objects that must agree in every particle.

**Performance**
- Memory and cache: n replicas hold n copies of the bonded terms and
  parameters. For many small replicas sharing a CPU or GPU, the duplicated
  topology crowds the cache.

### Option B: a shared, read-only topology and one state per replica

The first page 2 (2026-12-02) proposed:

```cpp
struct System {
    std::shared_ptr<const Topology> topology;   // shared, read-only
    State        state;                         // owned
};

auto top = std::make_shared<const Topology>(read_parm7("system.parm7"));
std::vector<System> systems;
for (double T : {300.0, 310.0, 321.0, 332.0})
    systems.push_back({top, State{/* ... */ .temperature = T}});
```

**Benefits**
- The type system documents the split. A [`const`](CPP_WORDS.md#const) `Topology` can't be changed by
  a kernel by accident.
- An exchange swaps a few numbers between states (T or λ), never the
  topology.

**Limitations**
- Nothing says how the energy is computed. Two systems with the same atoms but
  different models (MM → QM/MM), or the same atoms with different parameters
  (Hamiltonian replica exchange, REST2), need either a modified copy of the
  topology or model settings scattered elsewhere.

**Performance**
- One topology in memory and in cache for all replicas.

### Option C: three parts: topology, Hamiltonian and state

| Part | Holds | Changes during the run? | Shared between systems? |
|------|-------|------------------------|-------------------------|
| **Topology** | the input as read: every particle (real atoms and virtual sites), names, atomic numbers, masses, charges, types, bonded terms, MM parameters, exclusions, molecules, named selections ("ligand", "QM water", each ligand of a transformation graph) | no; after setup it is the record of the input | yes, when the input is the same |
| **Hamiltonian** | the **parameter builders** (the recipe: QM regions, alchemical end states, REST2 scaling, PITI paths) and the **MM Hamiltonian parameters** they produce (the term lists and charges the MM kernels actually use); the force providers (which method acts on which selection, and with which weight of which control variable); restraints; the QM/MM coupling (embedding, link atoms); the control variables it declares | no (built once at setup; regions are fixed, a [starting assumption](#starting-assumptions-for-discussion)) | yes, when the energy model is the same |
| **State** | coordinates, velocities, box, temperature, time, the current values of the control variables (λ, …), evaluation results; derived: neighbor list, parameter view | yes | never |

```cpp
struct System {
    std::shared_ptr<const Topology>    topology;      // the input as read
    std::shared_ptr<const Hamiltonian> hamiltonian;   // how the energy is computed, with the parameters it uses
    State                              state;         // where it is now
};

struct Hamiltonian {
    std::vector<std::unique_ptr<ParameterBuilder>> parameter_builders; // the recipe (D2.5 and D2.6)
    std::shared_ptr<const MmParameters>            mm;                 // their output: the MM Hamiltonian parameters
    std::vector<ForceProviderUse>                  force_providers;    // who computes what; each has a Weight: a constant, 1 − λ or λ
    std::vector<ControlVariable>                   controls;           // declares that λ exists, by name (D2.4)
};

struct State {
    // coordinates, velocities, box, temperature, time, ...
    std::vector<double> control;     // the current value of each declared control variable, e.g. λ = 0.35
};
```

λ appears in two parts, in two roles. The Hamiltonian holds the **rule**, in
two members: `controls` declares that a control variable named λ exists (one
`ControlVariable`, D2.4), and the `Weight` in each entry of
`force_providers` says whether that force provider is weighted by 1 − λ, by
λ, or by a constant. The state holds the **number** the rule is evaluated at,
in `control`: for example λ = 0.35. A force provider never stores λ; at each
evaluation the engine computes the force provider's weight from the value in
the state.

In general the Hamiltonian is the function U(r; λ, t): its form, its parameters, and how it depends on λ and on
time. The state holds the arguments, which change during a run: r, v, the box,
λ and t. A quick test: if two systems could share it while differing in it, it
belongs to the state. That is why an exchange of λ between replicas is a swap
of two numbers between states, while all replicas share one Hamiltonian.

Sharing follows from the table:
- **Temperature replica exchange:** one topology and one Hamiltonian, shared
  by all systems.
- **Hamiltonian replica exchange with changed parameters or restraints
  (REST2 included):** one topology; one Hamiltonian per distinct set of
  parameters, each with its own parameter builders' output.
- **MM → QM/MM:** one topology, and one Hamiltonian (weighted force providers) or
  two (one per end state).

**Benefits**
- The model can change without the molecule changing, which is what MM → QM/MM
  and ML/MM transformations need.
- The Hamiltonian contains the parameters of the Hamiltonian: what the kernels
  compute with sits next to the force providers that use it.
- The topology stays the input as read. What a parameter builder changed is stored once
  in the Hamiltonian, so it is computed once and stays on record (D2.5).
- Each part is shared exactly as far as it is the same, through
  `shared_ptr<const ...>`.
- QM and ML settings stay out of the topology, which keeps the parm7 meaning
  of "topology" intact.

**Limitations**
- One more object for kernels and plugins. In practice a force provider receives the
  topology and the MM Hamiltonian parameters once at setup, and the state
  every step; the Hamiltonian is what calls it.
- The MM parameters exist twice: as read, in the topology, and as used, in the
  Hamiltonian.

**Performance**
- The Hamiltonian is walked once per step (a few force providers), through
  [virtual calls](CPP_WORDS.md#virtual-call) at the orchestration level. The inner
  loops are inside each force provider and see only [spans](CPP_WORDS.md#span) of
  contiguous data.
- The MM Hamiltonian parameters are a second copy of the bonded terms and
  charges: on the order of 10 MB for 100 000 atoms, per distinct set of
  parameters, shared by every system that uses it. Parameter builders run once, so
  after setup the topology is only a record of the input; its parameter
  arrays could be released, or shared with a plain-MM Hamiltonian. That is a
  memory detail, not a design point.

### How other MD packages do it

- **GROMACS** joins everything before the run: `gmx grompp` reads the
  topology (`.top`), the coordinates (`.gro` or `.pdb`) and the run parameters
  (`.mdp`) and writes one binary run input file (`.tpr`), "the sole input file
  for the MD program". The file describes the whole system and is made once,
  before the run; it is not divided per rank. `gmx mdrun` divides the system
  among its ranks itself
  ([D2.13](#d213-atom-indices-when-the-atoms-are-divided-among-ranks)). The
  topology, the parameters and the state are separated inside the program,
  not in the files.
- **LAMMPS** stores the per-atom data with the atoms: coordinates,
  velocities, forces, type and, depending on the atom style, charge, molecule
  id and the bonds, angles, dihedrals and impropers. The force-field
  coefficients are stored per type in the pair, bond, angle, ... styles
  (`bond_coeff` sets them for each bond type).
- **sander and pmemd** read the topology and its parameters from the prmtop
  (parm7) file and the coordinates from a separate restart file (inpcrd,
  rst7); the prmtop holds no coordinates. Inside the program the prmtop is
  also the Hamiltonian, which is why QM/MM edits it (D2.5): sander reads it
  into its large integer and real arrays, the same arrays its QM/MM setup
  later edits, and pmemd into the arrays of its `prmtop_dat` module.

None of the three keeps a Hamiltonian apart from the topology, as option C
does. The closest is GROMACS's free-energy topology, which carries a second
(B) set of parameters next to the first (D2.7 and D2.8). The three run
one energy model per simulation; option C's split is what lets several
Hamiltonians share one topology on one rank (D2.10).

Sources: [gmx grompp](https://manual.gromacs.org/current/onlinehelp/gmx-grompp.html);
[LAMMPS atom_style](https://docs.lammps.org/atom_style.html),
[bond_coeff](https://docs.lammps.org/bond_coeff.html);
[Amber file formats](https://ambermd.org/FileFormats.php);
Amber source: `AmberTools/src/sander/rdparm.F90` (`rdparm2`, the prmtop
read into sander's arrays), `AmberTools/src/sander/set.F90` (the QM/MM
edits of the same arrays), `src/pmemd/src/prmtop_dat.F90` (pmemd's prmtop
arrays).

### Suggested choice: option C

**Why:** QM/MM free-energy calculations need two systems with identical
particles and different energy models, and Hamiltonian replica exchange needs
replicas with identical particles and different parameters. Neither "the
topology is the Hamiltonian" (pmemd, sander) nor "each system owns everything"
(option A) expresses that without duplication or special cases. Option B is
option C for a run in which every system has the same energy model. Three
parts express every case, and the Hamiltonian holds the parameters it computes
with.

## D2.2 Coordinates, velocities and forces

**The decision:** in the state, do we store n positions as three separate
arrays (`x[n]`, `y[n]`, `z[n]`, the structure-of-arrays or SoA layout), or
as one array of 3n numbers in which each atom's x, y and z sit next to each
other (`x0 y0 z0 x1 y1 z1 ...`, called "interleaved" here)? The same choice
applies to velocities and forces. And do the CPU MM kernels work on that
array directly, or on their own packed copy, sorted in space (option C)?

The architecture draft started from the rule "favor SoA", the usual advice for
GPU codes. For the CPU side that deserves a second look:
- A GPU build copies the state into device buffers anyway, and the GPU code
  can pick its own layout for them.
- An MD code almost never reads one component of a position without the other
  two.

```mermaid
flowchart TB
    subgraph SOA["Option A: separate x, y, z arrays (SoA)"]
        direction LR
        X["x: x0 x1 x2 x3 ..."]
        Y["y: y0 y1 y2 y3 ..."]
        Z["z: z0 z1 z2 z3 ..."]
    end
    subgraph AOS["Option B: interleaved 3×n array"]
        direction LR
        R["xyz: x0 y0 z0 | x1 y1 z1 | x2 y2 z2 ..."]
    end
    P["pair (i, j) from<br/>a neighbor list"] -->|"3 places in memory<br/>per atom"| SOA
    P -->|"1 place in memory<br/>per atom"| AOS
```

A CPU reads memory in cache lines of 64 bytes (8 doubles). A neighbor-list
loop visits atoms in a scattered order. For each atom it touches, option A
loads three cache lines and option B loads one.

### Option A: separate x, y, z arrays (SoA)

```cpp
struct State { std::vector<double> x, y, z, fx, fy, fz; /* ... */ };

void lj_forces(State& s, std::span<const std::pair<int, int>> pairs) {
    for (auto [i, j] : pairs) {
        const double dx = s.x[i] - s.x[j], dy = s.y[i] - s.y[j], dz = s.z[i] - s.z[j];
        const double f = pair_force(dx * dx + dy * dy + dz * dz);
        s.fx[i] += f * dx;  s.fy[i] += f * dy;  s.fz[i] += f * dz;
        s.fx[j] -= f * dx;  s.fy[j] -= f * dy;  s.fz[j] -= f * dz;
    }
}
```

**Benefits**
- Some GPU kernels prefer this layout, so a GPU build could copy the arrays
  without reordering.

**Limitations**
- Every function that handles coordinates needs three arrays (and every C
  interface three pointers).
- Files, ParmEd and most QM and ML codes store `x y z` per atom, so data is
  reordered at every such boundary.

**Performance**
- Pair loops and bonded terms visit atoms in a scattered order and need all
  three components. Each atom costs three cache lines instead of one, and
  three entries in the address-translation cache (TLB).
- Loops over all atoms in order (integrator, thermostat) vectorize well: one
  SIMD load gets 4 or 8 x values. Option B matches this; see below.

### Option B: interleaved 3×n array

```cpp
struct State {
    std::vector<double> xyz, force;        // 3 * natom: x0 y0 z0 x1 y1 z1 ...
    // ...
};

void lj_forces(State& s, std::span<const std::pair<int, int>> pairs) {
    const double* r = s.xyz.data();        // raw view for the hot loop
    double*       f = s.force.data();
    for (auto [i, j] : pairs) {
        const double dx = r[3*i] - r[3*j], dy = r[3*i+1] - r[3*j+1], dz = r[3*i+2] - r[3*j+2];
        const double g = pair_force(dx * dx + dy * dy + dz * dz);
        f[3*i] += g * dx;  f[3*i+1] += g * dy;  f[3*i+2] += g * dz;
        f[3*j] -= g * dx;  f[3*j+1] -= g * dy;  f[3*j+2] -= g * dz;
    }
}

// The integrator is one plain loop over 3 * natom numbers.
void drift(State& s, double dt) {
    for (std::size_t k = 0; k < s.xyz.size(); ++k) s.xyz[k] += dt * s.vel[k];
}

// A C interface (plugin, MPI, file writer) takes one pointer and a count.
extern "C" void plugin_set_coordinates(const double* xyz, int natom);
```

Local raw pointers like `r` and `f` above are not owners: the vectors still
own the memory. They are [views](CPP_WORDS.md#view) that give the compiler the simplest possible
loop. A `std::span` does the same job with a length attached.

**Benefits**
- Matches rst7, NetCDF, ParmEd and the QM and ML codes: no reordering at files
  or plugins.
- One pointer and one count describe the whole array at a C boundary.

**Limitations**
- A loop over one component only (for example a z-density profile) reads
  three times the data it needs. Such loops are rare and outside the inner
  kernels.
- A GPU kernel that wants SoA or padded `float4` data converts at upload and
  download.

**Performance**
- Scattered access (pairs, bonded terms, QM and ML atom selections) costs one
  cache line per atom: up to three times fewer memory loads than option A in
  those loops, which dominate the CPU time.
- Element-wise loops are one loop over 3n contiguous numbers, which vectorizes
  as well as option A, because x, y and z are treated alike.
- With the GPU-resident design, the GPU layout conversion happens only on
  output steps. Its cost is small.

### Option C: interleaved in the state, plus a packed, spatially sorted copy owned by the CPU MM kernels

The state keeps option B's interleaved array, in topology order: that is what
files, plugins, MPI and the QM and ML codes read. The CPU MM force provider
keeps its own working copy of the atoms it computes, in a layout chosen for
its pair loops and bonded terms, in the same way a GPU code keeps its own
device buffers. sander and pmemd already keep such a copy, sorted by the
cells of their neighbor-list grid, for their pair loops (see "How other MD
packages do it" below). The 32-byte layout comes from the Google AI example
code (`docs/examples/GoogleAI_QMMMexample/`, `MM_KERNELS.md`), which packs
each atom into a 32-byte record and sorts the atoms in space before it
builds its neighbor list. Two things make the copy faster to work on than the state:

- **Order in space.** The atoms are sorted by the cell of space they sit in,
  so atoms that are neighbors in space are neighbors in memory. A pair loop
  then reads mostly from cache lines it has just used, instead of jumping
  across the whole array as it does in topology order.
- **A layout made for SIMD.** Each atom's data sits in an aligned block that
  one vector load can read, with nothing the pair loop does not need ("hot"
  data in the copy; velocities, masses and global ids stay in the state, the
  "cold" data).

```mermaid
flowchart LR
    S["State (option B)<br/>xyz: topology order<br/>x0 y0 z0 | x1 y1 z1 ..."]
    O["order: packed slot → global id<br/>(sorted by cell, rebuilt with<br/>the neighbor list)"]
    W["CPU MM working copy<br/>packed, sorted in space<br/>variant C1: 32-byte records<br/>variant C2: GROMACS-style clusters"]
    K["pair and bonded kernels<br/>(packed slots only)"]
    F["forces: packed → state's<br/>force array (+=)"]
    S -->|"gather, every step"| W
    O --> W
    W --> K --> F
```

#### The order in space, shared by both variants

The CPU MM force provider owns the copy. At every neighbor-list rebuild
(every 10–20 steps) it sorts the atoms it computes by cell and records the
order; every step it gathers the coordinates in that order and scatters the
forces back.

A **slot** (type `Slot`) is an atom's position in the working copy: slot 0
is the first entry of every packed array, slot 1 the second, and so on, in
the sorted order. It is a third way to number the same atoms, next to the
**global id** (`AtomId`, the atom's index in the topology) and the **local
index** (`LocalIdx`, its place in a rank's state arrays, D2.13). The
working copy, its neighbor list and its term lists use slots only; the
`SortedOrder` translates between slots and global ids in both directions.
For example, six atoms that the sort puts in the order 3, 0, 5, 1, 4, 2 give

| slot `s` | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| `global_id[s]` (the atom in slot `s`) | 3 | 0 | 5 | 1 | 4 | 2 |

| global id `g` | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---|---|---|---|---|---|
| `slot_of[g]` (the slot of atom `g`) | 1 | 3 | 5 | 0 | 4 | 2 |

An atom this rank does not compute has `slot_of[g] == kNoSlot`. `Slot` is a
32-bit unsigned integer, not a 64-bit index: the neighbor list stores one per
pair, so 4 bytes instead of 8 halve its size, and 4 billion slots per rank is
far more than any rank holds. (The evaluation slots of D2.11 are a
different thing: two result buffers per state.)

```cpp
using Slot = std::uint32_t;                          // a position in the packed copy
constexpr Slot kNoSlot = ~Slot{0};                   // "this atom has no slot here"

struct SortedOrder {                                 // rebuilt with the neighbor list
    std::vector<AtomId> global_id;                   // slot -> global id
    std::vector<Slot>   slot_of;                     // global id -> slot, or kNoSlot
};

// Cells of about half the cutoff; atoms ordered by cell index (or along a
// space-filling curve). Ties are broken by global id, so the order, and with
// it the order in which forces are added, is the same on every run.
SortedOrder sort_by_cell(const AtomArrays& atoms, std::span<const AtomId> mine,
                         const Box& box, double cell_size);
```

Everything indexed by packed slot (the neighbor list, the bonded term lists
the kernels read) is rebuilt together with the order: the rule of
[D2.13](#d213-atom-indices-when-the-atoms-are-divided-among-ranks). The copy
holds the parameters the kernels need (charges, Lennard-Jones types, the
bonded terms) as well as the coordinates, so the MM kernels read nothing
else: see [D2.13, option D](#option-d-every-rank-holds-every-atom-the-mm-kernels-work-on-a-sorted-copy-of-the-ranks-region).

#### Variant C1: 32-byte records per atom (the Google AI example)

The Google AI example's layout. (The loops below index atoms by
[slot](#the-order-in-space-shared-by-both-variants), their position in the
working copy.) x, y and z take 24 bytes; the fourth 8-byte
field holds the atom's value the pair loop needs most. The force record has
the same shape: fx, fy and fz, and in its fourth field the electrostatic
potential at the atom (explained below the code). [`alignas`](CPP_WORDS.md#alignas)(32)
places each record on a 32-byte boundary. Two records fill one
64-byte cache line, and no record straddles two lines.

```cpp
struct alignas(32) PackedAtom {
    double x, y, z;
    double q;                   // charge; the LJ type is in a parallel array (or the
};                              // other way round: see "What still has to be chosen")
static_assert(sizeof(PackedAtom) == 32);

struct alignas(32) PackedForce {
    double fx, fy, fz;
    double phi;                 // electrostatic potential at the atom (below)
};                                                              // 32 bytes

struct PackedAtoms {                         // variant C1's working copy
    std::vector<PackedAtom>   atom;          // one per slot
    std::vector<std::int32_t> lj_type;       // one per slot: row of the LJ table
    std::vector<PackedForce>  force;         // one per slot, zeroed every step
};

// The pair loop: a CSR neighbor list in packed slots, each pair once (j > i).
void nonbonded(PackedAtoms& w, const NeighborCsr& nl, const LjTable& lj) {
    for (Slot i = 0; i < nl.n_rows(); ++i) {
        const PackedAtom ai = w.atom[i];
        double fx = 0, fy = 0, fz = 0, phi = 0;
        for (Slot j : nl.row(i)) {
            const PackedAtom aj = w.atom[j];               // one aligned 32-byte load
            const double dx = ai.x - aj.x, dy = ai.y - aj.y, dz = ai.z - aj.z;
            const double r2 = dx * dx + dy * dy + dz * dz;
            const double c = coulomb(r2);                  // erfc(βr)/r: potential per unit charge
            const double g = pair_force(r2, ai.q * aj.q, lj(w.lj_type[i], w.lj_type[j]));
            fx += g * dx;  fy += g * dy;  fz += g * dz;  phi += c * aj.q;
            w.force[j].fx -= g * dx;  w.force[j].fy -= g * dy;  w.force[j].fz -= g * dz;
            w.force[j].phi += c * ai.q;
        }
        w.force[i].fx += fx;  w.force[i].fy += fy;  w.force[i].fz += fz;  w.force[i].phi += phi;
    }
}
```

`NeighborCsr` (one row of neighbor slots per atom, with the periodic image
of each neighbor that [page 6](06-neighbor-lists.md) adds) belongs to the
neighbor-list page; `LjTable` (the Lennard-Jones parameters by pair of
types) is described in
[the Lennard-Jones parameters in a SIMD pair loop](#the-lennard-jones-parameters-in-a-simd-pair-loop)
below; `pair_force` stands for the real-space Lennard-Jones plus
Coulomb force divided by r, and `coulomb` for the real-space Coulomb
potential of a unit charge, erfc(βr)/r.

**The force record's fourth field: the electrostatic potential.** The pair
loop adds to `phi` of each atom the potential its neighbor creates there:
φ_a = Σ_b q_b f(r_ab), with f the pair function of the electrostatic term.
The electrostatic energy then needs no accumulator of its own:

E_elec = ½ Σ_a q_a φ_a

The ½ is there because each pair appears in the potential of both its atoms.
The formula holds for every MM electrostatic term, because each is a product
of two charges times a function of their positions: the real-space and
reciprocal parts of PME, the Ewald self term, the corrections for excluded
pairs, scaled 1-4 pairs, and softcore Coulomb (whose function also depends
on λ). An energy of that form is quadratic in the charges, so φ_a is also
∂E_elec/∂q_a.

Benefits:
- The potential at every atom comes out of the pass that computes the
  forces. [D2.11](#d211-what-an-evaluation-produces-and-two-evaluation-slots)
  asks for the potential at selected atoms (QM embedding, PITI), and this
  record holds it for all of them.
- dU/dλ for charges that change with λ is Σ_a φ_a dq_a/dλ, with no second
  pass.
- The field was padding before, so it costs no memory.

Limitations:
- The energy is right only once φ is complete: the real-space part from
  this loop, PME's reciprocal part, the self term, the excluded-pair
  corrections and the scaled 1-4 pairs (computed with the dihedrals), all
  added into the same field before E_elec is formed.
- One field holds the potential of one charge set. An MM → QM/MM change
  ([D2.5](#d25-where-the-parameters-actually-used-live)) evaluates two
  charge sets in one pass and needs a second potential, in a parallel
  array.
- It covers the MM–MM energy only. The QM–MM energy of a plugin is not
  quadratic in the MM charges (the QM region polarizes), so the plugin
  reports that energy itself.

Performance:
- One multiply-add per pair for each of the two atoms.
- No extra memory traffic: the 32-byte force record is read and written
  whole anyway, and the SIMD write-back below moves 4 doubles per atom,
  the fourth now carrying φ.

How SIMD uses it: the inner loop takes 4 neighbors at a time (AVX2, 4
doubles per register). Four aligned record loads and a 4 × 4 transpose give
one register of x values, one of y, one of z and one of charges for the 4
neighbors; the force arithmetic then runs on whole registers. The forces and
potentials of the 4 neighbors are written back the same way, transposed.

#### Variant C2: GROMACS-style clusters of W atoms, SoA inside each cluster

The layout GROMACS's CPU kernels use. The sorted atoms are cut into small
clusters of W atoms (W = the SIMD width: 4 doubles for AVX2, 8 for
AVX-512); inside a cluster, x, y, z and q are each W contiguous values, so a
cluster's coordinates are loaded straight into registers with no transpose.
The neighbor list holds pairs of clusters, not pairs of atoms, and the
kernel computes all W × W atom pairs of a cluster pair at once.

```cpp
constexpr int W = 4;                                     // AVX2, double precision

struct alignas(64) Cluster {                             // W atoms close in space: 128 bytes
    std::array<double, W> x, y, z, q;                    // 4 vector loads, no transpose
};                                                       // padding atoms: q = 0
struct alignas(64) ClusterForce { std::array<double, W> fx, fy, fz, phi; };

struct ClusterPair {
    std::uint32_t i, j;                                  // cluster indices
    std::uint32_t mask;                                  // W*W bits: which atom pairs count
                                                         // (exclusions, i == j, each pair once)
    std::uint32_t shift;                                 // periodic image of cluster j (page 6)
};

struct Clusters {                                        // variant C2's working copy
    std::vector<Cluster>                     cluster;    // ceil(n / W), last one padded
    std::vector<std::array<std::int32_t, W>> lj_type;    // per cluster; padding atoms: an inert type
    std::vector<ClusterForce>                force;
    std::vector<ClusterPair>                 pairs;      // the cluster-pair list
    std::vector<std::array<double, 3>>       shift_vec;  // lattice vectors the shifts name, from the box
};

void nonbonded(Clusters& w, const LjTable& lj) {
    for (const ClusterPair& p : w.pairs) {
        const Cluster& ci = w.cluster[p.i];
        const Cluster& cj = w.cluster[p.j];
        const auto [sx, sy, sz] = w.shift_vec[p.shift];  // the image of cluster j: r_j + s
        for (int a = 0; a < W; ++a)                      // each i atom against all W j atoms:
            for (int b = 0; b < W; ++b) {                // the b loop is one SIMD operation
                if (!(p.mask >> (a * W + b) & 1u)) continue;   // a SIMD kernel masks instead
                const double dx = ci.x[a] - cj.x[b] - sx, dy = ci.y[a] - cj.y[b] - sy,
                             dz = ci.z[a] - cj.z[b] - sz;
                const double g = pair_force_cut(dx * dx + dy * dy + dz * dz,   // 0 beyond
                                                ci.q[a] * cj.q[b],              // the cutoff
                                                lj(w.lj_type[p.i][a], w.lj_type[p.j][b]));
                w.force[p.i].fx[a] += g * dx;  w.force[p.j].fx[b] -= g * dx;
                w.force[p.i].fy[a] += g * dy;  w.force[p.j].fy[b] -= g * dy;
                w.force[p.i].fz[a] += g * dz;  w.force[p.j].fz[b] -= g * dz;
            }
    }
}
```

An atom's place in the copy is cluster `slot / W`, lane `slot % W`, so the
bonded kernels and the force scatter can still address single atoms.

Each cluster pair names the periodic image of cluster j it means, as an
index into a short table of lattice vectors that is rebuilt when the box
changes. [Page 6](06-neighbor-lists.md) suggests a periodic image in every
neighbor list from development step 4, and C1's atom-pair list carries one
too. GROMACS and pmemd store one image per group of pairs that share the
same i (pmemd in the top bits of the group's first entry), which saves
memory; the illustration stores one per pair.

#### Comparing the layouts for the pair loop

| | B: the state's interleaved array | C1: 32-byte records | C2: clusters of W |
|---|---|---|---|
| Bytes per atom (x, y, z, charge, LJ type) | 24, + 8 and 4 in other arrays | 32 + 4 in a parallel array | 32 + 4, plus padding atoms in partly filled clusters |
| Reading one neighbor | 1 or 2 cache lines, unaligned; charge from elsewhere | 1 aligned 32-byte load | no per-neighbor load: W neighbors in 4 vector loads |
| SIMD in the pair loop | gathers, which are slow | loads plus a 4 × 4 transpose | direct vector loads, no transpose |
| Neighbor list | atom pairs | atom pairs (CSR rows) | cluster pairs with W × W bit masks |
| Work wasted | none | none | padding atoms, and atom pairs beyond the cutoff inside a listed cluster pair (computed, then masked) |
| Exclusions | a per-pair check | a per-pair check | bits in the mask |
| Lennard-Jones parameters ([below](#the-lennard-jones-parameters-in-a-simd-pair-loop)) | both types from another array, then a table lookup per pair | the 4 neighbors' types from a parallel array, then a gather of 4 table entries | per i atom and j cluster: the W types in one load, then a gather of W table entries |
| Order in space | topology order: scattered | sorted | sorted |
| Code to write and test | the least | a gather, a scatter, the sort | the most: the cluster-pair list builder, masks, padding |

#### The Lennard-Jones parameters in a SIMD pair loop

Every pair needs the Lennard-Jones coefficients of its two atoms. Amber
stores them per pair of atom types, not per atom: parm7 holds A and B for
every pair of types (`LENNARD_JONES_ACOEF` and `LENNARD_JONES_BCOEF`, found
through `NONBONDED_PARM_INDEX`), and, for the 12-6-4 model of metal ions,
a third coefficient C (`LENNARD_JONES_CCOEF`):

E_LJ = A/r¹² − B/r⁶ − C/r⁴ (A in kcal/mol·Å¹², B in kcal/mol·Å⁶, C in
kcal/mol·Å⁴; C = 0 without 12-6-4)

Most entries follow the Lorentz–Berthelot combining rule from each type's
R* and ε, but not all: pair-specific changes (ParmEd's `changeLJPair`, the
12-6-4 coefficients) are written straight into the table, which is why it
is kept per pair. The operator expects custom pair parameters and 40 or
more types.

In a SIMD loop the W lanes of a register hold W different pairs, so the
kernel needs W table entries at once, from W places in the table: a
**gather**. (CPUs have a gather instruction; GROMACS, below, loads the
entries one by one and transposes them instead, as C1 does with
coordinates.) There are three ways to get the parameters into the lanes.

**(a) Each lane keeps its own atom's type, and the kernel gathers from the
table.** The working copy holds the table square, ntypes × ntypes, with
each entry's coefficients side by side, so one 16-byte load fetches an
entry. In C2 each i atom finds its row once per j cluster; the W types of
the j cluster are adjacent in `lj_type` (one load), and their W entries are
loaded and transposed into one register of A values and one of B values.

```cpp
struct alignas(16) LjPair { double a, b; };            // E = a/r¹² − b/r⁶ (kcal/mol, Å)
struct LjPairTable {                                   // built in the working copy at each rebuild
    int ntypes = 0;
    std::vector<LjPair> entry;                         // ntypes * ntypes; row = type of atom i
    const LjPair* row(std::int32_t t) const { return entry.data() + std::size_t(t) * ntypes; }
};

// C2: i atom a of cluster p.i against the W atoms of cluster p.j
const LjPair* row = table.row(w.lj_type[p.i][a]);      // a view into the table
const auto&   tj  = w.lj_type[p.j];                    // W adjacent types: one load
// row[tj[0]] ... row[tj[W-1]]: W loads of 16 bytes, transposed into a register
// of a values and a register of b values for the W pairs at once
```

`row` is a [view](CPP_WORDS.md#view): the table's vector still owns the
memory.

**(b) Per-atom parameters and the combining rule.** When every entry
follows the rule, the table is not needed: each slot holds its atom's σ/2
and √ε, read like its coordinates, and each pair's σ and ε take two
arithmetic operations.

```cpp
struct alignas(64) ClusterLj { std::array<double, W> half_sigma, sqrt_eps; };   // per cluster
// σ = half_sigma_i + half_sigma_j (Å), ε = sqrt_eps_i * sqrt_eps_j (kcal/mol),
// E = 4ε[(σ/r)¹² − (σ/r)⁶]
```

**(c) One type per cluster.** The atoms of each cell are sorted by type
before they are cut into clusters, so the W atoms of a cluster share one
type. A cluster pair then needs one table entry, read once and copied into
every lane (a broadcast). This is Google AI's proposal (see
[Google AI's comments](#google-ais-comments) below).

```cpp
struct ClusterMeta { std::int32_t lj_type, count; };              // per cluster: one type, real atoms
const LjPair e = table.row(meta[p.i].lj_type)[meta[p.j].lj_type]; // once per cluster pair
```

| | (a) a type per lane, gathered | (b) per-atom parameters | (c) one type per cluster |
|---|---|---|---|
| Works with any table (pair changes, 12-6-4) | yes | no: only when every entry follows the rule | yes |
| Parameter loads in C2 | per i atom and j cluster: W types (one load) and W entries | two vector loads per cluster, like the coordinates | one entry per cluster pair |
| Cost elsewhere | none | none | clusters padded per cell and type: wasted lanes (see [the rebuttal](#claudes-rebuttal-to-google-ais-comments)) |
| Used by | GROMACS with a table; pmemd, one pair at a time | GROMACS with a combining rule | neither GROMACS nor pmemd |

**12-6-4.** C is nonzero only for pairs that involve a 12-6-4 ion, the
ions' rows and columns of the table: usually a handful of atoms, though
their pairs go wherever the ions' neighbors are. There are two ways to
carry it. Either every entry holds A, B and C (padded to 32 bytes) and one
kernel always computes the r⁻⁴ term, or a kernel variant with C is chosen
once per run when the topology has C coefficients, while the plain kernel
keeps its 16-byte entries. pmemd does the second, with a separate copy of
its pair loop; in C++ the variant is the same kernel
[template](CPP_WORDS.md#template) compiled twice.

```cpp
struct alignas(32) LjPair1264 { double a, b, c, unused; };   // E = a/r¹² − b/r⁶ − c/r⁴: 32 bytes
template <class Entry>                                        // LjPair or LjPair1264
void nonbonded(Clusters& w, std::span<const Entry> table, int ntypes);
// chosen once per run: nonbonded<LjPair1264> only when the topology has C coefficients
```

#### How other MD packages do it

- **GROMACS** builds its pair list from spatially defined clusters of
  particles, mostly 4, and lists pairs of clusters: 4 × 4 in most cases,
  4 × 8 for its GPU kernels and its AVX-256 single-precision kernels, 4 × 2
  for its SSE double-precision kernels. The kernels compute many pair
  interactions at once on SIMD (CPU) or SIMT (GPU) hardware and check the
  cutoff per pair. All particles are first put on a neighbor-search grid
  whose cells are at least half the cutoff wide. That is variant C2.
- **LAMMPS** reorders each process's own atoms in space every so often
  (`atom_modify sort`, on by default, every 1000 steps), so it sorts its
  main atom arrays in place instead of keeping a sorted copy. Its neighbor
  lists hold atom pairs. Its KOKKOS package chooses the memory layout of its
  arrays at compile time, per device.
- **sander and pmemd** (with PME) keep the coordinates in topology order and
  give their pair loop a second copy, the "image" coordinates, sorted by the
  cells of the neighbor-list grid and refreshed from the coordinates every
  step. sander's pair loop reads the image coordinates and adds each force
  straight into the atom's force through a back pointer from image to atom
  (`bckptr`). pmemd keeps, per image, the interleaved coordinates
  (`gbl_img_crd`) and, in parallel arrays, the charge and the Lennard-Jones
  type, with maps from atom to image and back; the image forces are added
  back to the atoms. That is option C's order in space, with option B's
  interleaved layout inside the copy. **pmemd.cuda** sorts the atoms into
  cells and, inside each cell, along a Hilbert space-filling curve.
- **The Google AI example** in `docs/examples/` packs 32-byte records and
  sorts them by cell before each neighbor-list build: variant C1.

The contrast that matters for us: GROMACS and LAMMPS are MM codes first, and
both organize their main data around the pair loop. GROMACS commits to a
cluster layout; LAMMPS sorts the arrays everything else reads, which works
because every part of LAMMPS addresses atoms through its own per-process
index. Our design keeps the state in topology order for the QM and ML codes,
files and plugins, and leaves the pair-loop layout to a copy inside the MM
force provider, as sander and pmemd already do with their image
coordinates; what the copy adds to theirs is the packed layout (records or
clusters). Sorting the state itself, as LAMMPS does, is a fourth
possibility: it saves the copy but puts a sorted order in front of every
plugin and file writer.

**The Lennard-Jones parameters, 12-6-4 and the exclusions inside the pair
kernel,** as the source code shows them (LAMMPS and sander were not checked
on these points):
- **GROMACS**'s SIMD kernel, when the parameters come from a table, loads
  each j atom's parameters by that atom's type from the row of the i atom's
  type (`gatherLoadTranspose(nbfpI[i], type + aj, ...)`): way (a) above.
  With a combining rule it reads per-atom parameters (`ljc`) instead: way
  (b). Each cluster pair's exclusion bits (`l_cj[cjind].excl`) become a SIMD
  mask in the same kernel, which also computes the Ewald correction of the
  excluded pairs within the cutoff. The same kernel source serves every
  SIMD instruction set, AVX2 included.
- **pmemd** looks up the table index of every pair,
  `ic = ico(iaci + img_iac(img_j))`, then the coefficients `cn1(ic)` and
  `cn2(ic)`: way (a), one pair at a time. With 12-6-4 (`lj1264`) it reads
  `LENNARD_JONES_CCOEF` into `gbl_cn6` and runs a separate copy of its pair
  loop that adds the C term; the ordinary loop has no C term. Excluded
  pairs never enter its pair list, and a separate pass, `nb_adjust`,
  computes their Ewald correction. Each group of pairs with the same i atom
  stores one periodic translation index, in the top bits of the group's
  first entry.

Sources: the GROMACS reference manual, "Molecular dynamics" (pair lists and
the neighbor-search grid,
<https://manual.gromacs.org/current/reference-manual/algorithms/molecular-dynamics.html>);
the GROMACS source, `src/gromacs/nbnxm/kernels_simd_4xm/kernel_inner.h`,
release 2023
(<https://github.com/gromacs/gromacs/blob/release-2023/src/gromacs/nbnxm/kernels_simd_4xm/kernel_inner.h>:
the parameter loads and the exclusion masks);
the LAMMPS documentation of `atom_modify`
(<https://docs.lammps.org/atom_modify.html>) and of the KOKKOS package
(<https://docs.lammps.org/Speed_kokkos.html>);
Amber source: `AmberTools/src/sander/nonbond_list.F90` (`grid_image`, the
image coordinates in cell order), `AmberTools/src/sander/ew_directe.h`
(forces added through the back pointer), `src/pmemd/src/img.F90` (the image
arrays), `src/pmemd/src/nb_pairlist.F90` (`adjust_imgcrds`, the refresh
every step; excluded pairs left out of the list),
`src/pmemd/src/cuda/kNeighborList.cu` (the Hilbert curve),
`src/pmemd/src/pairs_calc.i` (the lookup per pair, the translation index),
`src/pmemd/src/pairs_calc_lj1264.i` (the C term),
`src/pmemd/src/prmtop_dat.F90` (`LENNARD_JONES_CCOEF`),
`src/pmemd/src/pme_force.F90` (the choice of pair loop),
`src/pmemd/src/nb_exclusions.F90` (`nb_adjust`).

#### What still has to be chosen

- **C1 or C2.** C2 does the least memory work per pair and is the
  established CPU layout in GROMACS; C1 is simpler, keeps an atom-pair list,
  and is what the example code does. A benchmark of the first Lennard-Jones
  plus real-space Coulomb kernel, on the acceptance test's systems, settles
  it. The benchmark kernel must be a realistic one: a solvated protein with
  its full Lennard-Jones type table, real-space Ewald, the exclusions, and
  a 12-6-4 ion. With a single Lennard-Jones type and no exclusions, the
  parameter gathers and (in C2) the exclusion masks that a real kernel pays
  for are missing, and the comparison misleads.
- **What fills the fourth field** (C1): the charge, with the LJ type in a
  parallel array (as above), or the LJ type, with the charge in a parallel
  array. The kernel needs both; the field should hold the one read in the
  innermost arithmetic. The force record's fourth field holds the
  electrostatic potential (above); the alternative is to leave it as
  padding and accumulate the energy separately.
- **The order in space:** plain cell order, or a space-filling curve
  (Morton or Hilbert order), which keeps more neighbors close in memory.
- **What else reads the copy:** the bonded terms (option D of D2.13
  runs all of a rank's MM work on it) and PME's charge spreading.
- **Precision:** doubles, for the reference build. A later mixed-precision
  build could store coordinates relative to each cell as floats, which
  halves the record; the layout would change inside the kernels only.

**Benefits**
- The pair loop reads each neighbor with aligned loads and from nearby
  memory: the two things option B's state layout cannot give it.
- The state keeps option B's layout, so files, plugins and MPI are unchanged.
- The same idea as a GPU's own buffers: the kernels pick their layout, and
  nothing outside the CPU MM force provider sees it.

**Limitations**
- A gather and a scatter every step, and a sort at every neighbor-list
  rebuild, all written once inside the force provider.
- A second layout to test against the reference: a plain option-B kernel is
  kept as the reference implementation.
- Packed slots are a second index space; the lists in packed slots are
  rebuilt with the order.

**Performance**
- The gather and the scatter cost a few tens of bytes per atom per step,
  small next to a pair loop that visits each atom several hundred times.
- C1: one cache line per neighbor instead of 1.33 on average, and aligned
  loads. C2: no per-neighbor loads at all, at the cost of some wasted pairs.
- Sorting in space reduces cache misses in both variants; with option B in
  topology order, a neighbor list jumps across the whole array.
- Neither variant has been measured on our kernels; the benchmark above is
  what chooses between them.

### Google AI's comments

In a second Google AI conversation (not the QM/MM example code that C1's
layout comes from), the operator asked Google AI five questions about
variants C1 and C2:
- which layout gives the better SIMD computation on a CPU;
- how a Lennard-Jones table of A and B coefficients by pair of types can be
  read without breaking SIMD;
- the same with custom pair parameters and 40 or more types;
- with the 12-6-4 potential;
- with the real-space Ewald term in the same loop.

The answers are in
[`docs/examples/GoogleAI_NonbondEval/simd_md_1264_ewald_guide.pdf`](../examples/GoogleAI_NonbondEval/simd_md_1264_ewald_guide.pdf);
the questions, verbatim, are in
[`docs/sources/operator-session-2026-12-09.md`](../sources/operator-session-2026-12-09.md).
The design Google AI would choose:

1. **Variant C2.** A cluster's x, y, z and q load straight into registers;
   C1's records need shuffles first. C1 is better only when atoms are
   mostly used one at a time.
2. **One Lennard-Jones type per cluster** (way (c) of
   [the Lennard-Jones parameters in a SIMD pair loop](#the-lennard-jones-parameters-in-a-simd-pair-loop)).
   For 40 or more types with custom pair parameters, it sets aside a table
   held in registers (good for up to 4–8 types) and per-atom parameters
   (combining rules only). Instead it sorts the atoms by type when the
   neighbor list is built, so that the W atoms of a cluster share one type,
   and a cluster pair needs one table lookup, broadcast to every lane. It
   calls the sort a small counting sort every 10–20 steps, and says that
   GROMACS and LAMMPS use these strategies.
3. **The type and the number of real atoms inside the cluster.** Padding
   atoms are placed far away (10¹⁰ Å), so that the cutoff test removes them
   with no extra instruction:

   ```cpp
   struct alignas(64) Cluster {          // Google AI's cluster
       std::array<double, W> x, y, z, q;
       std::uint16_t type;               // shared by all W atoms
       std::uint8_t  count;              // real atoms, 1..W; the rest are padding
   };
   ```
4. **12-6-4 in every table entry.** Each entry holds the three coefficients,
   padded to 32 bytes, and one kernel without branches computes the r⁻⁴
   term for every pair, also where C = 0.
5. **Real-space Ewald in the same loop,** reusing r² and 1/r², with erfc
   and exp computed by a polynomial approximation in the SIMD registers.
6. **No exclusion masks in the cluster kernel,** unless the CPU has AVX-512
   mask registers. The kernel computes every pair, and a separate pass over
   the excluded pairs subtracts their Lennard-Jones and full Coulomb terms,
   which leaves their Ewald correction, −qᵢqⱼ erf(βr)/r.

### Claude's rebuttal to Google AI's comments

**What this rebuttal is about: how to build C2, not whether to choose C2
or C1.** Google AI's points 2, 3, 4 and 6 are changes to C2 as this page
describes it. The rebuttal rejects those four changes and keeps C2 as
GROMACS builds it: clusters formed by position in space, a Lennard-Jones
type per lane, exclusion masks. Nothing below is an argument for C1; the
choice between C1 and C2 stays with the benchmark, for the reason the
suggested choice below gives. Every point was checked against the GROMACS
or pmemd source code, or computed; the lane counts are estimates and are
marked as such.

Points 1 and 5 agree with this page. Points 2, 3, 4 and 6 would change the
data structures, and none of them is suggested here, for the reasons below.
Remarks on Google AI's code that do not bear on the data structures (the
accuracy of its erfc approximation; units and coefficient names that differ
from Amber's) are in
[`CLAUDE_REBUTTAL.txt`](../examples/GoogleAI_NonbondEval/CLAUDE_REBUTTAL.txt),
next to the PDF.

- **C2 (point 1): agreed, as far as it goes.** Its argument is the one the
  [comparison table](#comparing-the-layouts-for-the-pair-loop) already
  credits to C2, and nothing in this rebuttal weakens it. But it counts
  only memory loads, and leaves out costs a real kernel has: the parameter
  gathers (in both variants), and in C2 the exclusion masks and the pairs
  beyond the cutoff that it computes and throws away. A measurement weighs
  those; the argument alone does not choose C2.
- **One type per cluster (point 2) works against the order in space.** A
  cluster is worth having because its W atoms are close together: a
  cluster pair is listed when the two clusters come within the cutoff, and
  every atom pair inside it that is beyond the cutoff is computed and
  thrown away. Sorting by type allows two arrangements, both costly:
  - Sorting the whole system by type: the W atoms of a cluster come from
    anywhere in the box, nearly every cluster pair comes within the cutoff,
    and the cluster-pair list no longer saves work.
  - Sorting by type inside each cell: the clusters stay compact, but each
    cell's atoms of each type round up to a multiple of W. A cell half the
    9 Å cutoff wide (about 90 Å³) holds about 9 atoms. In water (3 oxygens,
    6 hydrogens) they fill 9 of 12 lanes. In a protein, 9 atoms spread over
    about 6 types fill 6 clusters, 9 of 24 lanes, and a pair of two such
    clusters does useful work in about one lane pair in seven. These are
    estimates, not measurements.

  What it saves is a gather that costs less than it looks: in C2 one gather
  per i atom and j cluster serves W pairs, next to the erfc and exp
  arithmetic that every pair pays for.
- **GROMACS and pmemd do not sort by type.** GROMACS's SIMD kernel gathers
  each lane's parameters by type (way (a)) and uses per-atom parameters
  (way (b)) only under a combining rule; pmemd looks up every pair's type.
  Both are described in "How other MD packages do it" above. LAMMPS was not
  checked.
- **The type and the count belong beside the cluster, not in it
  (point 3).** Three bytes added to a 128-byte struct with
  [`alignas`](CPP_WORDS.md#alignas)(64) make it 192 bytes: the cluster no
  longer fills exactly two cache lines, which was Google AI's own argument
  for C2, and a third of every cluster's memory is padding. C2 above keeps
  the types in a parallel array, `lj_type`. The far-away padding atoms do
  work, and could replace C2's padding atoms with zero charge; that is a
  detail of the kernel.
- **12-6-4 (point 4).** With C in every entry, every pair of every run that
  uses the kernel pays for the r⁻⁴ term and for entries twice the size,
  though C is nonzero only in the 12-6-4 ions' rows of the table. A kernel
  variant chosen once per run, as pmemd does, leaves the plain kernel
  unchanged and is just as free of branches.
- **Exclusions without masks (point 6).**
  - Google AI's own AVX2 kernel already masks: its cutoff test is a compare
    and a bitwise AND. An exclusion mask is one more AND; no AVX-512 is
    needed.
  - GROMACS masks the exclusions in the same kernel on every instruction
    set, and computes the excluded pairs' Ewald correction there.
  - Computing and then subtracting means computing the repulsion of bonded
    atoms first (ff14SB parameters): about 6,500 kcal/mol for two bonded
    aliphatic carbons (Amber type CT, 1.526 Å apart), about 34,000 kcal/mol
    for a carbon and its hydrogen (CT–HC, 1.09 Å), each removed again by
    the second pass. In double precision what remains is accurate enough.
    In single precision, as a later mixed-precision build would use, each
    such pair leaves an error of 4 × 10⁻⁴ to 2 × 10⁻³ kcal/mol, over tens
    of thousands of bonded pairs.
  - In C1 the question does not arise: as in pmemd, excluded pairs are
    left out of its atom-pair list, and a separate pass computes their
    Ewald correction. In C2 the mask stays.

### Suggested choice: option C: the interleaved state, and a packed, spatially sorted layout in the CPU MM kernels from the start

Option C has two parts: the state, laid out as in option B, and a packed
copy of the atoms for the CPU MM kernels (variant C1 or C2).

**Why:**
- **The state uses option B's layout,** interleaved and in topology order,
  because the work outside the MM kernels (files, plugins, MPI, QM and ML
  codes, the integrator) reads coordinates that way. The SoA argument
  (option A) comes from GPUs, and the GPU code keeps its own buffers in its
  own layout.
- **The CPU MM kernels get their own packed, sorted copy** from the first
  version, rather than adding it later: the pair loop is where the CPU time
  of an MM step goes, and the order in space and an aligned layout are what
  it needs. Since the copy belongs to the CPU MM force provider, nothing
  outside it depends on the choice.
- **C1 or C2: the benchmark of the first pair kernel decides.** This page
  does not choose between them yet, and the rebuttal above does not either:
  it rejects Google AI's changes to C2, not C2 itself. C2 moves the least
  memory per pair and is GROMACS's design. C1 is simpler code and computes
  fewer pairs beyond the cutoff: C2 computes every atom pair of a listed
  cluster pair (padding lanes included), then throws away those beyond the
  cutoff. Our reference kernel works in double precision with an accurate
  erfc, so each thrown-away pair costs more than in a fast single-precision
  kernel, and that could cancel what C2 saves in memory traffic. Only a
  measurement shows which effect is larger. The benchmark uses a realistic
  kernel: a solvated protein from the acceptance tests with its full
  Lennard-Jones type table, real-space Ewald, the exclusions, and a 12-6-4
  ion. A plain kernel that reads the state's interleaved array directly
  (option B) is kept as the reference both are tested against.
- **The Lennard-Jones parameters:** each lane keeps its own atom's type,
  and the kernel gathers from a square table of {A, B} entries built in the
  working copy (way (a) of
  [the Lennard-Jones parameters in a SIMD pair loop](#the-lennard-jones-parameters-in-a-simd-pair-loop)),
  as GROMACS does with a table. Per-atom parameters with the combining rule
  (way (b)) can come later, as a faster kernel for topologies whose table
  follows the rule throughout. Not one type per cluster (way (c)): see
  [Claude's rebuttal](#claudes-rebuttal-to-google-ais-comments) above.
- **12-6-4:** a kernel variant chosen once per run when the topology has C
  coefficients, with 32-byte {A, B, C} entries; the plain kernel and its
  16-byte entries are unchanged.
- **Exclusions:** C2 masks them inside the kernel, which also computes
  their Ewald correction; C1 leaves them out of its atom-pair list and
  corrects them in a separate pass, as pmemd does.
- **Periodic images:** every entry of either list names its lattice shift
  ([page 6](06-neighbor-lists.md)), or every group of entries with the same
  i, as GROMACS and pmemd do.
- [D2.13](#d213-atom-indices-when-the-atoms-are-divided-among-ranks)'s
  option D builds on this: the working copy covers a region of space per
  rank.

## D2.3 Topology and parameters

**The decision:** how does the topology hold atoms, bonded terms,
exclusions, named selections and parameters? The topology holds the
parameters as read; the parameters actually used are built from them
(D2.5) and stored in the same layout.

```mermaid
flowchart TB
    subgraph A["Option A: two long arrays"]
        IA["ints: natom | nbond | bond i,j,type ... | angle i,j,k,type ..."]
        RA["reals: charges ... | masses ... | bond k, r0 ..."]
    end
    subgraph B["Option B: one vector per field"]
        B1["bond_i | bond_j | bond_type"]
    end
    subgraph C["Option C: one vector per term,<br/>each entry a small struct"]
        C1["bonds: {i, j, type} {i, j, type} ..."]
        C2["bond_types: {k, r0} {k, r0} ..."]
    end
```

### Option A: one integer array and one real array, with accessors

The classic Fortran Amber layout: every integer in one array, every real in
another, and an offset table saying where each section starts.

```cpp
class Topology {
public:
    int nbond() const { return ints_[1]; }
    std::span<const int> bond_atoms() const {          // i, j, type, i, j, type, ...
        return {ints_.data() + off_.bonds, 3 * static_cast<std::size_t>(nbond())};
    }
    void set_charge(int atom, double q) { reals_[off_.charges + atom] = q; }
private:
    struct Offsets { std::size_t bonds = 0, charges = 0 /* one per section */; };
    std::vector<int>    ints_;
    std::vector<double> reals_;
    Offsets             off_;
};
```

**Benefits**
- Two MPI calls broadcast the whole topology.
- Maps directly onto parm7's `%FLAG` sections.

**Limitations**
- Every field needs a hand-written accessor and an offset entry. A wrong
  offset silently reads another section's numbers.
- Adding atoms or terms (a link atom, a restraint) shifts every later section.
- Strings and booleans fit neither array; the types say nothing about meaning.

**Performance**
- Inside a kernel, the same as option C once the span is taken.
- Building and resizing is slow (every later section moves), but that happens
  at setup.

### Option B: one vector per field

```cpp
struct Topology {
    std::vector<double> charges, masses;
    std::vector<int> bond_i, bond_j, bond_type;   // one entry per bond
    std::vector<double> bond_k, bond_r0;          // one entry per bond type
};
```

**Benefits**
- Every field is named and typed.

**Limitations**
- A bond is split across three vectors that must stay the same length. Adding
  or sorting bonds must update all three together.

**Performance**
- Bonded kernels read i, j and type together, so each bond costs three
  scattered loads: the SoA problem of D2.2 again.

### Option C: one vector per term, each entry a small struct

```cpp
struct Bond      { int i, j, type; };         // what a bond kernel reads together
struct BondType  { double k, r0; };           // E = k (r - r0)^2, k in kcal/mol/Å²
struct Angle     { int i, j, k, type; };
struct AngleType { double k, theta0; };       // E = k (θ - θ0)^2, k in kcal/mol/rad²

struct Topology {
    // per atom: fields often used alone stay separate vectors
    std::vector<std::string> atom_names;
    std::vector<double>      charges, masses;
    std::vector<int>         atom_types;
    // per term: what a kernel reads together sits together
    std::vector<Bond>        bonds;
    std::vector<BondType>    bond_types;
    std::vector<Angle>       angles;
    std::vector<AngleType>   angle_types;
    ExclusionList            exclusions;
    std::vector<Molecule>    molecules;       // for the MC barostat
    std::vector<Selection>   selections;      // named atom sets: ligand, QM water ...
};

double bond_energy(const Topology& top, std::span<const double> xyz) {
    double e = 0.0;
    for (const auto& [i, j, type] : top.bonds) {
        const auto& [k, r0] = top.bond_types[type];
        const double d = distance(xyz, i, j) - r0;
        e += k * d * d;
    }
    return e;
}
```

**Benefits**
- A bond is one object. It can't be half-added, and sorting or selecting
  bonds (for example those inside a QM region) is one standard algorithm.
- Self-documenting: names, types, and the energy formula next to the data.
- `Bond` and `BondType` are [trivially copyable](CPP_WORDS.md#trivially-copyable), so vectors of them can cross
  MPI or a C interface as raw bytes.

**Limitations**
- Many members to broadcast; D2.12 answers that.

**Performance**
- One contiguous record per term, read sequentially: the best access pattern
  for bonded loops. The hardware prefetcher streams the term array.
- Per-atom fields used alone (charges for the PME grid, masses for the
  integrator) stay contiguous.
- A GPU may want bonded terms reordered (by type, by thread block). That is a
  one-time upload step, because the topology does not change.

### How other MD packages do it

- **sander and pmemd** read the same prmtop file. In it, each bond is a
  record of three integers in one flat integer array (`BONDS_INC_HYDROGEN`,
  `BONDS_WITHOUT_HYDROGEN`): its two atoms, stored as offsets 3·(atom − 1)
  into the interleaved coordinate array "for runtime speed", and a bond type.
  The parameters are arrays over the types: `BOND_FORCE_CONSTANT` (k in
  kcal/mol/Å², E = k (r − r0)²) and `BOND_EQUIL_VALUE` (r0 in Å). Angles are
  records of four integers, dihedrals of five, and a dihedral's type indexes
  five parameter arrays; a negative fourth atom marks an improper. In memory
  the two programs differ:
  - **sander** reads each bond section into its one large integer array, as
    three separate lists (first atoms, second atoms, types), and keeps the
    offsets: its bond loop indexes the coordinates with them directly. That
    is option A's storage, with option B's one list per field inside it.
  - **pmemd** reads each bond into a record of its two atoms and its type
    (`bond_rec`: `atm_i`, `atm_j`, `parm_idx`), turning the offsets back into
    atom numbers, and keeps the parameters in arrays over the types
    (`gbl_rk`, `gbl_req`). That is option C, with a type index in each
    record.
- **LAMMPS** stores bonds, angles, dihedrals and impropers "on a per-atom
  basis", so they travel with their atoms between processors, and the
  coefficients per type (`bond_coeff`, `angle_coeff`, ...).
- **GROMACS** topology files list each interaction with its atoms and,
  optionally, its parameters, B-state parameters included; the manual's
  tables mark which parameters can be interpolated in free-energy runs.

All three refer to parameters through a type, which keeps the parameter
tables small. Option C can do the same (a type index in each struct, as
pmemd's `bond_rec` has) or keep the parameters in the struct; the choice
does not change the layout of the term lists. LAMMPS's per-atom storage
suits domain decomposition, because the terms move with the atoms; this
page keeps the terms global and derives each rank's local terms instead
(D2.13).

Sources: [Amber file formats](https://ambermd.org/FileFormats.php);
[LAMMPS atom_style](https://docs.lammps.org/atom_style.html),
[bond_coeff](https://docs.lammps.org/bond_coeff.html);
[GROMACS topology file formats](https://manual.gromacs.org/current/reference-manual/topologies/topology-file-formats.html);
Amber source: `AmberTools/src/sander/rdparm.F90` (`rdparm2`, the bond
sections read into three lists of the integer array),
`AmberTools/src/sander/ene.F90` (`bond`, the offsets used as indices),
`src/pmemd/src/gbl_datatypes.F90` (`bond_rec`), `src/pmemd/src/prmtop_dat.F90`
(the bonds read into records, the offsets turned into atom numbers).

### Suggested choice: option C

**Why:** it applies the reasoning of D2.2 to the topology. Data that is
read together is stored together, and data that is read alone stays alone. It
gives the best memory access for bonded kernels, and every field is named and
typed, so offset bugs can't happen. Option A's one real advantage, a
two-call broadcast, is available without its bookkeeping (D2.12).

## D2.4 Control variables: what λ is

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
        D["declares: λ_elec, λ_vdw,<br/>λ_restr, d0"]
        P1["MM, region A<br/>weight 1 − λ_vdw"]
        P2["restraint d0, k<br/>k(λ_restr)"]
    end
    subgraph S["State (per system)"]
        C["control values<br/>λ_vdw = 0.4<br/>λ_restr = 1.0<br/>d0 = 3.5 Å"]
        X["r, v, box, t"]
    end
    PR["protocol (ensemble layer)<br/>λ(t), d0(t)"] -->|"sets values each step,<br/>accumulates work"| C
    S --> H
```

This section uses three words that are easy to confuse: control variable,
control value and weight. With λ_vdw = 0.4 as the example:

| | What it is | Where it lives | Example |
|-|-----------|----------------|---------|
| **Control variable** | a named quantity that the Hamiltonian declares; it has no value there | Hamiltonian (`ControlVariable`) | λ_vdw |
| **Control value** | the number that the control variable has now, in one system | state (`State::control`) | λ_vdw = 0.4 |
| **Weight** | the factor that multiplies one force provider's energy and forces | computed from a control value by a rule stored in the Hamiltonian (`Weight`) | region A: 1 − λ_vdw = 0.6; region B: λ_vdw = 0.4 |

The state stores control values, not weights, for three reasons:
- **One control variable sets several weights.** λ = 0.4 gives 0.6 to one end
  state and 0.4 to the other. If the state stored weights, every λ exchange
  would swap several numbers that must stay consistent; with control values,
  an exchange swaps one number.
- **Control variables also set things that are not weights:** a restraint's
  force constant or centre, the interpolated parameters of
  [PITI](METHODS.md#piti), and softcore, which uses λ inside the pair
  potential. None of these is a factor in front of an energy.
- **TI needs dU/dλ.** The rule in the Hamiltonian says how each weight depends
  on λ (dw/dλ = −1 or +1); a stored weight alone would not. How the engine
  uses the rule is shown after the suggested choice
  ([in practice](#in-practice-how-the-engine-computes-weights-and-their-derivatives)).

So a weight is derived: at every evaluation the engine computes each force
provider's weight from the current control values.

### Option A: one λ in the state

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
  per force provider per step.

### Option B: named control variables, declared by the Hamiltonian, valued in the state

```cpp
using ControlId = std::size_t;              // index into the Hamiltonian's list of controls

struct ControlVariable { std::string name; double initial = 0.0; };   // in the Hamiltonian

struct State {
    // ...
    std::vector<double> control;             // current values, one per declared variable
};

struct Weight { WeightKind kind; ControlId var; double c; };   // w = c, c·(1 − λ) or c·λ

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
```

The Hamiltonian declares which control variables exist and holds every rule
that reads them (force provider weights, restraint parameters, PITI paths). The
state holds their current values. A protocol in the ensemble layer (the
thermostats, barostats and ensembles page) changes the values during the run
and adds up the nonequilibrium work.

**Benefits**
- The Hamiltonian stays the fixed function U(r; c, t). The same Hamiltonian
  serves fixed-λ TI, FEP and MBAR, nonequilibrium switching, and umbrella
  windows.
- Separate schedules per energy term (λ_elec, λ_vdw), restraints with their
  own variable, and moving restraint centres need no special cases.
- Anything that is exchanged between replicas is a state value: λ exchange,
  temperature exchange, and replica exchange umbrella sampling are all swaps
  of numbers between states.
- A schedule λ(t) belongs to a protocol in the ensemble layer, the same place
  as a thermostat.

**Limitations**
- The input must name the control variables and say which force provider or
  restraint reads which (the input page).
- MBAR then needs a schedule in several variables (one point per window of
  the joint schedule), which the analysis must accept.

**Performance**
- A short vector per state; weights and restraint parameters are evaluated
  once per force provider per step, outside the inner loops.

### How other MD packages do it

- **GROMACS** has a λ vector with separate components, each given in the run
  parameters as an array over the λ states: `fep-lambdas`, `coul-lambdas`,
  `vdw-lambdas`, `bonded-lambdas`, `restraint-lambdas`, `mass-lambdas` and
  `temperature-lambdas`. `init-lambda-state` picks the column, and a
  component that is not given follows `fep-lambdas`.
- **LAMMPS** changes parameters during a run with `fix adapt` (pair
  coefficients, charges, diameters), following equal-style variables;
  `fix adapt/fep` is its variant for `compute fep` and `compute ti`.
- **sander and pmemd** have one λ, `clambda` (option A, above). sander
  weights its two end states by (1 − λ)^k and 1 − (1 − λ)^k, with k set by
  `klambda` (1 by default). pmemd computes from λ a separate pair of weights
  for each kind of interaction (bonded terms, electrostatics, van der Waals,
  restraints, ...). By default they are all the same straight line; with
  `gti_lam_sch = 1` the CPU code makes the electrostatics and van der Waals
  weights follow a smooth step instead (6w⁵ − 15w⁴ + 10w³, w the linear
  weight), and pmemd.cuda (built with its GTI free-energy code, the
  default) lets each kind follow its own function of λ, read from a
  lambda-schedule file.

GROMACS's fixed set of named components is halfway between options A and B:
several controls, but the names are built into the program. Option B lets
the Hamiltonian declare the controls it needs, for example one per edge of an
alchemical graph (D2.7), which a fixed list cannot express. LAMMPS's
variables are general, but they are attached to parameters in the input
script, not declared by an energy model. pmemd shows the other half of
option B: one control variable sets several weights, each with its own rule.
Its smooth steps are the non-linear weight kinds that the `Weight` struct
[below](#in-practice-how-the-engine-computes-weights-and-their-derivatives)
leaves for later.

Sources: [GROMACS mdp options, free energy](https://manual.gromacs.org/current/user-guide/mdp-options.html);
[LAMMPS fix adapt](https://docs.lammps.org/fix_adapt.html),
[fix adapt/fep](https://docs.lammps.org/fix_adapt_fep.html),
[compute fep](https://docs.lammps.org/compute_fep.html);
Amber source: `AmberTools/src/sander/thermo_int.F90` (`mix_frcti`, the
weights with `klambda`), `src/pmemd/src/ti.F90` (`ti_change_weights`, the
weights per kind of interaction), `src/pmemd/src/gti.F90` (the kinds and the
lambda-schedule file), `src/pmemd/src/cuda/gti_schedule_functions.h` (the
schedule functions), `cmake/PMEMDCompilerFlags.cmake` (GTI, a pmemd.cuda
build option, on by default).

### Suggested choice: option B

**Why:** it keeps the line between the Hamiltonian and the state clean. The
Hamiltonian is the function, the state is its arguments, and anything that
changes during a run or differs between replicas is an argument. It costs
nothing in the kernels, and it covers nonequilibrium methods and
time-dependent restraints without making the Hamiltonian mutable. Option A is
option B with one control variable.

### In practice: how the engine computes weights and their derivatives

The total energy is a weighted sum over the force providers, plus the
restraints:

U(r; c) = Σᵤ wᵤ(c) Uᵤ(r; c) + Σᵣ Eᵣ(r; c)

where wᵤ is the weight of force provider u, Uᵤ its unweighted energy, and c
the control values. By the product rule, the derivative with respect to one
control variable c_k is

∂U/∂c_k = Σᵤ [ (∂wᵤ/∂c_k) Uᵤ + wᵤ (∂Uᵤ/∂c_k) ] + Σᵣ ∂Eᵣ/∂c_k

**This is not limited to a linear mixture of force providers,** because Uᵤ
may itself depend on c. Softcore is the common case. Amber's softcore TI
uses U = (1 − λ) U₀(r; λ) + λ U₁(r; λ): the end states are mixed linearly,
and the softcore pair potential inside U₀ and U₁ depends on λ as well. Here
the weights carry the linear part (1 − λ and λ), and the force provider
carries the rest: its kernels read λ from the state and compute ∂Uᵤ/∂λ for
the softcore pairs. A force provider may also take all of the λ dependence
itself, with a constant weight of 1, so any U(r; c) fits. The weights only
handle the common linear part outside the force providers, where it costs
nothing.

Each term has one owner, and so one function that computes it:

| Term | Computed by | When it is not zero |
|------|-------------|---------------------|
| (∂wᵤ/∂c_k) Uᵤ | the engine's evaluation loop: `Weight::derivative` times the energy the force provider returns | the weight reads c_k (1 − λ or λ) |
| wᵤ (∂Uᵤ/∂c_k) | the force provider, inside its own kernels; it reads c_k from `State::control`, at the index its softcore pair rule (`PairRule::var`) or PITI path names, and adds the weighted value to the evaluation | λ enters the energy itself: softcore pairs, PITI parameters |
| ∂Eᵣ/∂c_k | the restraint, which knows its own formula | the restraint's force constant or centre reads c_k |

`Weight` is a small struct with two functions. The engine's evaluation loop
calls them once per force provider per evaluation:

```cpp
enum class WeightKind : std::uint8_t { Constant, OneMinus, Linear };

struct Weight {                                    // w(c) for one force provider; in the Hamiltonian
    WeightKind kind = WeightKind::Constant;
    ControlId  var  = 0;                           // the control variable it reads (not for Constant)
    double     c    = 1.0;                         // a constant factor; −1 subtracts (ONIOM)

    double value(std::span<const double> control) const {        // w at the given control values
        if (kind == WeightKind::OneMinus) return c * (1.0 - control[var]);
        if (kind == WeightKind::Linear)   return c * control[var];
        return c;                                                 // Constant
    }
    double derivative(std::span<const double> control) const {   // ∂w/∂c[var] at the same values
        if (kind == WeightKind::OneMinus) return -c;              // (control is unused by these kinds;
        if (kind == WeightKind::Linear)   return  c;              //  a non-linear kind would read it)
        return 0.0;                                               // Constant
    }
};

// The engine's evaluation loop. The integrator calls it once per step; Monte Carlo
// moves, exchanges and MBAR output steps call it too.
void evaluate(const Hamiltonian& h, const State& s, Request req, Evaluation& out) {
    out.reset();                                   // zero the energy, forces and dU_dc
    for (std::size_t u = 0; u < h.force_providers.size(); ++u) {
        const ForceProviderUse& use = h.force_providers[u];
        const double w  = use.weight.value(s.control);
        const double Uu = use.force_provider->evaluate(s, req, out, w);
            // adds w·Fᵤ to out.force and w·∂Uᵤ/∂c to out.dU_dc; returns the unweighted Uᵤ
        out.force_provider_energy[u] = Uu;         // kept for FEP and MBAR
        out.energy += w * Uu;
        if (use.weight.kind != WeightKind::Constant)
            out.dU_dc[use.weight.var] += use.weight.derivative(s.control) * Uu;   // the chain rule
    }
    for (const auto& r : h.restraints)
        r->evaluate(s, out);                       // adds its energy, forces and ∂E/∂c
}
```

- **Why a struct with a test on `kind`, not a [base class](CPP_WORDS.md#base-class):**
  there are three kinds, the functions are called once per force provider per
  step, and the struct stays [trivially copyable](CPP_WORDS.md#trivially-copyable),
  so it is broadcast as bytes. A non-linear schedule (for example a smoothstep
  in λ) would be one more kind, with one more line in each function.
- **A force provider whose weight is 0 is still called for its energy,**
  because (∂w/∂λ) Uᵤ is not zero. It may skip its forces, which would be
  multiplied by 0.
- **TI** reads `dU_dc[k]` directly. **FEP and MBAR** need the energy at other
  control values c′. For force providers without softcore or PITI, that is
  Σᵤ wᵤ(c′) Uᵤ, from the stored `force_provider_energy` and `Weight::value`
  called with c′, with no new evaluation.

## D2.5 Where the parameters actually used live

**The decision:** when a Hamiltonian uses MM parameters that differ from the
ones read, where are the changed parameters stored?

Several use cases change the MM parameters without changing the particles:
- **QM/MM** removes the MM terms the QM region replaces: bonded terms with
  all their atoms inside the region, and the region's electrostatics (its
  charges are zeroed, and near link atoms some boundary charge is
  redistributed);
- **an alchemical end state** changes the terms and charges of its region;
- **REST2** scales the dihedrals, Lennard-Jones well depths and charges of a
  "hot" region;
- **PITI** makes some parameters functions of λ (D2.8).

Today, sander turns on QM/MM by **editing the topology in memory** after it
reads the prmtop: the MM charges of the QM atoms are set to zero, so the MM
electrostatics (including the Ewald sum) no longer see them; bonded terms
whose atoms all lie in the QM region are deleted; with link atoms, the
charges of the MM atoms bonded to the QM region are zeroed as well. The
charge removed in this way, minus the QM region's charge, can be put back
on a few MM atoms at the boundary or spread over all remaining MM atoms
(sander's `adjust_q` option). In a multisander MM → QM/MM free-energy run,
two rank groups read the **same prmtop**. One computes the plain MM energy
with the topology as read; the other edits its copy and adds the QM energy.
At run time the two groups hold different topologies for identical
particles.

```mermaid
flowchart TB
    subgraph TODAY["sander / multisander today"]
        P[("prmtop")] --> C1["group 1: topology as read<br/>MM energy U₀"]
        P --> C2["group 2: topology edited in memory<br/>(QM charges 0, QM bonded terms deleted)<br/>MM + QM energy U₁"]
    end
    subgraph PROPOSED["option C: the topology as read; the parameters built"]
        T[("Topology<br/>the prmtop as read,<br/>never edited")]
        T --> B["parameter builder<br/>for the QM region<br/>(once, at setup)"]
        B --> V["MM Hamiltonian parameters:<br/>block 0: terms both end states compute<br/>block 1: terms the QM replaces<br/>charge sets: q as read, q′ with L zeroed"]
        V --> Q["QM force provider:<br/>L atoms + link atoms,<br/>embedding charges"]
    end
```

What the QM/MM edit does, written as data:

| Edit | Data it changes | In option C, held as |
|------|-----------------|----------------------|
| bonded terms inside the QM region removed | the bond, angle and dihedral lists | a separate block of the replaced terms; the kept terms in another |
| QM–QM and QM–MM electrostatics removed | the charges seen by the pairs and by PME | a second charge set with the region's charges zeroed. PME sums over all charges at once, so pairs can't be skipped there |
| nonbonded pairs inside the region removed | the pairs between the region's atoms | a pair rule: left out of the shared pair list; the MM end state adds them back in a small loop over the region |
| Lennard-Jones between the region and its environment kept | nothing | — |
| boundary charge redistribution (link atoms) | the values of a few MM charges, or of all of them | the same second charge set |

So the edit is two kinds of data: **which terms** a force provider evaluates, and
**which charges** its electrostatics sees. Neither is a property of the
molecule. Both belong to the Hamiltonian.

### Option A: an edited copy of the topology (sander today)

```cpp
auto top_mm   = std::make_shared<const Topology>(read_parm7("complex.parm7"));
auto top_qmmm = std::make_shared<const Topology>(qm_edited(*top_mm, ligand));  // L charges 0, terms inside L removed
System a{top_mm,   hamiltonian_mm,   state_a};
System b{top_qmmm, hamiltonian_qmmm, state_b};   // same particles, different "topology"
```

**Benefits**
- The MM kernels loop over a topology's arrays, as in sander.
- Results can be compared with today's sander term by term.

**Limitations**
- The edited copy takes the place of the input: the system no longer holds
  what was read, and which terms the QM replaced is the difference between
  two topologies, found by comparing them term by term.
- Two topologies that must agree in every particle and index while differing
  in charges and term lists. Nothing in the types says which differences are
  allowed, so a mistake shows up as a wrong energy, not an error.
- The edited copy looks like a molecule, but its charges aren't physical. If
  it is written to a file or handed to analysis, it misleads.
- Both topologies are broadcast with MPI.

**Performance**
- Inner loops: plain loops over contiguous arrays.
- The terms common to both end states can still be computed once, if the two
  systems agree which of them computes each shared term; finding the shared
  terms takes the term-by-term comparison above.

### Option B: the topology as read; kernels test flags every step

```cpp
for (const Bond& b : top.bonds) {
    if (!mask.keeps(b)) continue;                  // tested per term, per step
    add_bond(b, s.xyz, out);
}
// pairs: e += mask.charged(i) * mask.charged(j) * q[i] * q[j] / r;
```

**Benefits**
- No copies of anything.

**Limitations**
- Every MM kernel carries the test, including kernels written later.
- The reciprocal-space sum can't skip pairs, so PME needs a charge array
  anyway. The flags cover only part of the edit.
- Nothing records the result: the mask is re-applied in every loop.

**Performance**
- A branch in the loop body. On CPUs it either prevents vectorization or
  turns into masked SIMD lanes that do wasted work, and it gets in the way of
  unrolling. On GPUs, threads of one warp take different branches near the QM
  region.

### Option C: parameter builders write the MM Hamiltonian parameters, stored in the Hamiltonian

A **parameter builder**, here the one for the QM region, reads the topology
once at setup, together with
what each force provider declares it replaces, and writes the **MM Hamiltonian
parameters**: the term lists and charge sets the MM kernels loop over. The
result is stored in the Hamiltonian. For plain MM it equals what was read.

```cpp
MmParameters build_qmmm(const Topology& top, const Selection& L) {
    MmParameters p;
    p.blocks.resize(2);                                  // [0] kept: both end states; [1] replaced by the QM
    for (const Bond& b : top.bonds)                      // likewise angles, dihedrals, 1-4 pairs
        p.blocks[all_inside(L, b) ? 1 : 0].terms.bonds.push_back(b);
    p.charge_sets = {{0, "as read", top.charges},          // q, for the MM end state
                     {1, "QM region zeroed", charge_without(top, L)}};   // q′: boundary adjusted
    return p;
}

void bond_kernel(std::span<const Bond> bonds, std::span<const BondType> types,
                 std::span<const double> xyz, std::span<double> force,
                 double& energy);                        // one plain loop, for every block
```

With several parameter builders (a QM region and a REST2 region, say), the parameter builders
annotate and one compile step writes the blocks (D2.6).

What the blocks are and aren't:
- **Built once,** at setup, on every rank, from the broadcast topology and the
  broadcast recipe. They are never broadcast themselves (D2.12).
- **Not there to skip work.** The QM region's few terms are a tiny fraction of
  the list. The split lets each term be computed once without a branch: block
  0 counts for both end states, block 1 for the MM end state only.
- **Atoms keep their indices.** Only term lists are split. Atom indices, the
  coordinate array and the charge arrays' indexing are the same in both end
  states, so the nonbonded pair list, built from coordinates, serves both.
- **Forces need no un-sorting.** Every kernel adds into the force array by
  atom index, so the forces of both end states and of the QM force provider add up
  directly.
- **The record.** Block 1 is the record of what the QM replaced; block 0 is
  what the two end states share. Neither is found by comparing topologies.

**Benefits**
- One topology, the input as read, as D2.1 requires.
- The kernels loop over plain contiguous lists, so vectorization, unrolling
  and GPU coalescing are those of plain MM.
- The parameter builder is kept (the recipe), so each rank rebuilds the parameters, a
  restart rebuilds them, and the output can say how they were made.
- The changed parameters live in the Hamiltonian, not where the input is, so
  they can't be mistaken for the molecule.
- The blocks can be checked against sander's in-memory edit, term by term.

**Limitations**
- A second copy of the parameters (D2.1, Performance).
- The rules (which boundary terms are kept, how charge is redistributed) are
  written once and tested; sander's rules are the reference.
- The summation order differs from sander's, so comparisons agree to
  round-off, not bit for bit.

**Performance**
- Bonded terms: plain loops; the replaced block is a second short loop for the
  MM end state.
- One extra charge array per distinct charge set: under 1 MB for 100 000
  atoms, shared by every λ window and every Hamiltonian built from the same
  rules.
- Setup: one pass over each term list.

### Option D: subtract instead of remove

```cpp
// The QM/MM end state's MM part = E_MM(everything) - E_MM(terms the QM replaces)
h.force_providers.push_back({mm_kernels(),      all, Weight::constant(+1)});
h.force_providers.push_back({mm_kernels(),      L,   Weight::constant(-1)});   // the replaced terms
h.force_providers.push_back({qm_plugin("dftb"), L,   Weight::constant(+1)});
```

This is the subtractive (ONIOM) composition of the QM and ML regions page.
For an MM → QM/MM change the operator proposed exactly this (2026-12-07):
the MM communicator computes U₀ as plain MM, the replaced terms are
subtracted, and the QM calculation adds the QM self-energy and its
interaction with the MM environment. Then U(λ) = U₀ + λ (U_QM − U_removed);
page 3 places it on the ranks ([D3.7, option C](03-parallelization.md#option-c-the-mm-task-computes-u₀-as-plain-mm-the-replaced-terms-are-subtracted-the-qm-task-adds-its-part)).

**Benefits**
- The main MM force provider never sees a changed parameter: at every λ it is
  a plain MM evaluation, with plain kernels, one charge set and one PME pass.
- The replaced MM energy is an explicit number, useful for debugging and for
  checking against sander, whose topology edit removes exactly that energy.
- In an MM → QM/MM change, λ weights only the region's difference,
  U_QM − U_removed, so dU/dλ is formed from region-sized numbers.

**Limitations**
- The second force provider still needs a list of the replaced terms (option C), so
  the parameter builder isn't avoided, only moved.
- Large terms (the region's internal electrostatics and 1-4 terms) are
  computed and then subtracted. With fixed-point GPU accumulators, the
  cancellation costs precision.

**Performance**
- The subtracted electrostatics needs a reciprocal pass whose sources are the
  region's charges only; its FFT and force gather still cover the whole grid
  and every atom. In an MM → QM/MM λ window that replaces option C's second
  charge set, at about the same cost. In a plain QM/MM run (no λ) it is one
  pass more than option C, which needs only the pass with the region's
  charges zeroed.
- The energy of the subtracted electrostatics needs no extra pass: it is
  Σ_{a∈L} q_a φ_a − ½ Σ_{a,b∈L} q_a q_b G_ab, from the potential φ of D2.2 at
  the region's atoms and a sum over the region's own pairs (G is the pair
  function of the MM electrostatics). Only the forces need the pass.
- The region's bonded terms and pairs are computed twice: once in U₀, once
  subtracted.

**Remove or subtract is a choice of composition, not of data.** Both use the
same parameter-builder output: the block of replaced terms, and the second
charge set (subtract needs the difference of the two). So one Hamiltonian
can remove (cheaper for a plain QM/MM run) and another subtract (an
MM → QM/MM λ window whose MM part stays plain MM), with no change to the
Topology, the State or the stored parameters.

### What the choice costs in the inner loop, and what is done once

| How a change reaches the loop | Inner loop | Effect on SIMD and unrolling |
|---|---|---|
| a flag per term (option B) | `if (!keep[t]) continue;` | a branch: masked lanes or no vectorization on CPUs, divergence on GPUs |
| a list of term indices | `const Bond& b = bonds[idx[k]];` | no branch, but one more gather per term |
| a contiguous block (option C) or an edited copy (option A) | `for (const Bond& b : block.bonds)` | the plain loop: the same vectorization and unrolling as unmasked MM |

An MM → QM/MM change uses a linear schedule, U(λ) = (1 − λ)U₀ + λU₁. With U₀
and U₁ from one evaluation, every λ and dU/dλ = U₁ − U₀ come at no cost. So
the question is only how much of the work behind U₀ and U₁ is done once. In
option C the data states it: block 0 and the Lennard-Jones pairs are computed
once and count for both; the pair list is shared because the coordinates are.
How the ranks share that work is on [page 3](03-parallelization.md#d37-work-shared-by-an-mm--qmmm-pair),
and the two charge sets in one PME pass are on the PME page.

### How other MD packages do it

- **GROMACS** makes the QM/MM changes to the topology automatically in
  `gmx grompp`, the step that writes the run input file (D2.1), before the
  run: the MM charges of the QM atoms are zeroed; bonds of two QM atoms,
  angles and settles with two or three, and
  dihedrals with three or four are left out of the force-field evaluation;
  Lennard-Jones between QM atoms is excluded, between QM and MM atoms kept.
- **LAMMPS** leaves the changes to the input script. For the direct mode of
  `fix mdi/qmmm`, the script deletes the bonds, angles, dihedrals and so on
  between QM atoms (`delete_bonds`) and sets the QM atoms' charges to zero
  (`set`). LAMMPS does not check that the bonded terms were removed.
- **sander** edits its own arrays at setup. It rebuilds the bond, angle and
  dihedral lists without the terms inside the QM region. A bond inside the
  QM region to a hydrogen, which SHAKE must keep (`qmshake`), stays in the
  list with a new bond type whose force constant is 0. It then saves the QM
  atoms' charges and zeroes them in the main charge array, and with link
  atoms zeroes the charges of the MM atoms bonded to the QM region too. The
  `adjust_q` option puts the removed charge, minus the QM region's charge,
  back on a few MM atoms at the boundary (`adjust_q = 1`: for each link, the
  MM atom nearest the MM atom bonded to the QM region) or spreads it over all
  remaining MM atoms (`adjust_q = 2`).
- **pmemd** uses parameters that differ between end states in TI, on the
  two regions of its single topology (D2.7). On the CPU, every bonded kernel
  tests, term by term at every step, whether one of the term's atoms belongs
  to region 1 or 2, and then weights the term by that region's weight (or,
  for a term of softcore atoms, leaves it unscaled). The
  reciprocal-space sum is computed twice, once with each region's atoms
  left out, unless every TI atom has zero charge. pmemd.cuda copies the
  bonded terms that touch a TI atom into separate TI lists, computed by a
  kernel of their own, and sets the force constant of the original entries
  to zero.

GROMACS, LAMMPS and sander all edit the topology itself (option A): GROMACS
and LAMMPS before the run, sander in memory at setup. pmemd's two codes show
both sides of the cost table above: the CPU code tests a flag per term in
every bonded loop (option B), the GPU code moves the TI terms into lists of
their own once, at setup (option C's blocks). pmemd's CPU code also shows
the point of the table at the top: PME needs a charge set per end state, so
the reciprocal sum is run once per region.

Sources: [GROMACS QM/MM](https://manual.gromacs.org/current/reference-manual/special/qmmm.html);
[LAMMPS fix mdi/qmmm](https://docs.lammps.org/fix_mdi_qmmm.html);
Amber source: `AmberTools/src/sander/set.F90` (`setbon`, `setang`,
`setdih`), `AmberTools/src/sander/sander.F90` (the QM/MM setup calls),
`AmberTools/src/sqm/qm_zero_charges.F90` (`qm_zero_charges`,
`qmmm_adjust_q`), `src/pmemd/src/bonds.i` (the per-term TI test),
`src/pmemd/src/pme_force.F90` (one reciprocal sum per region),
`src/pmemd/src/cuda/gti_f95.cpp` (the TI bond list and the zeroed force
constants).

### Suggested choice: option C

**Why:** with the changes resolved into contiguous data at setup, options A
and C have the same inner loops, and with the shared work assigned once, the
same step cost. Performance doesn't decide between them. What decides is where
the result lives:
- In option C, the topology stays the input as read, and the parameter builders' output
  is stored in the Hamiltonian, where the parameters of the Hamiltonian
  belong. The replaced block records what the QM replaced, and every rank
  derives the same blocks from the same recipe.
- In option A, the edited copy takes the input's place, and what the QM
  replaced has to be recovered by comparing two topologies.

Option B's flags cost vectorization and record nothing. Option D needs the
same lists and keeps the rounding of the region's internal terms in U₁'s
forces. It costs one more reciprocal pass in a plain QM/MM run, but it keeps
the MM part of an MM → QM/MM change plain MM. Because remove and subtract
use the same data (see option D), choosing option C's storage does not rule
out option D's composition for that case
([D3.7](03-parallelization.md#d37-work-shared-by-an-mm--qmmm-pair)). An edited topology is still
useful as an exported file, for checking against sander: written on request,
clearly named, and never read back as the system.

## D2.6 How parameter builders work together

**The decision:** when a Hamiltonian has several parameter builders, and some of them
remove terms, how does each one see the work of the others?

The operator's point (2026-12-04): "One can't naively chain them together if
they literally removed/erased terms such that the output shape was different
than the input. The subsequent builders/providers would be seeing an effective
topology with an unexpected size." (Note added later: these pages had not
yet explained what a force provider is; the point is about parameter builders, the setup
step.)

An example: a QM/MM parameter builder removes the k bonded terms inside a QM region, so
the dihedral list shrinks and every later dihedral moves. A REST2 parameter builder that
runs next selects the dihedrals of its hot region by their positions in the
topology's list. On the shrunken list those positions point at other terms.

```mermaid
flowchart LR
    T[("Topology<br/>(index space never changes)")]
    T --> B1["QM/MM parameter builder:<br/>tags 'replaced by QM 0',<br/>charge set q′"]
    T --> B2["REST2 parameter builder:<br/>tags 'hot', scaled<br/>dihedral types"]
    T --> B3["alchemical parameter builder:<br/>tags 'region A', 'region B'"]
    B1 & B2 & B3 --> AN["annotations<br/>(one tag set per term)"]
    AN --> CO["compile once:<br/>group terms by tag set,<br/>detect conflicts"]
    CO --> MM["MM Hamiltonian parameters<br/>(contiguous blocks)"]
```

### Option A: parameter builders annotate; one compile step writes the parameters

No parameter builder resizes anything. Each works in the topology's index space: term t
is term t of the topology and atom a is atom a. A parameter builder writes
**annotations**: tags on terms ("replaced by QM region 0", "region B of edge
3", "hot"), whole charge sets (the region's charges zeroed), parameter
overrides (a scaled dihedral type), parameter paths (PITI) and pair rules
(pairs left out of the shared list). The **compile step** runs last: it
reads the topology and all annotations and writes the MM Hamiltonian
parameters, grouping terms with the same tag set into one contiguous block.
That is the only step that changes a shape.

```cpp
struct Tag { ParameterBuilderId by; std::uint16_t what; };      // "parameter builder 1: replaced by QM region 0"

struct Annotations {                                   // in the topology's index space
    std::vector<TagSet>   bond_tags;                   // one per topology bond; likewise every term kind
    std::vector<ChargeSet> charge_sets;                // full-length arrays, each naming its parameter builder
    std::vector<Override>  overrides;                  // new parameters for a term or a type
    std::vector<PairRule>  pair_rules;                 // pairs out of the shared list, softcore pairs
};

struct ParameterBuilder {
    virtual ~ParameterBuilder() = default;
    virtual void annotate(const Topology&, Annotations&, ParameterBuilderId self) const = 0;   // adds, never erases
};

MmParameters compile(const Topology& top, const Annotations& a) {   // the compile step
    MmParameters out;
    for (std::size_t t = 0; t < top.bonds.size(); ++t) {
        check_compatible(a.bond_tags[t]);              // e.g. QM-replaced and REST2-hot: which applies?
        out.block_for(a.bond_tags[t]).terms.bonds.push_back(top.bonds[t]);
    }
    // ... every other term kind; overridden types appended to the type tables
    return out;
}
```

**Benefits**
- Parameter builders don't depend on their order: each reads the topology, never
  another parameter builder's output. Adding a parameter builder adds tags, nothing else.
- Conflicts are visible: a term with two tags that don't combine is an error
  at setup, naming the term and both parameter builders, not a wrong energy.
- The blocks are plain contiguous lists, so the kernels are plain MM loops.
- The annotations are a record for debugging: which parameter builder changed which
  term, and why. They can be printed, or written to a file next to the
  output.

**Limitations**
- Every parameter builder must express its change as tags, charge sets, overrides,
  paths or pair rules.
- The compile step must know how tags combine. The rules are written for each
  pair of parameter builders that can touch the same term; most pairs never meet.
- Many tag combinations make many small blocks. Only tagged terms leave
  block 0, so the count stays small in practice.

**Performance**
- Setup: one pass per parameter builder over the terms it selects, and one compile pass
  over all terms. Once.
- Run: nothing. The kernels see plain lists.
- Memory: a small tag set per term while compiling; kept afterwards as the
  record, or released.

### Option B: the same shape: zero terms, never erase them

```cpp
MmParameters p = plain_mm(top);
p = qm_mask(p, L);            // L's internal bond types get k = 0; L's charges q = 0
p = rest2(p, hot, scale);     // positions unchanged, so its selections still hold
```

**Benefits**
- Parameter builders chain directly; every parameter builder sees the topology's shape.

**Limitations**
- The record is lost: a zero force constant doesn't say whether the QM
  replaced the term or the force field set it to zero, and the MM end state
  needs the original values, which must then be kept elsewhere.
- Order matters when two parameter builders change the same values (scale then
  override is not override then scale).
- Not every removal is a zero: pairs inside the QM region must leave the pair
  list, and an exclusion is not a parameter.

**Performance**
- Zeroed terms are computed for nothing. The QM region is small, so the waste
  is small.

### Option C: each parameter builder resizes and passes an index map on

**Benefits**
- Each parameter builder's output is compact and final; any edit, including
  insertions, is possible.

**Limitations**
- Every parameter builder translates its selections through every earlier map. A
  parameter builder that skips this reads the wrong terms, silently.
- The result depends on the order of the parameter builders.
- What each parameter builder did is spread over the maps.

**Performance**
- Setup only: one map per parameter builder, an integer per term.

### Option D: a fixed order, each parameter builder with a contract

The program fixes the order (alchemical states, then PITI paths, then REST2,
then QM regions), and each parameter builder states what it may receive.

**Benefits**
- Simple for the known cases; each parameter builder's input is known.

**Limitations**
- A new parameter builder needs a slot in the order and a code change.
- Combinations the order didn't foresee are refused or wrong.
- The parameter builders after a removal still need option B's zeros or option C's
  maps.

**Performance**
- As option B or C.

### How other MD packages do it

- **sander**'s QM/MM setup removes terms by rebuilding the bond, angle and
  dihedral lists in place, so the lists shrink and every later term moves.
  The zero-force-constant bond types it adds for SHAKE go at the end of the
  type table (D2.5). The setup steps run in an order written into
  `sander.F90`, and each later step sees the shortened lists: option D's
  fixed order, with option C's resizing but no index map.
- **pmemd.cuda**'s TI setup does the opposite: it copies each bonded term
  that touches a TI atom into a separate TI list and sets the force constant
  of the original entry to zero, so the main lists keep their length and
  every term keeps its position: option B's zeros, plus a separate block.

Each change in these programs has its own code at a fixed place in the
setup, so they show options D and B in use, not a way to combine several
parameter builders. GROMACS and LAMMPS are not compared here.

Sources: Amber source: `AmberTools/src/sander/set.F90` (`setbon`, the lists
rebuilt and the bond types added), `AmberTools/src/sander/sander.F90` (the
order of the setup calls), `src/pmemd/src/cuda/gti_f95.cpp` (the TI bond
list and the zeroed force constants).

### Suggested choice: option A

**Why:** in option A no parameter builder erases anything. All parameter builders work in the
topology's index space, which never changes, and the one change of shape
happens once, at the end, where conflicts are detected. It also keeps the
record that the stored output is for: the tags say which parameter builder changed which
term, which is useful for debugging. Option B loses that record in zeros;
options C and D make the order of the parameter builders matter.

## D2.7 End states that differ in atoms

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

Whether the end states are then mixed in one system (weights on force providers and
term blocks, pmemd style) or in two systems (multisander style) is a question
about combining energies, on the energy and plugin page. This section is about
what the data holds.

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

### Option A: two end states per topology (today)

**Benefits**
- The familiar pmemd form; only the atoms of one edge are in the system.

**Limitations**
- Each edge is an independent simulation, so the end-state ensembles of
  different edges are not tied to each other.
- The positions of the other ligands of the graph are not known.

**Performance**
- The smallest system for each edge.

### Option B: every end state of the graph in one topology

The topology names each ligand's atoms as a selection. An **alchemical-state
parameter builder** in the Hamiltonian names the edge: it tags the terms of each end
state's region, and the force providers weight the resulting blocks.

```cpp
struct AlchemicalParameterBuilder : ParameterBuilder {   // one per Hamiltonian
    std::vector<std::size_t> end_states;        // selections in the topology: ligand a, b, c, ...
    std::size_t from = 0, to = 1;               // the edge simulated now
    void annotate(const Topology& top, Annotations& a, ParameterBuilderId self) const override {
        for (std::size_t k = 0; k < end_states.size(); ++k)
            tag_terms_involving(top, top.selections[end_states[k]], a,
                                Tag{self, region_tag(k)});   // region A, region B, or vanished
    }
};
// force providers: block of region `from` weighted 1 - λ, block of `to` weighted λ,
// vanished regions at constant weight with their interactions with the rest off.
```

**Benefits**
- The positions of the ligands of the other edges are tracked in every
  simulation.
- It offers a pathway to transformation graphs whose end-state ensembles are
  consistent from edge to edge.
- Two end states are the special case of a graph with one edge, with the same
  machinery.
- The topology stays the input as read; the edge is the parameter builder's setting.

**Limitations**
- The input names the end states and the edge for each run (the input page).
- What "vanished" keeps needs a definition for the committee: which terms of
  a vanished end state stay on (its own bonded terms, so it keeps a sensible
  geometry) and which are off (its interactions with the rest of the system).
- Softcore and the pair rules must handle more than two regions.

**Performance**
- The vanished end states add atoms but few interactions: with their
  interactions with the rest turned off, they cost little beyond their own
  terms.
- The region blocks are compiled once (D2.6), not tested per term.

### How other MD packages do it

- **GROMACS** describes both end states in one topology: an atom can have a
  B-state type, charge and mass, and most potential forms take a B-state
  parameter set. An end state can also be defined in the run parameters
  alone, without changing the topology (decoupling a molecule type). That is
  two end states per topology, option A's scope.
- **LAMMPS** has no end-state description; `fix adapt/fep` scales the pair
  coefficients and charges of chosen atom types during the run.
- **sander** runs TI (`icfe = 1`) as exactly two groups of ranks, each with
  its own prmtop for one end state. At every step the two groups exchange
  their forces and energies and mix them with the λ weights. Softcore atoms
  are named in each group's input (`scmask`); sander warns that pmemd's
  `timask1`, `timask2`, `scmask1` and `scmask2` are not supported.
- **pmemd** uses one prmtop that contains both end states. `timask1` and
  `timask2` name the atoms of each end state's region, `scmask1` and
  `scmask2` the softcore atoms among them, and the atoms outside both
  regions are common to the two end states and computed once.

None of them describes more than two end states: pmemd is option A in one
system, sander option A in two systems. Option B's graph of end states in
one topology goes beyond all of them; it is what the alchemical-network use
case of page 1 asks for.

Sources: [GROMACS topology file formats](https://manual.gromacs.org/current/reference-manual/topologies/topology-file-formats.html),
[free-energy implementation](https://manual.gromacs.org/current/reference-manual/special/free-energy-implementation.html);
[LAMMPS fix adapt/fep](https://docs.lammps.org/fix_adapt_fep.html);
Amber source: `AmberTools/src/sander/mdread2.F90` (two groups required for
`icfe`), `AmberTools/src/sander/mdread1.F90` (the warnings for pmemd's
masks), `AmberTools/src/sander/runmd.F90` (the exchange of forces and
energies), `AmberTools/src/sander/thermo_int.F90` (`mix_frcti`, the
mixing), `src/pmemd/src/mdin_ctrl_dat.F90` (`timask1`,
`timask2`, `scmask1`, `scmask2`), `src/pmemd/src/ti.F90` (`ti_init_mask`,
the per-atom region flags `ti_lst`).

### Suggested choice: option B, with option A as its one-edge case

**Why:** the data structures have to carry λ-weighted regions from the first
phase anyway (page 1). Allowing any number of end states, rather than exactly
two, costs little when the structures are first designed, and it keeps open
the consistent-ensemble transformation graphs.

## D2.8 Parameter-interpolated end states (PITI)

**The decision:** where do the parameters live when they, rather than the
energies, depend on λ?

Mixing energies gives U(r; λ) = (1 − λ) U(r; p0) + λ U(r; p1), where p0 and
p1 are two sets of MM parameters. Parameter-interpolated thermodynamic
integration (PITI) makes the parameters functions of λ instead, p(λ) =
f(λ, p0, p1), and keeps the usual energy, U(r; p(λ)). Often f is linear, but
not always: Amber stores the Lennard-Jones Aᵢⱼ and Bᵢⱼ, while one would
normally interpolate ε and Rmin (or σ), so the stored parameters change
non-linearly (operator, 2026-12-02, paraphrased).

```mermaid
flowchart LR
    HP["Hamiltonian: parameter path<br/>p0, p1, f per perturbed entry<br/>(a parameter builder's output)"] -->|"when λ changes:<br/>p(λ), dp/dλ"| PV["state: parameter view<br/>(derived, per system)"]
    M[("MM Hamiltonian parameters<br/>(read-only)")] --> PV
    PV --> K["kernels<br/>(unchanged)"]
```

### Option A: one set of parameters per λ window

```cpp
for (double lam : schedule) {
    auto h = std::make_shared<Hamiltonian>(*base);
    h->mm = interpolated_copy(*base->mm, path, lam);    // p(λ) written into a copy
    systems.push_back(System{top, std::move(h), State{}});
}
```

**Benefits**
- Nothing new in the kernels or the state: each window is an ordinary system.

**Limitations**
- Replicas at different λ cannot share a Hamiltonian, and a λ exchange swaps
  whole Hamiltonians.
- dU/dλ needs finite differences, and MBAR needs one full evaluation per λ_k.

**Performance**
- A parameter copy per window, and Nλ energy evaluations per MBAR output step.

### Option B: a parameter path in the Hamiltonian, a parameter view in the state

A **PITI parameter builder** gives each perturbed term its own type entry in the MM
Hamiltonian parameters (an override: a new `BondType`, a new LJ type), so no
unperturbed term shares it, and stores the **parameter path**: for each
perturbed entry, p0 and p1 in natural variables (ε and Rmin, k and r0, q) and
an interpolation rule. Each state holds a **parameter view**: the type tables
and charges its kernels read. An unperturbed state points at the
Hamiltonian's tables. A PITI state points at its own small copy, recomputed
from the path whenever its λ changes. The view is derived data, like the
neighbor list: it is never sent or exchanged, because an exchange swaps λ and
the view is recomputed.

```cpp
struct ParameterPath {                      // in the Hamiltonian, written by the PITI parameter builder
    struct LJEntry { int type; double eps0, rmin0, eps1, rmin1; Interp rule; };
    std::vector<LJEntry> lj;                 // also bonds, angles, torsions, charges
    ControlId var;                           // which control variable is λ
};

struct ParameterView {                      // in the state; derived
    std::span<const BondType> bond_types;   // the Hamiltonian's table, or the state's copy
    std::span<const double>   charges;
    const LJTable*            lj;
};

// When λ changes: A = ε R¹², so dA/dλ = R¹² dε/dλ + 12 ε R¹¹ dR/dλ.
void refresh(ParameterView&, OwnedTables&, const ParameterPath&, double lambda);
```

How dU/dλ and the MBAR energies at every λ come from a few sums over the
perturbed terms, and why the electrostatics need no Ewald sum per λ, is on
the energy and plugin page (the sums) and the PME page (the potential at the
perturbed atoms).

**Benefits**
- The topology and the MM Hamiltonian parameters stay shared; replicas at
  different λ share both.
- Forces use the regular kernels through the parameter view.
- The perturbed entries are separate from the start, so the sums that give
  dU/dλ can be collected per entry.

**Limitations**
- Every kernel family reads its parameters through the view rather than
  through the Hamiltonian directly.

**Performance**
- A PITI state's own type tables are small (hundreds of entries); its own
  charge array costs n doubles. Recomputed only when λ changes.
- The kernels are unchanged: the view is a few spans.

### How other MD packages do it

- **GROMACS** interpolates the parameters, not the energies, of bonded
  terms: "All bonded interactions are interpolated by linear interpolation of
  the interaction parameters" (for a harmonic bond, both k and r0).
  Nonbonded interactions are interpolated linearly or through soft-core
  potentials (`sc-alpha` > 0).
- **LAMMPS** `fix adapt` sets parameters from a variable at each step: a
  parameter path written in the input script.
- **sander and pmemd** mix the energies of the two end states, not their
  parameters: sander mixes the energies and forces of its two groups
  (D2.7), and pmemd weights the terms of each end state's region and adds
  up the weighted energies (D2.4). No implementation of PITI was found in
  this source tree.

GROMACS already computes the parameters from λ at each step, as option B
does. Option B makes the same idea general: the path is part of the
Hamiltonian, and the parameters it gives at the current λ are the state's
parameter view. sander and pmemd use the energy mixing that PITI replaces.

Sources: [GROMACS free-energy interactions](https://manual.gromacs.org/current/reference-manual/functions/free-energy-interactions.html),
[mdp options, free energy](https://manual.gromacs.org/current/user-guide/mdp-options.html);
[LAMMPS fix adapt](https://docs.lammps.org/fix_adapt.html);
Amber source: `AmberTools/src/sander/thermo_int.F90` (`mix_frcti`),
`src/pmemd/src/ti.F90` (the region weights `ti_weights` and
`ti_item_weights`).

### Suggested choice: option B

**Why:** it adds PITI without touching the regular kernels. The topology and
the parameters stay shared, the Hamiltonian stays a fixed function (the path
is a parameter builder's output), and the state carries only λ and a derived view, as
D2.4 asks.

## D2.9 Particles that QM/MM adds or treats differently

This is a checklist, not a choice: how the particles that QM/MM treats
specially fit the three parts.

**Virtual sites.** TIP4P/Ew water has a massless charge site M, placed from O,
H1 and H2 each step. QM codes generally don't accept such sites as QM atoms.
- **Topology:** every particle, with its kind. M is a **virtual site** with
  zero mass, a charge, and a construction rule from O, H1 and H2. (parm7
  stores M as a zero-mass "atom"; the reader turns it into a virtual site.)
- **State:** virtual sites are never integrated. Before any force provider runs,
  they are rebuilt from their frame atoms, the same in every end state.
- **Hamiltonian:** a QM force provider receives only the real atoms of its
  selection, so M never reaches the QM code as an atom. A QM water's own M
  charge is in the charges the QM replaces (zero in the QM end state's charge
  set); the surrounding MM waters' M sites reach the QM code as embedding
  point charges.
- **Forces:** after all force providers' weighted forces are summed, the force on
  each virtual site is passed back to its frame atoms through the
  construction rule (chain rule), once per step.

```cpp
struct VirtualSite {
    int site;                        // particle index of M
    std::array<int, 3> frame;        // O, H1, H2
    std::array<double, 3> weights;   // M = w0 O + w1 H1 + w2 H2 (TIP4P/Ew: linear)
};
```

Giving the QM end state its own topology with a 3-site water would make the
two end states differ in particle count, so the one-system form would be
impossible and the two-system form would need a coordinate mapping every
step. Keeping M in one shared topology avoids both.

**Link atoms** are the mirror image of virtual sites: particles the QM
force provider needs that are not in the topology. The engine places them
(a [starting assumption](#starting-assumptions-for-discussion)), so they belong to the Hamiltonian's QM/MM coupling and exist only
for the QM force provider.

**Constraints.** A rigid TIP4P water (SETTLE) that becomes QM usually should
not stay rigid in its QM end state. Which constraints apply is a modeling
choice, so it belongs with the Hamiltonian or the integrator settings, not the
topology (the integrators page). In the one-system form, a constraint that
differs between end states is a known difficulty, to be discussed there.

**Suggested rule: particles in the topology, model differences in the
Hamiltonian.** With this split, every QM/MM case above is expressed without a
second topology: an MM → QM/MM change, the MM terms the QM region replaces, a
QM water with an M site, link atoms, and different constraints.

### How other MD packages do it

- **GROMACS** couples to CP2K for QM/MM, in "a variant of the 'electrostatic
  embedding' scheme". Bonds cut by the QM/MM boundary are capped "within
  CP2K by adding a hydrogen atom": the QM program places the link atoms, not
  GROMACS.
- **LAMMPS** runs QM/MM through `fix mdi/qmmm`, which sends commands to an
  external QM code through the MolSSI Driver Interface (MDI); `fix qmmm` and
  `fix qmmm/xtb` are other routes.
- **sander** turns on QM/MM by editing the topology in memory (D2.5), and
  places the link atoms itself. At setup it finds each bond that crosses the
  QM/MM boundary and adds a link atom of element `lnk_atomic_no` (hydrogen
  by default) to the QM region. At every QM/MM evaluation it puts that atom
  at the distance `lnk_dis` (1.09 Å by default) along the bond, and passes
  the link atom's force on to the bond's QM and MM atoms by the chain rule.
  pmemd does not run QM/MM (`ifqnt` must be 0).
- **sander and pmemd** treat virtual sites (TIP4P's M) as "extra points":
  atoms of type `EP` in the prmtop. Each one's frame is found from its
  bonded neighbors at setup, the extra point is placed from its frame, and
  its force is passed back to the frame atoms.

Here the engine places the link atoms (a
[starting assumption](#starting-assumptions-for-discussion)), as sander
does, so they are particles of the engine's own data; in GROMACS they exist
only inside CP2K. That costs this design the link-atom rules, and gains the
same link atoms for every QM plugin. sander's and pmemd's extra points are
this page's virtual sites under another name: what the reader here turns
into a virtual site, they recognize by its atom type `EP`.

Sources: [GROMACS QM/MM](https://manual.gromacs.org/current/reference-manual/special/qmmm.html);
[LAMMPS fix mdi/qmmm](https://docs.lammps.org/fix_mdi_qmmm.html);
Amber source: `AmberTools/src/sqm/qm_link_atoms.F90` (`identify_link_atoms`,
`position_link_atoms`, `distribute_lnk_f`), `AmberTools/src/sander/qm_mm.F90`
(the link atoms placed at every call), `AmberTools/src/sqm/qmmm_module.F90`
(the defaults of `lnk_atomic_no` and `lnk_dis`), `src/pmemd/src/mdin_ctrl_dat.F90`
(`ifqnt` not supported), `AmberTools/src/sander/extra_pts.F90` and
`src/pmemd/src/extra_pnts_nb14.F90` (`define_frames`; the type `EP`).

## D2.10 Several systems per rank, and replicas

**The decision:** can one rank hold more than one system?

### Option A: one system per rank group (the groupfile model)

**Benefits**
- Identical to today.

**Limitations**
- Twelve λ windows need at least twelve ranks.

**Performance**
- A GPU node with few cores can't run more windows than it has cores, even
  when the GPU has room for all of them.

### Option B: a group holds a list of systems, which share what they can

```cpp
struct Group {
    std::string name;
    std::vector<System> systems;          // each with its own state; shared topology and Hamiltonians
    // its ranks, communicators and tasks: page 3
};

auto top = std::make_shared<const Topology>(read_parm7("complex.parm7"));
auto h   = std::make_shared<const Hamiltonian>(build_alchemical(*top, /* ... */));
Group g{"windows"};
for (double lam : {0.0, 0.25, 0.5, 0.75, 1.0})
    g.systems.push_back({top, h, State{/* ... */ .control = {lam}}});
for (auto& sys : g.systems) step(sys);  // stepped in turn, or batched on a GPU
```

**Benefits**
- Many λ windows on one GPU node with few cores.
- Exchanges between systems of one group need no MPI messages.
- Replicas share the topology and the Hamiltonian through
  `shared_ptr<const ...>`; only the replicas that differ hold their own
  Hamiltonian.

**Limitations**
- The step loop handles several systems per rank. With no global state that
  is natural.

**Performance**
- Systems in a group share its ranks. On a GPU, small systems can be batched
  to fill the device. On CPUs, one system per group is usually faster, and
  the user can still choose that.
- One topology and one set of MM Hamiltonian parameters in memory and in
  cache for all systems that share them.

### How other MD packages do it

- **GROMACS**: `mdrun -multidir` runs a set of simulations in one
  invocation, each in its own directory with its own `.tpr`; `-replex` adds
  replica exchange.
- **LAMMPS**: `-partition` splits the MPI processes into partitions, and
  "each partition runs its own simulation"; all partitions execute the same
  input script. `temper`, `neb`, `prd` and other commands use them.
- **sander and pmemd**: `-ng` and `-groupfile` split the MPI processes into
  groups of equal size (the process count must be a multiple of the group
  count; pmemd also accepts a processor map file that sizes the groups), one
  per line of the groupfile. Each group's master takes its own line as its
  command line, so each group has its own input, prmtop, coordinate, output
  and restart files. `-rem` turns on replica exchange between the groups.
  The tutorials' examples share one prmtop.

All three are option A: one simulation per set of ranks. None runs several
systems on one rank or shares data between them. Option B's sharing is what
this design adds, for runs with many λ windows of one system.

Sources: [GROMACS mdrun features](https://manual.gromacs.org/current/user-guide/mdrun-features.html);
[LAMMPS command-line options](https://docs.lammps.org/Run_options.html),
[multi-replica simulations](https://docs.lammps.org/Howto_replica.html);
Amber tutorials [21](https://ambermd.org/tutorials/basic/tutorial21/index.php)
and [42](https://ambermd.org/tutorials/advanced/tutorial42/index.php);
Amber source: `AmberTools/src/sander/multisander.F90` (the groups and their
groupfile lines), `AmberTools/src/sander/mdfil.F90` (`-ng`, `-groupfile`,
`-rem`), `src/pmemd/src/multipmemd.F90` (`setup_groups`, the groups and
the processor map file), `src/pmemd/src/get_cmdline.F90` (the same
options).

### Suggested choice: option B

**Why:** it removes the one-system-per-process limit, the main reason
groupfiles exist, and costs nothing when the user asks for one system per
group. How many ranks a group gets, and how its ranks divide the work, is
[page 3](03-parallelization.md)'s question.

## D2.11 What an evaluation produces, and two evaluation slots

**The decision:** what does one energy evaluation produce, and does a state
keep one result or two?

The methods of page 1 need more than a total energy and forces:

| Method | Needs | Implication for the data |
|--------|-------|--------------------------|
| Hamiltonian replica exchange, Monte Carlo moves (barostat, others) | energies **and** forces of both candidates; the accepted one continues with its own forces | two evaluation slots per state; the algorithm selects one, with no recomputation |
| TI | dU/dλ every step | `dU_dc`, one per control variable: the chain rule through the weights plus each force provider's own ∂U/∂λ (D2.4) |
| FEP, MBAR | energies at other λ values, **no forces** | an energy-only request; energies per force provider use, recombined |
| Nonequilibrium switching | energies at the old and new control values, or dU/dλ | energies per force provider use |
| PITI | dU/dλ through dp/dλ; energies at every λ | parameter sums for the perturbed entries, and the potential at the perturbed atoms, on output steps only |
| QM embedding (composite Ewald), PITI electrostatics | the electrostatic potential at selected atoms | a potential array for the requested atoms |
| A virial-based barostat, if chosen | the virial | an optional virial |

### Option A: one result per state; a trial overwrites it

**Benefits**
- The smallest state.

**Limitations**
- A rejected Monte Carlo move or exchange must recompute the forces it threw
  away.

**Performance**
- One wasted force evaluation per rejected trial. With a QM force provider, that is
  a QM calculation.

### Option B: two slots per state, the committed one and a trial

```cpp
struct Evaluation {
    double energy = 0.0;
    std::vector<double> force;               // 3 per held atom (D2.13)
    std::vector<double> force_provider_energy; // one per ForceProviderUse, unweighted, for FEP/MBAR
    std::vector<double> dU_dc;               // one per control variable: ∂U/∂c, for TI (D2.4)
    std::optional<Virial> virial;            // only when requested
    std::vector<double> potential;           // at the requested atoms (embedding, PITI)
    ParameterSums param_sums;                // PITI, output steps only
};

struct State {
    // ...
    std::array<Evaluation, 2> eval;          // [committed, trial]
    int committed = 0;
};

// A Monte Carlo move: evaluate the trial into the spare slot; keep whichever is accepted.
Evaluation& trial = s.state.eval[1 - s.state.committed];
evaluate(*s.hamiltonian, s.state /* at the trial coordinates */, trial, Request::EnergyAndForces);
if (metropolis_accept(s.state.eval[s.state.committed].energy, trial.energy /* , ... */))
    s.state.committed = 1 - s.state.committed;   // the trial's forces become live
```

**Benefits**
- An accepted trial continues with forces already computed; a rejected one
  costs nothing more.
- A plugin can keep its own state per slot (the plugin page), so a rejected
  trial doesn't disturb its SCF guess.

**Limitations**
- Every force provider writes into a slot it is given, never into a fixed buffer.

**Performance**
- One more force array per state (3n doubles), small next to neighbor lists
  and PME grids. Switching slots costs nothing.
- In QM/MM runs the QM force provider dominates every evaluation; the energy-only
  request helps FEP and MBAR only for the MM force providers.

### How other MD packages do it

- **GROMACS** writes, every `nstdhdl` steps, dH/dλ and the energy
  differences ΔH to other λ states to `dhdl.xvg`; `calc-lambda-neighbors`
  sets how many other states (−1, all of them, is recommended for MBAR).
- **LAMMPS** `compute fep` recalculates the pair energy with perturbed
  parameters at unchanged coordinates, and reports U₁ − U₀ (with the kspace
  terms, if used), its Boltzmann factor, and the volume.
- **sander** fills one energy record per evaluation
  (`potential_energy_rec`): the total, each term (bond, angle, dihedral,
  van der Waals, electrostatics, 1-4 terms, the QM/MM SCF energy, ...) and
  `dvdl` for TI. In TI with the default linear mixing, dU/dλ is the
  difference of the two groups' total energies, U₁ − U₀.
- **pmemd** fills a similar record (`pme_pot_ene_rec`) and an array of
  results with dU/dλ in it (`si_dvdl`). In TI it also keeps each end
  state's energies term by term (`ti_ene`), and adds up the energy at every
  MBAR λ inside the kernels, term by term, the softcore pair energies in the
  pair loop included (`bar_cont`).
- **pmemd** already uses a trial slot, written by hand for each move. Its
  Monte Carlo barostat (`barostat = 2`) computes the forces at the trial
  volume into a separate array and copies them over only if the move is
  accepted; on rejection it scales the box back and keeps the forces it had.
  Its replica-exchange code states the same rule for every kind of
  exchange: compute the trial into the separate force buffer `trial_frc`,
  and replace the forces with it only on success. In Hamiltonian replica
  exchange each replica computes its own energy at its partner's
  coordinates, and the replicas swap coordinates.

pmemd's trial arrays are option B, repeated in each Monte Carlo move and
exchange; option B puts the second slot in the state once, for all of them.
GROMACS and pmemd compute the energies at other λ values as part of the
step, which is this section's energy-only request; LAMMPS recalculates them.
sander and pmemd keep their energies by kind of term; this design keeps them
by force provider use, and recombines them with the weights at other λ, as
pmemd does with its per-region energies.

Sources: [GROMACS mdp options, free energy](https://manual.gromacs.org/current/user-guide/mdp-options.html);
[LAMMPS compute fep](https://docs.lammps.org/compute_fep.html);
Amber source: `AmberTools/src/sander/state.F90` (`potential_energy_rec`),
`AmberTools/src/sander/thermo_int.F90` (`mix_frcti`, dU/dλ),
`src/pmemd/src/energy_records.F90` (`pme_pot_ene_rec`),
`src/pmemd/src/state_info.F90` (`si_dvdl`), `src/pmemd/src/ti.F90`
(`ti_ene`, `bar_cont`, `ti_update_ene`), `src/pmemd/src/pairs_calc_ti_AUTO.i`
(softcore energies at the MBAR λ values), `src/pmemd/src/barostats.F90`
(`mcbar_trial`), `src/pmemd/src/remd_exchg.F90` (the rule for `trial_frc`,
`hamiltonian_exchange`).

### Suggested choice: option B

**Why:** the slots must be in the structures from the first phase (page 1),
because every force provider writes into them. Two slots make Monte Carlo moves and
Hamiltonian exchange free of recomputation, and the energies of each force provider,
the optional virial and the potential array serve the free-energy methods
without a second interface.

## D2.12 Broadcasting with MPI

**The decision:** rank 0 reads the input and builds the topology. How do the
other ranks get a copy, with few MPI calls, in a way that doesn't break when
someone adds a member? And what happens to members that are pointers?

```mermaid
flowchart LR
    T0["Topology<br/>(rank 0)"] -->|"visit_members:<br/>one list of members"| P["Packer<br/>→ a vector of bytes"]
    P -->|"MPI_Bcast size,<br/>MPI_Bcast bytes"| U["Unpacker<br/>(other ranks)"]
    U -->|"visit_members:<br/>the same list"| TN["Topology<br/>(every rank)"]
    TN -->|"after unpack"| RB["rebuild derived data;<br/>reconnect shared pointers"]
    TST["round-trip test:<br/>unpack(pack(t)) == t"] -.->|"catches a member<br/>missing from the list"| P
```

A note on cost: the topology is broadcast once, at setup. Even 100 separate
`MPI_Bcast` calls take milliseconds. The reason to pack (to
[serialize](CPP_WORDS.md#serialization) an object into bytes) is convenience and
robustness. The data that crosses MPI every step (coordinates, forces) is
already one flat array (D2.2).

### Option A: a hand-written pack and unpack per class

```cpp
std::vector<std::byte> Topology::pack() const {
    std::vector<std::byte> buf;
    append_vector(buf, charges);
    append_vector(buf, bonds);
    // ... every member, in order
    return buf;
}
void Topology::unpack(std::span<const std::byte> buf) {
    std::size_t pos = 0;
    read_vector(buf, pos, charges);
    read_vector(buf, pos, bonds);
    // ... every member, in the same order
}
```

**Benefits**
- No [templates](CPP_WORDS.md#template), easy to read.

**Limitations**
- Every member is listed twice, in two functions that must agree. A member
  added to one list but not the other compiles and sends garbage or nothing.

**Performance**
- Same as option B: one copy into a buffer, two MPI calls.

### Option B: list the members once; generic code packs, sends and unpacks

Each struct names its members once, in `visit_members`. One packer and one
unpacker, written once for the whole code, handle any struct with that
function.

```cpp
struct Topology {
    std::vector<double>   charges, masses;
    std::vector<Bond>     bonds;
    std::vector<BondType> bond_types;
    // ...
    template <class F> void visit_members(F&& f) {      // THE list of members
        f(charges); f(masses); f(bonds); f(bond_types);
    }
};

class Packer {                                           // written once
public:
    template <class T> requires std::is_trivially_copyable_v<T> && (!std::is_pointer_v<T>)
    void operator()(const T& v) { append(&v, sizeof v); }

    template <class T> requires std::is_trivially_copyable_v<T>
    void operator()(const std::vector<T>& v) {
        (*this)(static_cast<std::uint64_t>(v.size()));
        append(v.data(), v.size() * sizeof(T));
    }
    void operator()(const std::string& s) {
        (*this)(static_cast<std::uint64_t>(s.size()));
        append(s.data(), s.size());
    }
    template <class T> requires requires(T& t, Packer& p) { t.visit_members(p); }
    void operator()(T& nested) { nested.visit_members(*this); }   // structs in structs

    template <class T>
    void operator()(T*) = delete;          // raw pointers: compile error (see below)

    std::vector<std::byte> bytes;
private:
    void append(const void* p, std::size_t n) {
        const auto* b = static_cast<const std::byte*>(p);
        bytes.insert(bytes.end(), b, b + n);
    }
};
// class Unpacker: the mirror image (read the size, resize, copy out).

template <class T>
void broadcast(T& obj, MPI_Comm comm, int root) {        // written once
    int rank = 0;
    MPI_Comm_rank(comm, &rank);
    std::vector<std::byte> bytes;
    if (rank == root) { Packer p; obj.visit_members(p); bytes = std::move(p.bytes); }
    std::uint64_t n = bytes.size();
    MPI_Bcast(&n, 1, MPI_UINT64_T, root, comm);
    bytes.resize(n);
    MPI_Bcast(bytes.data(), static_cast<int>(n), MPI_BYTE, root, comm);  // C interface
    if (rank != root) { Unpacker u(bytes); obj.visit_members(u); }
}
```

The guard against a forgotten member is a test. A round trip through the
packer must give back an equal object:

```cpp
TEST(Topology, BroadcastRoundTrip) {
    Topology t = make_test_topology();   // fills EVERY member with non-default data
    Packer p;  t.visit_members(p);
    Topology back;  Unpacker u(p.bytes);  back.visit_members(u);
    EXPECT_EQ(back, t);                  // fails if visit_members misses a member
}
```

For plain members, `operator==` can be written by the compiler
(`bool operator==(const Topology&) const = default;`). Pointer members change
that; see the next subsection.

**Benefits**
- Each member is listed once, so packing and unpacking can't disagree.
- Two MPI calls send any object, nested structs included.
- The same list can drive checkpoints, a checksum that verifies all ranks
  hold the same topology, or a debug printout.
- About 150 lines, written once.

**Limitations**
- A new member must still be added to `visit_members`. The round-trip test
  catches a miss only if `make_test_topology()` gives the new member a
  non-default value.
- Raw bytes assume the same binary format on every rank (same endianness and
  struct layout), which holds on any cluster. Portable files would need a
  portable format on top.

**Performance**
- One copy into a byte buffer and two MPI calls per object. The copy is
  negligible next to reading the parm7.

### Members that are pointers

Addresses mean nothing on another rank, so no pointer value is ever sent. Each
kind of pointer member gets a rule:

| Member | What it means | Broadcast rule |
|--------|---------------|----------------|
| `std::unique_ptr<T>` | owns one object, or none | send a "present" flag, then the object; the receiver creates it with `std::make_unique<T>()` and unpacks into it |
| `std::unique_ptr<Base>` holding a derived type | owns one of several kinds (for example a restraint model) | send a type tag, then the object; the receiver creates the right type through a small factory |
| `std::shared_ptr<const T>` | shared, read-only data (the topology shared by replicas) | send the shared object **once**, then reconnect the sharing on the receiver; never send it once per owner |
| `std::vector<std::unique_ptr<Base>>` | a list of owned [polymorphic](CPP_WORDS.md#polymorphic) objects | the size, then a tag and object per entry |
| raw pointer, [reference](CPP_WORDS.md#reference), `std::span` | a view into data owned elsewhere | **not sent**; rebuilt after unpacking, by a `rebuild_derived()` function |
| handles to resources (GPU buffers, MPI communicators, plugin handles, file streams) | not data at all | **not sent**; each rank creates its own from the settings that were sent |

```cpp
// unique_ptr: a presence flag, then the object.
template <class T>
void Packer::operator()(const std::unique_ptr<T>& p) {
    (*this)(static_cast<std::uint8_t>(p != nullptr));
    if (p) (*this)(*p);
}
template <class T>
void Unpacker::operator()(std::unique_ptr<T>& p) {
    std::uint8_t present = 0;
    (*this)(present);
    if (present) { p = std::make_unique<T>(); (*this)(*p); } else { p.reset(); }
}

// Polymorphic: a tag, then the object, made by a factory on the receiver.
struct Restraint {
    virtual ~Restraint() = default;
    virtual std::uint8_t tag() const = 0;
    virtual void visit_members(Packer&) = 0;
    virtual void visit_members(Unpacker&) = 0;
};
std::unique_ptr<Restraint> make_restraint(std::uint8_t tag);   // one switch over tags

// Views and handles: not in visit_members; rebuilt after unpacking.
class QmRegion {
public:
    template <class F> void visit_members(F&& f) { f(atoms); f(charge); f(method); }
    void rebuild_derived(const Topology& top) {           // after unpack, on every rank
        region_charges_ = gather_charges(top, atoms);
    }
    std::vector<int> atoms;
    int charge = 0;
    std::string method;
private:
    std::vector<double> region_charges_;                  // derived cache, not sent
};
```

Two consequences for the round-trip test:
- The compiler-written `operator==` compares a `unique_ptr` by **address**, so
  it would report "different" after every round trip. A class with pointer
  members writes its own `operator==` that compares the objects pointed to
  (or uses a small helper that does).
- Derived members (views, caches) are excluded from the comparison, because
  they are rebuilt rather than sent.

The deleted `operator()(T*)` in the packer makes a raw pointer added to
`visit_members` a **compile error** instead of sending a meaningless address.

### What is sent, and what each rank builds

The pointer rules above, applied to the structures of this page:

| Structure | Broadcast? | On each rank |
|-----------|------------|--------------|
| `Topology` | sent once (shared by every system that uses it) | unpacked |
| a Hamiltonian's parameter builders, force provider specifications, restraints, controls | sent once per distinct Hamiltonian (tag, then object, for the polymorphic ones) | unpacked |
| `MmParameters` (the MM Hamiltonian parameters) | **not sent** | compiled from the topology and the parameter builders (D2.6) |
| parameter views (PITI), neighbor lists, local term lists (D2.13) | **not sent** | rebuilt from the data above and the state |
| plugin instances, communicators, GPU buffers | **not sent** | created from the settings that were sent |

The MM Hamiltonian parameters are the largest derived object. Compiling them
on every rank costs one pass over the term lists, which is cheaper than
sending them, and it means that every rank provably holds what the recipe
says.

### Option C: a serialization library (for example cereal)

[cereal](https://uscilab.github.io/cereal/) (header-only, BSD license) gives
option B's design ready-made, including `unique_ptr`, `shared_ptr` (sent once
and reconnected automatically) and polymorphic types.

```cpp
struct Topology {
    std::vector<double> charges;
    std::vector<Bond>   bonds;
    template <class Archive> void serialize(Archive& ar) { ar(charges, bonds); }
};
```

**Benefits**
- Pointers, sharing and polymorphism handled and tested; portable formats for
  files.

**Limitations**
- An external dependency. Its format is its own, unreadable from C or Fortran.
- Polymorphic types need registration macros.

**Performance**
- Comparable to option B for binary archives.

### Option D: one `MPI_Bcast` per member

```cpp
bcast_vector(top.charges, comm);   // size first, then data
bcast_vector(top.bonds, comm);
```

**Benefits**
- The simplest code.

**Limitations**
- Like option A, the member list lives apart from the struct, and pointer
  members need hand-written code at every call site.

**Performance**
- Many small messages, which is irrelevant at setup.

### How other MD packages do it

- **sander**: the master reads all input, then one routine, `startup`,
  broadcasts it. Each COMMON block of scalars goes in one `MPI_Bcast` that
  starts at the block's first variable and gives its length, a count kept by
  hand next to the block (`BC_MDI = 94`, with the comment "Be sure to update
  if you change things"). The three large arrays that hold the topology
  (integers, names, reals) go in one call each: option A's few-call
  broadcast. Data in modules has its own routines; the QM/MM settings, for
  example, are sent one member per call (option D).
- **pmemd**: the master reads the input and the prmtop, then each data
  module's broadcast routine is called in turn (`bcast_mdin_ctrl_dat`,
  `bcast_amber_prmtop_dat`, ...). Each sends the module's scalars as COMMON
  blocks, again one call per block with a count kept by hand
  (`mdin_ctrl_int_cnt`, whose comment lists every addition); the other ranks
  then allocate the arrays, and each array is sent with its own call. Arrays
  of term records (`bond_rec`) are sent as raw bytes. That is option D, with
  records sent as bytes as in option B.
- **LAMMPS** gives its file readers a helper, `utils::read_lines_from_file`,
  that reads lines of a file on MPI rank 0 only and broadcasts them.

sander's three large arrays are the few-call broadcast this section keeps.
Both programs depend on a member count kept by hand next to a member list:
the "forgot to update a list" failure that option B's single member list and
round-trip test are meant to prevent. Both send the sizes first and let each
rank allocate its own arrays, as options B to D do with their sizes. LAMMPS's
helper sends the input text rather than built objects. GROMACS is not
compared here.

Sources: [LAMMPS utility functions](https://docs.lammps.org/Developer_utils.html);
Amber source: `AmberTools/src/sander/parallel.F90` (`startup`),
`AmberTools/src/include/md.h` (`BC_MDI`), `AmberTools/src/sqm/qmmm_nml_module.F90`
(the QM/MM settings broadcast), `src/pmemd/src/pmemd.F90` (the master's
setup and the order of the broadcasts), `src/pmemd/src/mdin_ctrl_dat.F90`
(`bcast_mdin_ctrl_dat`, `mdin_ctrl_int_cnt`), `src/pmemd/src/prmtop_dat.F90`
(`bcast_amber_prmtop_dat`).

### Suggested choice: option B, with the pointer rules above

**Why:** it keeps what was good about the old packed arrays (a couple of MPI
calls per object) without flattening the data itself. Members are listed
once, and the round-trip test turns "forgot to broadcast a new member" into a
failing test. The deleted raw-pointer overload turns "broadcast an address"
into a compile error. The pointer rules are few and local:
- owned objects are sent by value;
- shared objects are sent once;
- views and resource handles are rebuilt on each rank.

If we later need portable checkpoint files or many polymorphic types, cereal
can replace the packer behind the same member lists.

## D2.13 Atom indices when the atoms are divided among ranks

**The decision:** when the atoms of one system are divided among the ranks of
its group, which indices do the shared data and the kernels use?

Under domain decomposition (the scale target, a [starting assumption](#starting-assumptions-for-discussion)) each rank owns the
atoms in its region of space, plus **ghost** copies of the atoms near its
boundary that its neighbors own. Atoms move between ranks as they diffuse. A
rank also re-sorts its own atoms in space whenever it rebuilds its neighbor
list, so atoms that are close in space are close in memory. The Google AI
example code (`docs/examples/GoogleAI_QMMMexample/`) does exactly that, and
its own bug shows the danger: it caches lists of local atom indices for the
halo exchange, then re-sorts the atoms, so the cached lists point at the
wrong atoms. **Anything indexed by local position must be rebuilt together
with the local order.** The topology's term lists name atoms, so they are
affected.

**What a rank holds.** The structure that holds a system's atoms on a rank,
`AtomArrays`, holds either **every atom** of the system or only **the atoms
this rank owns plus ghost copies** of its neighbors' atoms. Which one depends
on whether the run divides its atoms in space; the name deliberately says
neither. Every atom: replicated data (options A and D, and option B's
identity mapping). Owned atoms plus ghosts: domain decomposition (option B in
full, and option C). A "local index" below is a position in `AtomArrays`;
when the arrays hold every atom it equals the global id.

```mermaid
flowchart LR
    subgraph SH["shared, read-only (global atom ids)"]
        T["Topology"]
        M["MM Hamiltonian parameters<br/>term blocks: bond (i, j) as global ids"]
    end
    subgraph R["one rank's part of a system (derived)"]
        L["atom arrays: owned [0, n_owned), then ghosts<br/>(every atom owned under replicated data)<br/>global_id[local]"]
        G["global → local map"]
        LT["local term lists:<br/>bond (li, lj) as local indices"]
    end
    M -->|"at every migration or re-sort:<br/>select terms this rank computes,<br/>translate ids"| LT
    L --> G --> LT
    LT --> K["kernels see local indices only"]
```

### Two kinds of work: MM on the GPU, QM/MM and ML on the CPU

Whether dividing the atoms in space pays off depends on where a run spends
its time, and the two main kinds of run differ:

- **Large MM runs** (plain MM, alchemical MM, long sampling runs) spend their
  time in the pair loop and PME over many atoms with a cheap potential. They
  will mostly run on the GPU MM kernels. A GPU code keeps a whole system on
  its device and arranges the atoms itself: it sorts them into cells and
  chooses its own layout ([D2.2](#d22-coordinates-velocities-and-forces),
  option C). The spatial division happens inside the GPU code, on the
  device; the host's `AtomArrays` are read and written only at upload and
  download, on output steps.
- **QM/MM and ML/MM runs on the CPU** spend most of each step in the QM or
  ML force provider. A semiempirical step on a hundred-atom region costs as
  much as many MM steps, and an ab initio step far more. The MM part is a
  small fraction of the step, so making it scale across nodes saves little
  wall time. What matters more is that the QM or ML code gets its region's
  coordinates, and the MM embedding potential, cheaply on the ranks that run
  it. When every rank holds every atom, that needs no communication at all,
  also when the MM and QM tasks share the same ranks
  ([D3.3, tasks that share ranks](03-parallelization.md#d33-tasks-that-share-ranks)).

So a choice that pays off for one kind of run can complicate the other for
little gain. Domain decomposition in the CPU path would bring migration,
ghosts, an ownership rule for every term and a gather of the QM region, to
speed up the part of the step that costs least. Making the GPU code follow
the CPU's per-rank arrays would add copies to the runs where the MM speed
matters most. The options below are judged with this split in mind.

### Option A: replicated data: every rank holds every atom, in topology order

**Benefits**
- The simplest: no local indices, no migration, no ghosts. Work is divided
  by giving each rank a slice of each term list and of the pair list.

**Limitations**
- Every rank holds all coordinates and forces, and the forces are summed over
  all ranks every step.

**Performance**
- The force sum moves 3n doubles per rank per step. That stops scaling beyond
  a node or two; this is the limit domain decomposition exists to remove.

### Option B: global ids in the shared data; local indices derived per rank

The topology and the MM Hamiltonian parameters keep global atom ids, the
topology's own numbering. Each rank derives, for each of its systems:
- its local atom arrays: owned atoms first, then ghosts, each slot with its
  global id;
- a map from global id to local slot;
- **local term lists**: the terms this rank computes (for example, those
  whose first atom it owns), with their atoms translated to local slots, one
  local list per term block.

The local lists are rebuilt at every migration and every re-sort, as one
step, so they always agree with the local order.

```cpp
struct AtomArrays {                          // the atoms of one system this rank holds:
    std::vector<int>    global_id;           // every atom, or owned first, then ghosts
    std::size_t         n_owned = 0;         // == global_id.size() when every atom is held
    std::vector<double> xyz, vel;            // 3 per held atom, interleaved (vel: owned only)
};

struct LocalTerms {                          // derived; rebuilt with the local order
    std::vector<TermLists> blocks;           // one per MmParameters block, atoms as local slots
};

void rebuild_local_terms(const MmParameters& mm, const AtomArrays& atoms,
                         const GlobalToLocal& map, LocalTerms& out);
```

**Benefits**
- The shared data never changes, whatever the decomposition: one topology and
  one set of MM Hamiltonian parameters, as D2.1 and D2.5 require.
- The kernels see only local indices and contiguous local arrays, the same
  loops with or without decomposition.
- Annotations, blocks and selections stay in global ids, so a QM region or an
  end state means the same atoms on every rank.
- **The first implementation is the identity mapping:** every atom owned, no
  ghosts, global id = local slot. Phase 1 runs that way, and domain
  decomposition later fills in the mapping without changing a kernel.

**Limitations**
- Every rank holds the whole topology and the whole MM Hamiltonian
  parameters, a few hundred MB for a million atoms. For far larger systems the
  shared data would have to be divided too (option C).
- The rule for which rank computes a term that spans two ranks must be
  written once and tested (each term exactly once).

**Performance**
- Rebuilding the local term lists is a pass over the terms near this rank's
  region, at each migration (every 10–20 steps), not every step.
- Communication per step is only the ghost coordinates and the ghost forces
  ([page 3](03-parallelization.md)).

### Option C: terms travel with their atoms

Each atom carries the terms it owns (for example the bonds whose first atom it
is) in the migration messages, so no rank holds the global term lists.

**Benefits**
- Memory per rank scales with the atoms it owns, for any system size.

**Limitations**
- The topology is no longer one shared object on each rank; the term data is
  spread over the ranks and changes as atoms move.
- Parameter builders and annotations work on the global term lists (D2.6), which
  no longer exist on any rank.
- Migration messages are larger and more complex.

**Performance**
- The best memory scaling; more data in each migration.

### Option D: every rank holds every atom; the MM kernels work on a sorted copy of the rank's region

A hybrid of options A and B. As in option A, every rank holds every atom in
topology order, and that is what the rest of the code sees. In addition, the
CPU MM force provider gives each rank a region of space and keeps a packed
copy of the atoms in it, plus the atoms within the cutoff of it, sorted so
that atoms close in space are close in memory. The MM kernels (pairs and
bonded terms) run on that copy, and the forces are added back into the
full-size array, then summed over the ranks as in option A. The copy is the
packed, spatially sorted working copy of
[D2.2, option C](#d22-coordinates-velocities-and-forces) (records or
clusters), restricted to this rank's region and the atoms around it.

```cpp
class MmWorkspace {                      // inside the CPU MM force provider; derived, never sent
public:
    void rebuild(const AtomArrays& atoms, const Box& box, const Communicator& task);
        // with the neighbor list: choose this rank's region, sort its atoms and
        // the atoms around it (sort_by_cell, D2.2), rebuild the pair and
        // term lists in packed slots
    void gather(std::span<const double> xyz);               // every step: full array -> packed
    void scatter_forces(std::span<double> force) const;     // every step: packed -> full array (+=)
private:
    SortedOrder   order_;                // D2.2: slot <-> global id; the region's atoms first
    std::size_t   n_region_ = 0;         // slots [0, n_region_) are this rank's region
    PackedAtoms   packed_;               // D2.2, variant C1 (or Clusters, variant C2)
    NeighborCsr   pairs_;                // pairs with at least one atom in the region, packed slots
    LocalTerms    terms_;                // bonded terms of the region, packed slots
};

// each step, on every rank of the MM task:
ws.gather(state.atoms.xyz);
mm_kernels(ws);                          // the pairs and terms of this rank's region
ws.scatter_forces(eval.force);
sum_over_ranks(eval.force, task);        // as in option A: every rank has every force
```

**What the workspace holds: a compiled, self-contained copy.** `rebuild`
copies in, with the atoms of the region and the atoms around it, everything
the MM kernels read about them: each atom's charge (in its record) and
Lennard-Jones type, the region's bonded terms with their atoms given as
slots, and the excluded pairs as slot pairs. After a rebuild the kernels read
nothing outside the workspace except the small tables that all atoms share
(the Lennard-Jones parameters by pair of types, the Ewald tables). Between
two rebuilds only the coordinates change, so `gather` copies only them; the
parameters were copied once, at the rebuild. In that sense each rebuild
*compiles* the rank's part of the system into a self-contained subsystem,
laid out for its kernels. It is the same structure as D2.2's working copy,
not a second one.

The workspace serves the MM kernels only: the pair list and the bonded
terms. The QM and ML force providers and the other plugins do not read it.
Their calculations cannot be cut along the ranks' regions (a QM region may
cross several regions, an ML model may need whole molecules or a whole
neighborhood), so they receive their atoms in another form, through the
plugin interface; page 3 discusses which ([D3.8](03-parallelization.md#d38-what-the-qm-ml-and-other-plugin-force-providers-receive)).

Whether the local bonded terms keep a type index or carry their own
parameters (k and r0 for a bond, E = k (r − r0)²) is still open. Each term
appears once in the workspace, so carrying the parameters costs little
memory and saves one lookup per term; the shared term lists can keep their
type indices either way ([D2.3](#d23-topology-and-parameters)). The page on
the bonded terms chooses.

A parameter that changes during the run must reach the workspace too: a λ
step ([D2.4](#d24-control-variables-what-λ-is)), a protonation change in
constant-pH MD, a new scaling factor for a [REST2](METHODS.md#rest2)
replica. There are two ways:
- rebuild the workspace when a parameter changes: simple, and needed at most
  once per change;
- keep both end-state values in each slot and mix them in the kernel: no
  rebuild, but more memory per slot. pmemd.cuda does this for continuous
  constant-pH MD (see "How other MD packages do it" below).

The idea can be taken further: the integrator, the thermostat and the
constraints could also run on the sorted copy, as in pmemd.cuda, so that the
state in topology order is written only on output steps. On the CPU path
that would remove option D's main benefit (everything outside the MM kernels
sees one array in topology order), so here it is left to the GPU code, which
keeps the whole system on the device in its own order anyway (see "Two
kinds of work" above).

**Benefits**
- Everything outside the MM kernels sees one array in topology order on
  every rank: the QM and ML force providers, the integrator, constraints,
  output and plugins need no gather.
- The MM kernels get what domain decomposition would give them: atoms that
  are near each other in memory (fewer cache misses in the pair loop) and an
  aligned layout that vectorizes well.
- The work is divided in space, so each rank's pairs are compact and the
  pair count follows the region's density, which a slice of a list does not.
- No migration and no ghost exchange: every atom near a region is already on
  the rank, so moving or resizing a region is only a re-sort.
- If domain decomposition is ever added, the workspace stays: it then fills
  from the owned atoms and ghosts instead of from every atom.

**Limitations**
- The forces are still summed over all ranks every step: option A's limit.
- Two index spaces again: packed slots and global ids. The rule above
  applies: the pair lists and term lists in packed slots are rebuilt
  together with the order.
- The sort must be deterministic (ties broken by global id), so that two
  runs on the same ranks add the forces in the same order and give the
  bit-identical trajectories of
  [page 1's acceptance test](01-scope-and-roadmap.md#d12-the-first-milestones-acceptance-test),
  item 3. Different rank counts give different regions and summation
  orders, which that item allows within a tolerance.
- One more layout to test against the reference.

**Performance**
- The gather reads the region's atoms, scattered in memory, and writes them
  contiguously; with the force scatter that is a few tens of bytes per held
  atom per step, small next to a pair loop that visits each atom several
  hundred times.
- The rebuild copies the parameters as well: a few more bytes per slot and
  one pass over the region's bonded terms, once per rebuild (every 10–20
  steps), not every step.
- The gain is cache locality and aligned loads. Neither has been measured
  against option A's plain slices; it is a benchmark question.
- Communication is option A's: cheap on one node, and small next to a QM or
  ML step; it limits pure MM across many nodes.

### When dividing the atoms in space would still pay off

The split between GPU and CPU work above can change in a few cases, which is
why the design keeps domain decomposition possible (`n_owned`,
`rebuild_local_terms`) rather than ruling it out:
- pure MM on CPU-only clusters at large scale, which some users run today;
- CPU QM/MM with multiple time steps, where several MM steps run between QM
  evaluations, so the MM part's share of the time grows;
- ML potentials cheap enough to cost about as much as the MM part;
- systems large enough that every rank holding every atom runs out of
  memory, which is far beyond today's systems (see option B).

### How other MD packages do it

- **GROMACS** divides the short-range nonbonded work into spatial domains,
  one per MPI rank, each handling the particle-particle interactions of its
  members (option B in full). It can give PME a subset of ranks of its own
  (by default about a quarter, once a run has at least 12 threads), which
  resembles a task on [page 3](03-parallelization.md#d32-dividing-a-groups-ranks-among-tasks).
  It can also run the short-range nonbonded forces on a GPU while the CPU
  computes bonded forces and PME at the same time.
- **LAMMPS** partitions the box into non-overlapping subdomains, a regular
  grid of bricks by default or a tiled partition, and each process owns the
  atoms in its subdomain and keeps ghost copies of the atoms within the
  communication cutoff (option B in full).
- **sander** uses replicated data, as its source says: every rank holds
  every atom (option A). The work is divided by giving each rank a slice of
  each bonded-term list and a share of the cells of the neighbor-list grid.
  Every step the forces are summed over the ranks, in a distributed sum
  that leaves each rank the total forces on its own block of consecutive
  atoms (a reduce-scatter). Each rank moves its own atoms, and the new
  coordinates are then gathered on every rank. In TI runs the whole force
  array is summed on the group's master instead, which mixes the two end
  states' forces (D2.7) and broadcasts the result to its group.
- **pmemd** (CPU) divides the atoms in space. It sorts the atoms by the
  cells of a grid, gives each rank a range of consecutive cells, and makes
  the rank the owner of the atoms there, in small groups ("pseudo-residue
  fragments"); at constant volume each group goes to the rank of its first
  atom's cell. Every rank holds the whole topology and atom arrays of full
  length, but moves only its own atoms; it receives the coordinates of the
  other atoms its pairs need from their owners, and sends the forces on
  them back. Each rank computes the bonded terms that contain an atom it
  owns, selected from the global term lists, in global atom numbers, and
  selects them again whenever the atoms are redistributed. That is option B
  with every atom's slot kept on every rank. An optional midpoint mode
  (`midpoint = 1`) keeps only owned atoms and ghosts on each rank, in local
  indices, and sends the bonded terms along with the atoms that move to
  another rank: option C.
- **pmemd and pmemd.cuda** also build compiled copies of the kind option D's
  workspace is. At each pair-list build, pmemd copies each image's charge and
  Lennard-Jones type next to its coordinates (`map_pairlist_imgs`); its pair
  loop reads only those image arrays. pmemd.cuda sorts the atoms on the GPU
  itself (D2.2). After each sort it copies every value it keeps per atom into
  the new order: coordinates, velocities, charge, mass, the Lennard-Jones σ/ε
  pair and, with continuous constant-pH MD (`iphmd = 3`), the charges and
  Lennard-Jones values of both protonation states (`kNLRemapImage_kernel`).
  It then points the bonded work units, the SHAKE constraints and the NMR
  restraints at the atoms' new positions (`kNLRemapBondWorkUnits`,
  `kNLRemapLocalInteractions`). pmemd's copy serves the pair loop only;
  pmemd.cuda's serves the whole step, the integrator included.

The contrast: GROMACS, LAMMPS and pmemd divide the atoms because their runs
are MM runs, scaled across many nodes, where the pair loop is the step. Our
CPU path is aimed at QM/MM and ML runs, where the QM or ML step dominates;
that is closer to sander's situation (in Amber, only sander runs QM/MM), and
it is why the suggestion below keeps every atom on every rank and borrows
the spatial ordering (option D) for the MM kernels only.

Sources: the GROMACS user guide, "Getting good performance from mdrun"
(<https://manual.gromacs.org/current/user-guide/mdrun-performance.html>);
the LAMMPS developer guide, "Partitioning"
(<https://docs.lammps.org/Developer_par_part.html>);
Amber source: `AmberTools/src/sander/parallel.h` ("a replicated data
paradigm"; each rank's block of atoms), `AmberTools/src/sander/ene.F90`
(`bond`, a slice of the bond list per rank), `AmberTools/src/sander/nonbond_list.F90`
(grid cells divided among the ranks), `AmberTools/src/sander/parallel.F90`
(`fdist` and `fsum`, the force sum; `xdist`, the coordinate gather),
`src/pmemd/src/parallel_dat.F90` (the atom owner map),
`src/pmemd/src/parallel.F90` (`divide_atoms`, `distribute_crds`,
`distribute_img_frcs`, `do_atm_distribution`), `src/pmemd/src/prfs.F90`
(pseudo-residue fragments), `src/pmemd/src/bonds.F90` (`find_my_bonds`),
`src/pmemd/src/nb_pairlist.F90` (`map_pairlist_imgs`),
`src/pmemd/src/cuda/kNeighborList.cu` (`kNLRemapImage_kernel`,
`kNLRemapBondWorkUnits`, `kNLRemapLocalInteractions`),
`src/pmemd/src/mdin_ctrl_dat.F90` (`midpoint`), `src/pmemd/src/processor.F90`
and `src/pmemd/src/parallel_processor.F90` (the midpoint mode's local arrays
and the bonded terms sent with atoms).

### Suggested choice: option B's data model, with every atom held, and option D for the CPU MM kernels

**Why:**
- Option B keeps the shared, read-only topology and Hamiltonian parameters
  of D2.1 and D2.5 in global ids, and gives the kernels per-rank arrays
  and term lists from the first phase.
- `AtomArrays` holds every atom of the system (`n_owned` equals its size):
  in phase 1, and as the default for the CPU path, whose QM/MM and ML runs
  gain little from dividing the atoms and much from having all of them.
- The CPU MM kernels work on option D's workspace from the first version:
  D2.2's packed, sorted layout, one region of space per rank. It is
  internal to the CPU MM force provider, so nothing outside the MM kernels
  depends on it; a plain kernel on `AtomArrays` stays as the reference. The
  benchmark of D2.2 chooses its variant (records or clusters), not
  whether to have it.
- The GPU MM kernels keep the whole system on the device in their own
  layout and their own spatial order.
- Owned atoms plus ghosts remain possible through `n_owned` and
  `rebuild_local_terms`, for the cases in the previous subsection. Option C
  remains possible later for the shared data alone.

## D2.14 Private members and accessors, or public data?

**The decision:** do the data structures keep their members private, with a
getter and setter for each, or are they plain structs with public members?

```mermaid
flowchart TB
    Q{"Does the type have an invariant?<br/>(a rule its members must obey<br/>together, at all times)"}
    Q -->|"no: members can vary<br/>independently"| S["struct with public members<br/>Topology, State, BondType,<br/>settings"]
    Q -->|"yes"| C["class with private members<br/>and functions that keep the rule<br/>NeighborList, CellGrid, PmeGrid"]
```

### Option A: private members with a getter and a setter for each

```cpp
class BondType {
public:
    double k() const { return k_; }
    void set_k(double k) { k_ = k; }
    double r0() const { return r0_; }
    void set_r0(double r0) { r0_ = r0; }
private:
    double k_ = 0.0, r0_ = 0.0;
};
```

**Benefits**
- A rule (a range check) can be added in a setter later without changing
  callers.
- A breakpoint in the setter catches every change.

**Limitations**
- Four functions to say "two numbers", giving exactly the access a public
  member gives.
- Blocks structured bindings, aggregate initialization (`BondType{300.0,
  1.09}`), compiler-written `operator==`, and the member visitor of D2.12.

**Performance**
- None in an optimized build: trivial getters are inlined.

### Option B: public data for passive structs; private members only where there is an invariant

```cpp
struct BondType { double k = 0.0, r0 = 0.0; };    // passive data: public

class NeighborList {                               // has an invariant: private
public:
    // After build(), pairs() is valid until an atom has moved more than half
    // the skin distance since the build.
    void build(std::span<const double> xyz, const Box& box);
    bool needs_rebuild(std::span<const double> xyz) const;
    std::span<const std::pair<int, int>> pairs() const { return pairs_; }
private:
    std::vector<std::pair<int, int>> pairs_;
    std::vector<double> xyz_at_build_;             // must match pairs_: the invariant
    double skin_ = 2.0;                            // Å
};
```

**Benefits**
- Passive data reads as what it is, and the C++ features used in the other
  sections work directly.
- "Private" now signals "there is a rule here", which tells readers where to
  be careful.
- This is the current mainstream advice. The C++ Core Guidelines: use `class`
  if the class has an [invariant](CPP_WORDS.md#invariant), `struct` if the members can vary
  independently (C.2), and avoid trivial getters and setters (C.131).

**Limitations**
- If a rule appears later for a public member, its callers change. The
  compiler finds every one.
- Read-only access comes from `const` in function signatures
  (`const Topology&`), not from missing setters.

**Performance**
- None either way. The real performance rule is elsewhere: inner loops take
  spans or raw views of contiguous data, never call a function per element
  through an object.

### How other MD packages do it

- **LAMMPS**'s developer guide says "all storage is supposed to be
  encapsulated (there are a few exceptions)". Its classes derive from
  `Pointers`, which gives each one direct access to the top-level objects
  (`atom`, `force`, `domain`, ...), and its code reads the per-atom arrays
  directly (`atom->nlocal`, the `Atom::x` array).
- **sander and pmemd** keep their data public. pmemd keeps it in Fortran
  modules whose variables every routine can read and write (`prmtop_dat.F90`
  makes only three of its helper routines private; the pair list
  `gbl_ipairs` is a public module variable too). sander keeps it in COMMON
  blocks (`md.h`) and in its large arrays.

In practice LAMMPS is close to option B: classes where there is something
to protect, direct access to the large arrays the kernels loop over. sander
and pmemd make everything public, including data that has a rule, such as
the pair list. GROMACS was not compared here.

Sources: [LAMMPS code organization](https://docs.lammps.org/Developer_org.html),
[atom data](https://docs.lammps.org/Developer_atom.html);
Amber source: `src/pmemd/src/prmtop_dat.F90` (the `private` statement),
`src/pmemd/src/nb_pairlist.F90` (`gbl_ipairs`), `AmberTools/src/include/md.h`
(COMMON blocks).

### Suggested choice: option B

**Why:** most of our data (topology, state, parameters, settings) is passive,
with no rule to protect. Getters and setters would add code and block the
features the other sections rely on. The types that do have rules (neighbor
lists, cell grids, PME grids, a QM region's derived data) get private members
and functions that keep the rule, so "private" is informative again.

## Starting assumptions (for discussion)

The suggestions above rest on these assumptions. They were set at the start
of the project, and they are as open to discussion as the options: changing
one changes the suggestions that depend on it.

- **A CPU implementation first**, in double precision, with several GPUs and
  nodes added later; multi-node domain decomposition is the scale target
  (operator, 2026-11-30). D2.2 and D2.13 depend on it: they keep room for
  divided atoms and a GPU layout from the start.
- **Parallelism starts with MPI**, across nodes, later with domain
  decomposition. D2.13 keeps room for it; the parallelization page
  ([page 3](03-parallelization.md)) decides how the ranks communicate.
- **GPU builds keep the work on the GPU.** Whatever can run on the GPU runs
  there. The state stays on the device between steps, and the host copy is
  refreshed only when needed: for output, for a CPU-only force provider, or
  for a checkpoint.
- **The topology is read once and QM and ML regions are fixed at setup.**
  Rank 0 reads the input and sends it to the other ranks; nothing in it
  changes during the run. D2.5 builds the MM Hamiltonian parameters once
  because of it, and the objects of D2.12 are broadcast once, at setup.
- **The engine places link atoms** (D2.9), so they are particles of the
  engine's data, the same for every QM plugin.

## Tentative design

The suggested choices of D2.1–D2.14, added up. The design is this
combination of options; a different option in any row changes the parts of
the listing that cite its section.

| Decision | Question | Suggested option |
|---|---|---|
| [D2.1](#d21-what-a-system-is) | What a system is | C: topology, Hamiltonian and state |
| [D2.2](#d22-coordinates-velocities-and-forces) | Coordinates, velocities and forces in memory | C: interleaved in the state, plus a packed, spatially sorted copy in the CPU MM kernels (variant C1 or C2 by benchmark), a Lennard-Jones type per lane, gathered from a type-pair table |
| [D2.3](#d23-topology-and-parameters) | How the topology is organized | C: one vector per term, each entry a small struct |
| [D2.4](#d24-control-variables-what-λ-is) | What λ is | B: named control variables, declared by the Hamiltonian, valued in the state |
| [D2.5](#d25-where-the-parameters-actually-used-live) | Where the parameters actually used live | C: parameter builders write the MM Hamiltonian parameters, stored in the Hamiltonian |
| [D2.6](#d26-how-parameter-builders-work-together) | How parameter builders work together | A: parameter builders annotate; one compile step writes the parameters |
| [D2.7](#d27-end-states-that-differ-in-atoms) | End states that differ in atoms | B: every end state of the graph in one topology (A as its one-edge case) |
| [D2.8](#d28-parameter-interpolated-end-states-piti) | PITI | B: a parameter path in the Hamiltonian, a parameter view in the state |
| [D2.9](#d29-particles-that-qmmm-adds-or-treats-differently) | Particles QM/MM adds or treats differently | a checklist, no options |
| [D2.10](#d210-several-systems-per-rank-and-replicas) | Several systems per rank, and replicas | B: a group holds a list of systems, which share what they can |
| [D2.11](#d211-what-an-evaluation-produces-and-two-evaluation-slots) | What an evaluation produces | B: two slots per state, the committed one and a trial |
| [D2.12](#d212-broadcasting-with-mpi) | Broadcasting objects with MPI | B: list the members once; generic code packs, sends and unpacks (with the section's pointer rules) |
| [D2.13](#d213-atom-indices-when-the-atoms-are-divided-among-ranks) | Atom indices when the atoms are divided | B's data model with every atom held, and D for the CPU MM kernels |
| [D2.14](#d214-private-members-and-accessors-or-public-data) | Private members or public data | B: public data for passive structs, private members only where there is an invariant |

For example, option A in D2.2 removes the CPU MM kernels' working copy
below, and option A in D2.10 leaves one system per group.

This is the design the later
pages adopt; when one of them needs a change here, it changes this section
too. It is proposed code: members, types and ownership are meant; function
bodies are left out except where they state a rule. Types used but not
defined here (`ExclusionList`, `ParameterView`, `LocalTerms`, `NeighborList`,
`Restraint`, ...) are defined in the section cited, or filled in by a later
page.

```mermaid
flowchart TB
    RUN["Run"] --> G1["Group 'windows'"] & G2["Group 'qmmm'"]
    G1 --> SA["System λ=0"] & SB["System λ=0.5"]
    G2 --> SC["System"]
    T[("Topology<br/>(as read; global ids)")]
    H1[("Hamiltonian A<br/>parameter builders → MmParameters<br/>force providers, controls")]
    H2[("Hamiltonian B")]
    SA & SB -.->|"shared, read-only"| T & H1
    SC -.-> T & H2
    SA --> STA["State: atom arrays, box, T, control values,<br/>2 evaluation slots;<br/>derived: local terms, parameter view,<br/>neighbor list"]
```

### Small types

```cpp
using AtomId             = std::int32_t;    // a particle's index in the topology (global id)
using LocalIdx           = std::int32_t;    // a slot in one rank's local arrays (D2.13)
using ControlId          = std::uint16_t;   // index into Hamiltonian::controls (D2.4)
using ParameterBuilderId = std::uint8_t;    // index into Hamiltonian::parameter_builders (D2.6)

struct Box { std::array<double, 9> h; };   // cell vectors a, b, c as columns; triclinic

struct State; struct Evaluation; struct ForceProviderUse;   // defined below
```

### The topology: the input as read (D2.1, D2.3, D2.9)

```cpp
struct Bond         { AtomId i, j;       int type; };   // E = k (r - r0)²,           k in kcal/mol/Å²
struct Angle        { AtomId i, j, k;    int type; };   // E = k (θ - θ0)²,           k in kcal/mol/rad²
struct Dihedral     { AtomId i, j, k, l; int type; };   // E = V (1 + cos(nφ - γ)),   V in kcal/mol
struct Pair14       { AtomId i, j;       int type; };   // scaled 1-4 Lennard-Jones and Coulomb
struct BondType     { double k, r0; };
struct AngleType    { double k, theta0; };
struct DihedralType { double v, periodicity, phase; };
struct Pair14Type   { double scale_lj, scale_coulomb; };

struct VirtualSite  { AtomId site; std::array<AtomId, 3> frame; std::array<double, 3> weights; };
struct Molecule     { AtomId first, count; };                  // for the MC barostat
struct Selection    { std::string name; std::vector<AtomId> atoms; };   // sorted

struct LJTable {                                               // as parm7 stores it
    int ntypes = 0;
    std::vector<double> a, b;                                  // E = A/r¹² - B/r⁶, per type pair
    std::vector<double> c;                                     // 12-6-4: E -= C/r⁴; empty without
                                                               // LENNARD_JONES_CCOEF (D2.2)
};

struct Topology {
    // per particle: fields used alone stay separate vectors
    std::vector<std::string> atom_names, residue_names;
    std::vector<int>         atomic_numbers, atom_types, residue_of;
    std::vector<double>      charges, masses;                  // as read: e, amu
    // per term: what a kernel reads together sits together
    std::vector<Bond>     bonds;     std::vector<BondType>     bond_types;
    std::vector<Angle>    angles;    std::vector<AngleType>    angle_types;
    std::vector<Dihedral> dihedrals; std::vector<DihedralType> dihedral_types;
    std::vector<Pair14>   pairs14;   std::vector<Pair14Type>   pair14_types;
    CmapTerms             cmap;
    LJTable               lj;
    ExclusionList         exclusions;
    std::vector<VirtualSite> virtual_sites;
    std::vector<Molecule>    molecules;
    std::vector<Selection>   selections;                       // "ligand", "QM water", each ligand of a graph
    Box                      box_as_read;                      // the starting box; the live box is in the state

    template <class F> void visit_members(F&& f);              // D2.12: THE list of members
    bool operator==(const Topology&) const = default;
};
```

### Annotations, parameter builders and the MM Hamiltonian parameters (D2.5, D2.6, D2.8)

```cpp
struct Tag    { ParameterBuilderId by; std::uint16_t what; };   // "parameter builder 1: replaced by QM region 0"
using  TagSet = std::vector<Tag>;                       // most terms: empty

struct ChargeSet { ParameterBuilderId by; std::string name; std::vector<double> q; };   // full length
struct Override  { ParameterBuilderId by; TermKind kind; std::size_t term; ParameterValues values; };
struct PairRule  { ParameterBuilderId by; PairRuleKind kind; std::size_t selection;
                   ControlId var = 0; };                // out of the shared list; softcore pairs read control value var
struct ParameterPath;                                   // D2.8: p0, p1, rule, control variable

struct Annotations {                                    // in the topology's index space; nothing resized
    std::vector<TagSet> bond_tags, angle_tags, dihedral_tags, pair14_tags;   // one per topology term
    std::vector<ChargeSet>     charge_sets;
    std::vector<Override>      overrides;
    std::vector<PairRule>      pair_rules;
    std::vector<ParameterPath> paths;
    std::vector<std::string>   parameter_builder_names; // for the debugging printout
};

struct ParameterBuilder {                               // polymorphic; broadcast as tag + object
    virtual ~ParameterBuilder() = default;
    virtual std::string_view name() const = 0;
    virtual void annotate(const Topology&, Annotations&, ParameterBuilderId self) const = 0;  // adds, never erases
    virtual std::uint8_t tag() const = 0;
    virtual void visit_members(Packer&) = 0;
    virtual void visit_members(Unpacker&) = 0;
};
// The first parameter builders: QmRegionParameterBuilder, AlchemicalParameterBuilder, Rest2ParameterBuilder, PitiParameterBuilder.

struct TermLists {                                      // global atom ids
    std::vector<Bond> bonds; std::vector<Angle> angles;
    std::vector<Dihedral> dihedrals; std::vector<Pair14> pairs14;
};
struct TermBlock { TagSet tags; TermLists terms; };     // every term with this tag set, contiguous

struct MmParameters {                                   // the MM Hamiltonian parameters; derived on every rank
    std::vector<TermBlock> blocks;                      // block 0: untagged terms (most of the system)
    std::vector<BondType> bond_types; std::vector<AngleType> angle_types;   // overridden entries appended
    std::vector<DihedralType> dihedral_types; std::vector<Pair14Type> pair14_types;
    LJTable lj;                                         // overridden types appended
    std::vector<ChargeSet> charge_sets;                 // [0]: as read; then the parameter builders'
    ExclusionList exclusions;
    std::vector<PairRule> pair_rules;
    std::vector<ParameterPath> paths;
    Annotations record;                                 // which parameter builder changed which term (debugging)
};

MmParameters compile(const Topology&, const Annotations&);   // the compile step; detects conflicts
```

### Force providers, weights and the Hamiltonian (D2.1, D2.4, D2.5, D2.9)

```cpp
struct ControlVariable { std::string name; double initial = 0.0; };

enum class WeightKind : std::uint8_t { Constant, OneMinus, Linear };
struct Weight {                                         // w = c, c·(1 − λ) or c·λ (D2.4)
    WeightKind kind = WeightKind::Constant; ControlId var = 0; double c = 1.0;
    double value(std::span<const double> control) const;        // w at the control values
    double derivative(std::span<const double> control) const;   // ∂w/∂c[var]
};

enum class Request : std::uint8_t { EnergyOnly, EnergyAndForces };

struct ForceProvider {                                  // MM kernels, a QM plugin, an ML plugin
    virtual ~ForceProvider() = default;
    virtual void setup(const Topology&, const MmParameters&, const ForceProviderUse&) = 0;   // once
    virtual double evaluate(const State&, Request, Evaluation&, double weight) = 0;
        // adds w·F and w·∂U/∂c to the evaluation; returns the unweighted energy U
};   // the full interface, and the plugin boundary behind it: the energy and plugin page

struct ForceProviderUse {
    std::unique_ptr<ForceProvider> force_provider;      // broadcast as a specification, created per rank
    std::vector<std::size_t> blocks;                    // MM force providers: which term blocks
    std::size_t charge_set = 0;                         // which charges its electrostatics sees
    std::size_t particles  = 0;                         // QM/ML force providers: a selection in the topology
    Weight      weight;
    std::string task;                                   // which rank task runs it (page 3, D3.2)
};

struct QmMmCoupling {                                   // link atoms and embedding: the QM regions page
    std::size_t qm_force_provider;                      // index into force_providers
    LinkAtomRule links;                                 // the engine places link atoms (starting assumption)
    EmbeddingRule embedding;                            // which charges, which long-range route
};

struct Hamiltonian {
    std::vector<std::unique_ptr<ParameterBuilder>> parameter_builders; // the recipe (broadcast)
    std::shared_ptr<const MmParameters>            mm;                 // their output (compiled on every rank)
    std::vector<ForceProviderUse>                  force_providers;
    std::vector<std::unique_ptr<Restraint>>        restraints;         // read control variables (D2.4)
    std::vector<QmMmCoupling>                      couplings;
    std::vector<ControlVariable>                   controls;           // declared here; valued in the state
    ConstraintSettings                             constraints;        // which constraints apply: the integrators page

    template <class F> void visit_members(F&& f);                      // parameter builders, force provider specs, restraints, controls
};

void evaluate(const Hamiltonian&, const State&, Request, Evaluation&);
    // the engine's evaluation loop: weights, forces, the chain rule into dU_dc (D2.4)
```

### The state, its atom arrays and its evaluations (D2.2, D2.4, D2.8, D2.11, D2.13)

```cpp
struct AtomArrays {                                     // the atoms of one system this rank holds (D2.13)
    std::vector<AtomId> global_id;                      // every atom, or owned first, then ghosts
    std::size_t         n_owned = 0;                    // every atom held and owned: global_id[i] == i
    std::vector<double> xyz;                            // 3 per held atom: x0 y0 z0 x1 ... (D2.2)
    std::vector<double> vel;                            // 3 per owned atom
};

struct Evaluation {
    double energy = 0.0;
    std::vector<double> force;                          // 3 per held atom; ghost forces sent back to owners
    std::vector<double> force_provider_energy;          // one per ForceProviderUse, unweighted (FEP, MBAR)
    std::vector<double> dU_dc;                          // one per control variable: ∂U/∂c (TI)
    std::optional<std::array<double, 6>> virial;        // only when requested
    std::vector<double> potential;                      // at the requested atoms (embedding, PITI)
    ParameterSums param_sums;                           // PITI, output steps only
};

struct State {
    AtomArrays atoms;
    Box        box;
    double     temperature = 300.0, time = 0.0;         // target temperature (K), time (ps)
    std::vector<double> control;                        // one value per Hamiltonian::controls
    std::array<Evaluation, 2> eval;                     // [committed, trial] (D2.11)
    int committed = 0;

    // derived: rebuilt on each rank, never sent
    LocalTerms    terms;                                // local copies of the term blocks (D2.13)
    ParameterView params;                               // PITI (D2.8); else the Hamiltonian's tables
    NeighborList  nlist;                                // the neighbor-list page
};
```

### The CPU MM kernels' working copy (D2.2, D2.13)

Private to the CPU MM force provider: derived from the state, never sent,
never seen outside the MM kernels. Both variants are listed because the
benchmark of D2.2 chooses between them.

```cpp
using Slot = std::uint32_t;                             // a position in the working copy (D2.2)
constexpr Slot kNoSlot = ~Slot{0};                      // an atom this rank does not compute

struct SortedOrder {                                    // rebuilt with the neighbor list
    std::vector<AtomId> global_id;                      // slot -> global id (sorted by cell; ties by id)
    std::vector<Slot>   slot_of;                        // global id -> slot, or kNoSlot
};

// Variant C1: 32-byte records per atom (the Google AI example)
struct alignas(32) PackedAtom  { double x, y, z, q; };              // or x, y, z + LJ type (D2.2)
struct alignas(32) PackedForce { double fx, fy, fz, phi; };          // phi: potential; E_elec = ½ Σ q φ (D2.2)
struct PackedAtoms {
    std::vector<PackedAtom>   atom;
    std::vector<std::int32_t> lj_type;
    std::vector<PackedForce>  force;
};

// Variant C2: GROMACS-style clusters of W atoms, SoA inside each cluster
constexpr int W = 4;                                    // the SIMD width in doubles
struct alignas(64) Cluster      { std::array<double, W> x, y, z, q; };   // 128 bytes
struct alignas(64) ClusterForce { std::array<double, W> fx, fy, fz, phi; };
struct ClusterPair {
    std::uint32_t i, j;                                 // cluster indices
    std::uint32_t mask;                                 // W*W atom pairs that count (exclusions masked, D2.2)
    std::uint32_t shift;                                // periodic image of cluster j: index into shifts_ (page 6)
};
struct Clusters {
    std::vector<Cluster>                     cluster;
    std::vector<std::array<std::int32_t, W>> lj_type;   // a type per lane, not per cluster (D2.2)
    std::vector<ClusterForce>                force;
    std::vector<ClusterPair>                 pairs;
};

// The Lennard-Jones table the kernels gather from (D2.2): square, row = type of atom i
struct alignas(16) LjPair     { double a, b; };         // E = a/r¹² - b/r⁶ (kcal/mol, Å)
struct alignas(32) LjPair1264 { double a, b, c, unused; };   // 12-6-4: E = a/r¹² - b/r⁶ - c/r⁴
struct LjPairTable {
    int ntypes = 0;
    std::vector<LjPair>     entry;                      // ntypes * ntypes; empty with 12-6-4
    std::vector<LjPair1264> entry_1264;                 // instead, when MmParameters::lj has C
};

class MmWorkspace {                                     // one per system on this rank (D2.13, option D);
                                                        // the MM kernels read nothing else
public:
    void rebuild(const AtomArrays& atoms, const Box& box, const Communicator& task);
        // with the neighbor list: sort, then copy coordinates AND parameters (q, LJ type,
        // bonded terms, exclusions) into slots; again when a parameter changes (D2.13)
    void gather(std::span<const double> xyz);           // every step: coordinates only
    void scatter_forces(std::span<double> force) const; // every step: working copy -> state (+=)
private:
    SortedOrder order_;
    std::size_t n_region_ = 0;                          // slots [0, n_region_): this rank's region
    PackedAtoms packed_;                                // variant C1, or Clusters for variant C2
    NeighborCsr pairs_;                                 // C1's atom-pair list in slots, excluded pairs left out,
                                                        // with periodic images (C2: Clusters::pairs)
    LjPairTable lj_;                                    // from MmParameters::lj at setup and when it changes; the
                                                        // kernel variant (with or without 12-6-4) follows it
    std::vector<std::array<double, 3>> shifts_;         // the lattice vectors the images name; when the box changes
    LocalTerms  terms_;                                 // the region's bonded terms in slots
};
```

### Systems, groups and the run (D2.1, D2.10)

```cpp
struct System {
    std::shared_ptr<const Topology>    topology;
    std::shared_ptr<const Hamiltonian> hamiltonian;
    State                              state;
};

struct Group {
    std::string name;
    std::vector<System> systems;                        // several per rank (D2.10)
    // its communicator and tasks: page 3's tentative design
};

struct Run {                                            // as one rank holds it (page 3, D3.4)
    std::vector<std::shared_ptr<const Topology>>    topologies;    // each sent once to every group that uses it
    std::vector<std::shared_ptr<const Hamiltonian>> hamiltonians;  // likewise; null where this rank's group has no use
    Group group;                                                   // a rank belongs to exactly one group
    // the run plan and the leaders' communicator: page 3's tentative design
};
```

### Each use case on this design

The rows of page 1's use-case table, and the members each one uses:

| Use case | Uses |
|----------|------|
| Plain MM | `Topology`; no parameter builders, so `compile` gives one block and one charge set; one MM `ForceProviderUse` at constant weight; `State` |
| Several systems per rank | `Group::systems`; the systems share `topology` and `hamiltonian` |
| Alchemical change of atoms | each ligand a `Selection`; an `AlchemicalParameterBuilder` tags its terms; region blocks weighted `OneMinus` and `Linear` of a control; softcore through `PairRule`; λ in `State::control` |
| PITI | a `PitiParameterBuilder`: `Override` entries and a `ParameterPath`; `State::params`; `Evaluation::param_sums` and `potential` |
| Replica exchange, nonequilibrium switching | `State::temperature` and `control` swapped or driven by a protocol; `eval[2]`; `force_provider_energy` |
| QM/MM | a `QmRegionParameterBuilder`: replaced-term block, `ChargeSet` with the region zeroed, `PairRule` for pairs inside the region; a QM `ForceProviderUse` on a selection; `QmMmCoupling` |
| MM → QM/MM | one Hamiltonian with blocks {kept, replaced} and charge sets {as read, zeroed}, weighted force providers; or two Hamiltonians sharing one `mm` |
| ML/MM, pure ML | as QM/MM, with an ML force provider; pure ML: one ML force provider and no MM blocks |
| Several QM regions, ONIOM | several `QmRegionParameterBuilder`s, conflicts detected by `compile`; negative `Weight::c` for subtraction |

### What the later pages fill in

- **[Page 3, parallelization](03-parallelization.md):** groups' ranks and
  communicators, tasks, the work division among ranks, and, in outline, the
  halo exchange and the rule for which rank computes a term that spans two
  ranks (written 2026-12-05).
- **The input page:** how the input names systems, selections, parameter builders,
  control variables and the edge of a transformation graph; the parm7 and
  groupfile readers that fill `Topology`.
- **The energy and plugin page:** `ForceProvider` in full, the plugin
  boundary, how weighted energies and forces are combined, the sums behind
  PITI's dU/dλ.
- **The neighbor-list page:** `NeighborList`, the pair rules applied to it,
  and the lists plugins receive.
- **The PME page:** the charge sets on the grid, and the potential at
  requested atoms.
- **The integrators page:** `ConstraintSettings`, virtual-site placement and
  force spreading.
- **The QM and ML regions page:** `LinkAtomRule`, `EmbeddingRule`, several
  regions.
- **The ensembles page:** protocols, exchanges, thermostats and barostats.

## What else it affects

- [Page 1](01-scope-and-roadmap.md): the use-case table's "Data" column is
  answered by the tentative design above.
- [Old page 4](earlier/old-04-input-file-format.md), sections 1–3 and 6:
  their data parts now live here and will be removed from it.
- [Page 5, plugins](05-plugins-mpi-and-library-versions.md): coordinates and
  forces cross the boundary as one pointer and one count (interleaved layout);
  plugins write into evaluation slots and report energies per force provider use.
- [Page 6, neighbor lists](06-neighbor-lists.md): one neighbor list per
  state, in local indices; pair rules decide which pairs leave the shared
  list.
- [Page 9, QM and ML regions](09-qm-ml-regions.md): regions are selections
  in the topology; what a region replaces is a parameter builder's output.
- GPU builds: the GPU side picks its own buffer layouts and converts at upload
  and download, like option C of D2.2.
