# 2. Data structures: topology, Hamiltonian and state

> **Draft (2026-12-05), reorganized for development step 1** (see
> [page 1, the development order](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps)).
> This page gathers every consideration that shapes the data structures: the
> approved page 2 (operator, 2026-12-02) and the data parts of
> [old page 4](earlier/old-04-input-file-format.md). It ends
> with the [tentative design](#tentative-design) that the later pages adopt.
>
> **Decided:**
> - CPU first, in double precision, with several GPUs and nodes added later;
>   multi-node domain decomposition is the scale target (operator,
>   2026-11-30).
> - QM and ML regions are fixed at setup.
> - The engine places link atoms.
>
> **Approved on 2026-12-02 and carried over:** interleaved coordinates
> (section 2, which gains one option), one vector per term of small [structs](CPP_WORDS.md#struct-and-class)
> (section 3), members listed once for MPI (section 12), public data for
> passive structs (section 14).

1. [What a system is: topology, Hamiltonian and state](#1-what-a-system-is)
2. [Coordinates, velocities and forces in memory](#2-coordinates-velocities-and-forces)
3. [How the topology is organized](#3-topology-and-parameters)
4. [Control variables: what λ is](#4-control-variables-what-λ-is)
5. [Where the parameters actually used live](#5-where-the-parameters-actually-used-live)
6. [How parameter builders work together](#6-how-parameter-builders-work-together)
7. [End states that differ in atoms](#7-end-states-that-differ-in-atoms)
8. [Parameter-interpolated end states (PITI)](#8-parameter-interpolated-end-states-piti)
9. [Particles that QM/MM adds or treats differently](#9-particles-that-qmmm-adds-or-treats-differently)
10. [Several systems per rank, and replicas](#10-several-systems-per-rank-and-replicas)
11. [What an evaluation produces, and two evaluation slots](#11-what-an-evaluation-produces-and-two-evaluation-slots)
12. [Broadcasting objects with MPI, including pointer members](#12-broadcasting-with-mpi)
13. [Atom indices when the atoms are divided among ranks](#13-atom-indices-when-the-atoms-are-divided-among-ranks)
14. [Private members and accessors, or public data](#14-private-members-and-accessors-or-public-data)

Then the [tentative design](#tentative-design): the structures above in one
listing.

Each option has **Benefits**, **Limitations** and **Performance** lists, and
each decision ends with a **suggested choice** for discussion. Code samples
are modern C++ (C++20): data in standard [containers](CPP_WORDS.md#container),
[owning pointers](CPP_WORDS.md#owning-pointer) (smart pointers),
[raw pointers](CPP_WORDS.md#raw-pointer) and [handles](CPP_WORDS.md#handle) only at the MPI and
plugin C interfaces, and no manual allocation (`new`). The samples in
sections 1–14 are illustrations, simplified to show one idea. The tentative design at the bottom is the exception: it is
proposed code, complete enough for the later pages to build on.

**C++ words used on this page,** each defined on the
[C++ words page](CPP_WORDS.md): [base class](CPP_WORDS.md#base-class), [const](CPP_WORDS.md#const),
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
record of what changed (sections 5 and 6).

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

The suggestions assume what has already been decided:

- **A CPU implementation first**, in double precision. The data structures
  are designed so that several GPUs or nodes can be added later.
- **Parallelism starts with MPI**, across nodes, later with domain
  decomposition. Section 13 keeps room for it from the start; the
  parallelization page ([page 3](03-parallelization.md)) decides how the ranks
  communicate.
- **GPU builds keep the work on the GPU.** Whatever can run on the GPU runs
  there. The state stays on the device between steps, and the host copy is
  refreshed only when needed: for output, for a CPU-only force provider, or
  for a checkpoint.
- **The topology is read once.** Rank 0 reads the input and sends it to the
  other ranks. It does not change during the run: regions are fixed at setup
  (decided).
- **High performance is a requirement.** Where convenience and speed conflict
  in the inner loops, speed wins. Outside the inner loops (setup, I/O,
  orchestration), clarity wins.
- **Every use case of page 1 must fit:** plain MM, several systems per rank,
  alchemical changes of atoms, PITI, replica exchange and nonequilibrium
  switching, QM/MM, MM → QM/MM, ML/MM, and several QM regions.

## 1. What a system is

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

The approved page 2 (2026-12-02):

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
| **Hamiltonian** | the **parameter builders** (the recipe: QM regions, alchemical end states, REST2 scaling, PITI paths) and the **MM Hamiltonian parameters** they produce (the term lists and charges the MM kernels actually use); the force providers (which method acts on which selection, and with which weight of which control variable); restraints; the QM/MM coupling (embedding, link atoms); the control variables it declares | no (built once at setup; regions are fixed, decided) | yes, when the energy model is the same |
| **State** | coordinates, velocities, box, temperature, time, the current values of the control variables (λ, …), evaluation results; derived: neighbor list, parameter view | yes | never |

```cpp
struct System {
    std::shared_ptr<const Topology>    topology;      // the input as read
    std::shared_ptr<const Hamiltonian> hamiltonian;   // how the energy is computed, with the parameters it uses
    State                              state;         // where it is now
};

struct Hamiltonian {
    std::vector<std::unique_ptr<ParameterBuilder>> parameter_builders; // the recipe (sections 5 and 6)
    std::shared_ptr<const MmParameters>            mm;                 // their output: the MM Hamiltonian parameters
    std::vector<ForceProviderUse>                  force_providers;    // who computes what; each has a Weight: a constant, 1 − λ or λ
    std::vector<ControlVariable>                   controls;           // declares that λ exists, by name (section 4)
};

struct State {
    // coordinates, velocities, box, temperature, time, ...
    std::vector<double> control;     // the current value of each declared control variable, e.g. λ = 0.35
};
```

λ appears in two parts, in two roles. The Hamiltonian holds the **rule**, in
two members: `controls` declares that a control variable named λ exists (one
`ControlVariable`, section 4), and the `Weight` in each entry of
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
  in the Hamiltonian, so it is computed once and stays on record (section 5).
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

### Suggested choice: option C

**Why:** QM/MM free-energy calculations need two systems with identical
particles and different energy models, and Hamiltonian replica exchange needs
replicas with identical particles and different parameters. Neither "the
topology is the Hamiltonian" (pmemd, sander) nor "each system owns everything"
(option A) expresses that without duplication or special cases. Option B is
option C for a run in which every system has the same energy model. Three
parts express every case, and the Hamiltonian holds the parameters it computes
with.

## 2. Coordinates, velocities and forces

**The decision:** in the state, do we store n positions as three separate
arrays (`x[n]`, `y[n]`, `z[n]`, the structure-of-arrays or SoA layout), or
as one array of 3n numbers in which each atom's x, y and z sit next to each
other (`x0 y0 z0 x1 y1 z1 ...`, called "interleaved" here)? The same choice
applies to velocities and forces.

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

### Option C: interleaved in the state, plus a packed copy owned by the nonbonded kernel

This option comes from the Google AI example code
(`docs/examples/GoogleAI_QMMMexample/`, `MM_KERNELS.md`). Each atom's
position and its type (or charge) sit in one 32-byte record, aligned so that
two atoms fill a 64-byte cache line and no record straddles two lines. Forces
get their own 32-byte records; velocities and global ids stay in separate
arrays because the pair loop never reads them ("hot" and "cold" data apart).

```cpp
struct alignas(32) PackedAtom { double x, y, z; std::int32_t type, pad; };   // 32 bytes
struct alignas(32) PackedForce { double fx, fy, fz, pad; };                    // 32 bytes

class NonbondedKernel {                 // owns its layout, like a GPU buffer
public:
    void refresh(std::span<const double> xyz, std::span<const int> types);   // every step
    void add_forces_to(std::span<double> force) const;                       // back to 3n doubles
private:
    std::vector<PackedAtom>  atoms_;    // derived from the state, never sent or written
    std::vector<PackedForce> forces_;
};
```

**Benefits**
- The pair loop loads x, y, z and the type of an atom with one aligned
  256-bit load, and never touches two cache lines for one atom. With 24-byte
  interleaved records, one atom in three straddles a cache-line boundary.
- The state keeps option B's layout, so files, plugins and MPI are unchanged.
- The same idea as a GPU's own buffers: the kernel picks its layout.

**Limitations**
- One copy in and one copy out per step, written once in the kernel.
- A second layout to test against the reference.

**Performance**
- The copies cost about 2 × 32 bytes per atom per step, small next to a pair
  loop that visits each atom several hundred times.
- Coordinates take a third more memory in the packed copy. The copy exists
  only inside the nonbonded kernel.
- Whether it pays off on the CPU is a benchmark question: the gain is in
  cache lines per atom (one instead of 1.33 on average) and in aligned loads.

### Suggested choice: option B, interleaved

**Why:** the work that dominates CPU time (pair loops and bonded terms) needs
all three components of scattered atoms, and option B serves it best. It
gives up nothing in element-wise loops, and it matches every file and
external code we exchange coordinates with. The SoA argument comes from GPUs.
In our design the GPU keeps its own buffers in its own layout, so that
argument doesn't bind the CPU side. If a benchmark ever shows a hot CPU loop
that SoA would speed up, kernels that take spans keep the change contained.

Option C is the way to add a packed layout later: inside the nonbonded
kernel, as derived data, if a benchmark shows a gain. It changes nothing
outside that kernel.

## 3. Topology and parameters

**The decision:** how does the topology hold atoms, bonded terms,
exclusions, named selections and parameters? The topology holds the
parameters as read; the parameters actually used are built from them
(section 5) and stored in the same layout.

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
  scattered loads: the SoA problem of section 2 again.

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
- Many members to broadcast; section 12 answers that.

**Performance**
- One contiguous record per term, read sequentially: the best access pattern
  for bonded loops. The hardware prefetcher streams the term array.
- Per-atom fields used alone (charges for the PME grid, masses for the
  integrator) stay contiguous.
- A GPU may want bonded terms reordered (by type, by thread block). That is a
  one-time upload step, because the topology does not change.

### Suggested choice: option C

**Why:** it applies the reasoning of section 2 to the topology. Data that is
read together is stored together, and data that is read alone stays alone. It
gives the best memory access for bonded kernels, and every field is named and
typed, so offset bugs can't happen. Option A's one real advantage, a
two-call broadcast, is available without its bookkeeping (section 12).

## 4. Control variables: what λ is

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

## 5. Where the parameters actually used live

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
- **PITI** makes some parameters functions of λ (section 8).

Today, sander turns on QM/MM by **editing the topology in memory** after it
reads the prmtop: the MM charges of the QM atoms are set to zero, so the MM
electrostatics (including the Ewald sum) no longer see them; bonded terms
whose atoms all lie in the QM region are deleted; with link atoms, the charge
near the boundary can be redistributed over nearby MM atoms (sander's
`adjust_q` option). In a multisander MM → QM/MM free-energy run, two rank
groups read the **same prmtop**. One computes the plain MM energy with the
topology as read; the other edits its copy and adds the QM energy. At run
time the two groups hold different topologies for identical particles.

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
| boundary charge redistribution (link atoms) | the values of a few MM charges | the same second charge set |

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
annotate and one compile step writes the blocks (section 6).

What the blocks are and aren't:
- **Built once,** at setup, on every rank, from the broadcast topology and the
  broadcast recipe. They are never broadcast themselves (section 12).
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
- One topology, the input as read, as section 1 requires.
- The kernels loop over plain contiguous lists, so vectorization, unrolling
  and GPU coalescing are those of plain MM.
- The parameter builder is kept (the recipe), so each rank rebuilds the parameters, a
  restart rebuilds them, and the output can say how they were made.
- The changed parameters live in the Hamiltonian, not where the input is, so
  they can't be mistaken for the molecule.
- The blocks can be checked against sander's in-memory edit, term by term.

**Limitations**
- A second copy of the parameters (section 1, Performance).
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

**Benefits**
- The main MM force provider never sees a changed parameter.
- The replaced MM energy is an explicit number, useful for debugging.

**Limitations**
- The second force provider still needs a list of the replaced terms (option C), so
  the parameter builder isn't avoided, only moved.
- Large terms (the region's internal electrostatics and 1-4 terms) are
  computed and then subtracted. With fixed-point GPU accumulators, the
  cancellation costs precision.

**Performance**
- The same two charge sets as option C, plus the subtracted terms.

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
How the ranks share that work is on [page 3](03-parallelization.md#7-work-shared-by-an-mm--qmmm-pair),
and the two charge sets in one PME pass are on the PME page.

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
same lists and loses precision to cancellation. An edited topology is still
useful as an exported file, for checking against sander: written on request,
clearly named, and never read back as the system.

## 6. How parameter builders work together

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

### Suggested choice: option A

**Why:** in option A no parameter builder erases anything. All parameter builders work in the
topology's index space, which never changes, and the one change of shape
happens once, at the end, where conflicts are detected. It also keeps the
record that the stored output is for: the tags say which parameter builder changed which
term, which is useful for debugging. Option B loses that record in zeros;
options C and D make the order of the parameter builders matter.

## 7. End states that differ in atoms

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
- The region blocks are compiled once (section 6), not tested per term.

### Suggested choice: option B, with option A as its one-edge case

**Why:** the data structures have to carry λ-weighted regions from the first
phase anyway (page 1). Allowing any number of end states, rather than exactly
two, costs little when the structures are first designed, and it keeps open
the consistent-ensemble transformation graphs.

## 8. Parameter-interpolated end states (PITI)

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

### Suggested choice: option B

**Why:** it adds PITI without touching the regular kernels. The topology and
the parameters stay shared, the Hamiltonian stays a fixed function (the path
is a parameter builder's output), and the state carries only λ and a derived view, as
section 4 asks.

## 9. Particles that QM/MM adds or treats differently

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
(decided), so they belong to the Hamiltonian's QM/MM coupling and exist only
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

## 10. Several systems per rank, and replicas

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

### Suggested choice: option B

**Why:** it removes the one-system-per-process limit, the main reason
groupfiles exist, and costs nothing when the user asks for one system per
group. How many ranks a group gets, and how its ranks divide the work, is
[page 3](03-parallelization.md)'s question.

## 11. What an evaluation produces, and two evaluation slots

**The decision:** what does one energy evaluation produce, and does a state
keep one result or two?

The methods of page 1 need more than a total energy and forces:

| Method | Needs | Implication for the data |
|--------|-------|--------------------------|
| Hamiltonian replica exchange, Monte Carlo moves (barostat, others) | energies **and** forces of both candidates; the accepted one continues with its own forces | two evaluation slots per state; the algorithm selects one, with no recomputation |
| TI | dU/dλ every step | `dU_dc`, one per control variable: the chain rule through the weights plus each force provider's own ∂U/∂λ (section 4) |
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
    std::vector<double> force;               // 3 per local atom (section 13)
    std::vector<double> force_provider_energy; // one per ForceProviderUse, unweighted, for FEP/MBAR
    std::vector<double> dU_dc;               // one per control variable: ∂U/∂c, for TI (section 4)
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

### Suggested choice: option B

**Why:** the slots must be in the structures from the first phase (page 1),
because every force provider writes into them. Two slots make Monte Carlo moves and
Hamiltonian exchange free of recomputation, and the energies of each force provider,
the optional virial and the potential array serve the free-energy methods
without a second interface.

## 12. Broadcasting with MPI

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
already one flat array (section 2).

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
| `MmParameters` (the MM Hamiltonian parameters) | **not sent** | compiled from the topology and the parameter builders (section 6) |
| parameter views (PITI), neighbor lists, local term lists (section 13) | **not sent** | rebuilt from the data above and the state |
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

## 13. Atom indices when the atoms are divided among ranks

**The decision:** when the atoms of one system are divided among the ranks of
its group, which indices do the shared data and the kernels use?

Under domain decomposition (the scale target, decided) each rank owns the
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

```mermaid
flowchart LR
    subgraph SH["shared, read-only (global atom ids)"]
        T["Topology"]
        M["MM Hamiltonian parameters<br/>term blocks: bond (i, j) as global ids"]
    end
    subgraph R["one rank's part of a system (derived)"]
        L["local atoms:<br/>owned [0, n_owned), then ghosts<br/>global_id[local]"]
        G["global → local map"]
        LT["local term lists:<br/>bond (li, lj) as local indices"]
    end
    M -->|"at every migration or re-sort:<br/>select terms this rank computes,<br/>translate ids"| LT
    L --> G --> LT
    LT --> K["kernels see local indices only"]
```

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
struct LocalAtoms {                          // one rank's part of one system
    std::vector<int>    global_id;           // owned first, then ghosts
    std::size_t         n_owned = 0;
    std::vector<double> xyz, vel;            // 3 per local atom, interleaved (vel: owned only)
};

struct LocalTerms {                          // derived; rebuilt with the local order
    std::vector<TermLists> blocks;           // one per MmParameters block, atoms as local slots
};

void rebuild_local_terms(const MmParameters& mm, const LocalAtoms& atoms,
                         const GlobalToLocal& map, LocalTerms& out);
```

**Benefits**
- The shared data never changes, whatever the decomposition: one topology and
  one set of MM Hamiltonian parameters, as sections 1 and 5 require.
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
- Parameter builders and annotations work on the global term lists (section 6), which
  no longer exist on any rank.
- Migration messages are larger and more complex.

**Performance**
- The best memory scaling; more data in each migration.

### Suggested choice: option B, with the identity mapping first

**Why:** it keeps the shared, read-only topology and Hamiltonian parameters
of sections 1 and 5, and it confines domain decomposition to derived per-rank
data. The kernels take local indices and local arrays from the first phase, so
when domain decomposition arrives, only the mapping and the communication are
new. The memory cost of holding the global data on every rank matters only
far beyond the systems Amber users run today; option C remains possible later
for the shared data alone.

## 14. Private members and accessors, or public data?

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
  1.09}`), compiler-written `operator==`, and the member visitor of section 12.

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

### Suggested choice: option B

**Why:** most of our data (topology, state, parameters, settings) is passive,
with no rule to protect. Getters and setters would add code and block the
features the other sections rely on. The types that do have rules (neighbor
lists, cell grids, PME grids, a QM region's derived data) get private members
and functions that keep the rule, so "private" is informative again.

## Tentative design

The suggested choices of sections 1–14, added up. This is the design the later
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
    SA --> STA["State: local atoms, box, T, control values,<br/>2 evaluation slots;<br/>derived: local terms, parameter view,<br/>neighbor list"]
```

### Small types

```cpp
using AtomId             = std::int32_t;    // a particle's index in the topology (global id)
using LocalIdx           = std::int32_t;    // a slot in one rank's local arrays (section 13)
using ControlId          = std::uint16_t;   // index into Hamiltonian::controls (section 4)
using ParameterBuilderId = std::uint8_t;    // index into Hamiltonian::parameter_builders (section 6)

struct Box { std::array<double, 9> h; };   // cell vectors a, b, c as columns; triclinic

struct State; struct Evaluation; struct ForceProviderUse;   // defined below
```

### The topology: the input as read (sections 1, 3, 9)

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

    template <class F> void visit_members(F&& f);              // section 12: THE list of members
    bool operator==(const Topology&) const = default;
};
```

### Annotations, parameter builders and the MM Hamiltonian parameters (sections 5, 6, 8)

```cpp
struct Tag    { ParameterBuilderId by; std::uint16_t what; };   // "parameter builder 1: replaced by QM region 0"
using  TagSet = std::vector<Tag>;                       // most terms: empty

struct ChargeSet { ParameterBuilderId by; std::string name; std::vector<double> q; };   // full length
struct Override  { ParameterBuilderId by; TermKind kind; std::size_t term; ParameterValues values; };
struct PairRule  { ParameterBuilderId by; PairRuleKind kind; std::size_t selection;
                   ControlId var = 0; };                // out of the shared list; softcore pairs read control value var
struct ParameterPath;                                   // section 8: p0, p1, rule, control variable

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

### Force providers, weights and the Hamiltonian (sections 1, 4, 5, 9)

```cpp
struct ControlVariable { std::string name; double initial = 0.0; };

enum class WeightKind : std::uint8_t { Constant, OneMinus, Linear };
struct Weight {                                         // w = c, c·(1 − λ) or c·λ (section 4)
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
    std::string task;                                   // which rank task runs it (page 3, section 2)
};

struct QmMmCoupling {                                   // link atoms and embedding: the QM regions page
    std::size_t qm_force_provider;                      // index into force_providers
    LinkAtomRule links;                                 // the engine places link atoms (decided)
    EmbeddingRule embedding;                            // which charges, which long-range route
};

struct Hamiltonian {
    std::vector<std::unique_ptr<ParameterBuilder>> parameter_builders; // the recipe (broadcast)
    std::shared_ptr<const MmParameters>            mm;                 // their output (compiled on every rank)
    std::vector<ForceProviderUse>                  force_providers;
    std::vector<std::unique_ptr<Restraint>>        restraints;         // read control variables (section 4)
    std::vector<QmMmCoupling>                      couplings;
    std::vector<ControlVariable>                   controls;           // declared here; valued in the state
    ConstraintSettings                             constraints;        // which constraints apply: the integrators page

    template <class F> void visit_members(F&& f);                      // parameter builders, force provider specs, restraints, controls
};

void evaluate(const Hamiltonian&, const State&, Request, Evaluation&);
    // the engine's evaluation loop: weights, forces, the chain rule into dU_dc (section 4)
```

### The state, its local atoms and its evaluations (sections 2, 4, 8, 11, 13)

```cpp
struct LocalAtoms {                                     // this rank's part of one system
    std::vector<AtomId> global_id;                      // owned first, then ghosts
    std::size_t         n_owned = 0;                    // phase 1: every atom owned, global_id[i] == i
    std::vector<double> xyz;                            // 3 per local atom: x0 y0 z0 x1 ... (section 2)
    std::vector<double> vel;                            // 3 per owned atom
};

struct Evaluation {
    double energy = 0.0;
    std::vector<double> force;                          // 3 per local atom; ghost forces sent back to owners
    std::vector<double> force_provider_energy;          // one per ForceProviderUse, unweighted (FEP, MBAR)
    std::vector<double> dU_dc;                          // one per control variable: ∂U/∂c (TI)
    std::optional<std::array<double, 6>> virial;        // only when requested
    std::vector<double> potential;                      // at the requested atoms (embedding, PITI)
    ParameterSums param_sums;                           // PITI, output steps only
};

struct State {
    LocalAtoms atoms;
    Box        box;
    double     temperature = 300.0, time = 0.0;         // target temperature (K), time (ps)
    std::vector<double> control;                        // one value per Hamiltonian::controls
    std::array<Evaluation, 2> eval;                     // [committed, trial] (section 11)
    int committed = 0;

    // derived: rebuilt on each rank, never sent
    LocalTerms    terms;                                // local copies of the term blocks (section 13)
    ParameterView params;                               // PITI (section 8); else the Hamiltonian's tables
    NeighborList  nlist;                                // the neighbor-list page
};
```

### Systems, groups and the run (sections 1, 10)

```cpp
struct System {
    std::shared_ptr<const Topology>    topology;
    std::shared_ptr<const Hamiltonian> hamiltonian;
    State                              state;
};

struct Group {
    std::string name;
    std::vector<System> systems;                        // several per rank (section 10)
    // its communicator and tasks: page 3's tentative design
};

struct Run {                                            // as one rank holds it (page 3, section 4)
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
  and download, like option C of section 2.
