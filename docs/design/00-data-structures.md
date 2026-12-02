# 0. Data structures: topology, state and replicas

> **Draft (2026-12-02).** This page merges the former page 1 (topology,
> replicas and sampling methods) into the data-structures page. Page 1 stays
> in place until this draft is approved.

This page covers the data structures the rest of the engine is built on:

1. [Topology versus state: what goes where](#1-topology-versus-state)
2. [Coordinates, velocities and forces in memory](#2-coordinates-velocities-and-forces)
3. [How the topology and the parameters are organized](#3-topology-and-parameters)
4. [Several replicas: how their states are stored](#4-several-replicas)
5. [Alchemical changes: shared atoms or independent copies](#5-alchemical-changes)
6. [What the sampling methods require](#6-what-the-sampling-methods-require)
7. [Broadcasting objects with MPI, including pointer members](#7-broadcasting-with-mpi)
8. [Private members and accessors, or public data](#8-private-members-and-accessors-or-public-data)

Each section explains the options with small code samples. Each option has
three lists: **Benefits**, **Limitations** and **Performance**. Performance has
its own list because the engine must be fast, and the cost of a choice should
be visible at a glance. Each section ends with a **suggested choice**. The
suggestions are starting points for discussion. None of them has been decided.

The code samples are illustrations, simplified to show one idea. They are
written in modern C++ (C++20). Data lives in standard containers. Raw pointers
appear only where data crosses a C interface (MPI, a plugin, a GPU API). Owning
pointers are `std::unique_ptr` or `std::shared_ptr`, and `new` never appears.

<details>
<summary><b>C++ used on this page</b> (for readers who know older C++)</summary>

- `std::vector<T>`: a growable array that owns its memory and frees it
  automatically. `v[i]` is as fast as a raw array access; `v.data()` gives the
  raw pointer for a C interface.
- `std::span<T>` (C++20): a pointer plus a length, owning nothing. It is how a
  function says "give me a piece of an array". It costs nothing at run time.
- `std::unique_ptr<T>`: the single owner of an object on the heap; frees it
  automatically. Created with `std::make_unique<T>(...)`.
- `std::shared_ptr<const T>`: shared ownership of a read-only object; the
  object is freed when the last owner goes away. Created with
  `std::make_shared<T>(...)`.
- `auto [a, b] = pair;` (structured bindings, C++17): unpacks the members of a
  struct or pair into named variables.
- `bool operator==(const T&) const = default;` (C++20): the compiler writes the
  comparison of every member.
- `template <class T> requires ...` (concepts, C++20): a template that accepts
  only types meeting a condition, with a clear error message otherwise.
- None of these features slow down an optimized build. The checks some of
  them add (for example bounds checks) exist only in debug builds.

</details>

## Introduction

How we hold the parm7 data and the coordinates shapes everything else in the
engine. The question becomes sharp once we look past plain MD to the methods
Amber users rely on:

- A **Monte Carlo barostat** tries a new box, compares energies, and keeps or
  undoes the move.
- **Temperature replica exchange** runs many copies of the system at different
  temperatures.
- **Hamiltonian replica exchange** runs copies that differ in some parameters
  or restraints, and needs each copy's energy under its neighbor's parameters.
- **Alchemical free energy** methods morph molecule A into molecule B through
  a parameter λ.

The existing Amber programs answer this differently. multisander starts one
complete copy of the system per Hamiltonian, as separate MPI processes. pmemd
keeps a single topology in which the atoms common to both end states are
stored and computed once. Should we store several topologies, one shared
topology, or support both? And what does that mean for the internal data
structures?

Our proposed answer starts with one separation: the **topology** (what the
parm7 file describes, read-only during a run) is kept apart from the
**state** (what changes during a run: coordinates, velocities, box,
temperature, λ). Several replicas can then share one topology while each
owns its own state. Most of the decisions below follow from that split:

- the memory layout of the state, which every kernel touches every step;
- the organization of the topology, which is read constantly but written
  almost never;
- how replicas and alchemical end states are arranged;
- how all of it reaches other MPI ranks.

```mermaid
flowchart TB
    F[("parm7 / JSON<br/>input")] -->|"read once<br/>(rank 0, then MPI_Bcast)"| T
    subgraph shared["Stored once, read-only during the run"]
        T["Topology<br/>atoms, charges, types,<br/>bonded terms, parameters,<br/>exclusions, molecules, regions"]
    end
    subgraph r0["Replica 0"]
        S0["State 0<br/>coordinates, velocities,<br/>box, T₀, λ₀"]
        N0["neighbor list 0"]
    end
    subgraph r1["Replica 1"]
        S1["State 1<br/>coordinates, velocities,<br/>box, T₁, λ₁"]
        N1["neighbor list 1"]
    end
    T --> S0 & S1
    S0 --- N0
    S1 --- N1
    S0 <-->|"exchange: swap T or λ"| S1
    S0 & S1 <-->|"GPU builds: upload/download<br/>only when needed"| G["GPU buffers<br/>(their own layout)"]
```

### The use case these choices serve

The suggestions assume what the architecture record already decided (Q2, Q5,
Q8, Q9 and Q13 in `ARCHITECTURE.md`):

- **A CPU implementation first**, in double precision. The data structures
  are designed so that several GPUs or nodes can be added later.
- **Parallelism starts with MPI**, across nodes, later with domain
  decomposition.
- **GPU builds keep the work on the GPU.** Whatever can run on the GPU runs
  there. The state stays on the device between steps, and the host copy is
  refreshed only when needed: for output, for a CPU-only force provider, or
  for a checkpoint.
- **The topology is read once.** Rank 0 reads the input and sends it to the
  other ranks. During the run it changes only through declared events, for
  example a QM region that changes (adaptive QM/MM).
- **High performance is a requirement.** Where convenience and speed conflict
  in the inner loops, speed wins. Outside the inner loops (setup, I/O,
  orchestration), clarity wins.

## 1. Topology versus state

**The decision:** which data belongs to the shared, read-only topology, and
which to the per-replica state? A value that changes during a run, or differs
between replicas, must not live in the topology. Otherwise every replica
needs its own topology copy, and every change risks touching data that other
replicas share.

| Data | Where | Why |
|------|-------|-----|
| atoms, names, masses, charges, atom types | topology | fixed by the parm7 |
| bonds, angles, dihedrals, exclusions, LJ tables | topology | fixed by the parm7 |
| molecules (atom ranges) | topology | needed by the MC barostat; fixed |
| region definitions (common, A, B, QM, ML) | topology | which atoms belong to which region |
| softcore settings, λ-dependence of each region | topology | *how* a region depends on λ |
| **λ value** | **state** | differs per replica; swapped in exchanges |
| **target temperature** | **state** | differs per replica in T-REMD; swapped |
| coordinates, velocities, forces, box | state | change every step |
| neighbor list | per state (derived) | built from that replica's coordinates |
| restraint and umbrella *centers* | state | differ per window in umbrella replica exchange |

The rule: the topology says **what the system is and how its energy depends
on λ**. The state says **where the system is now, and at which λ and
temperature**.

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

**Performance**
- Memory and cache: n replicas hold n copies of the bonded terms and
  parameters. For many small replicas sharing a CPU or GPU, the duplicated
  topology crowds the cache.

### Option B: a shared, read-only topology and one state per replica

```cpp
struct Topology { /* section 3: atoms, terms, parameters, regions */ };

struct State {                             // one per replica
    std::vector<double> xyz, vel, force;   // 3 * natom each (section 2)
    Box    box;
    double lambda = 0.0;
    double temperature = 300.0;
};

struct Replica {
    std::shared_ptr<const Topology> topology;   // shared, read-only
    State        state;                         // owned
    NeighborList nlist;                         // derived from state.xyz
};

auto top = std::make_shared<const Topology>(read_parm7("system.parm7"));
std::vector<Replica> replicas;
for (double T : {300.0, 310.0, 321.0, 332.0})
    replicas.push_back({top, State{/* ... */ .temperature = T}, {}});
```

**Benefits**
- The type system documents the split. `const Topology` can't be changed by
  a kernel by accident.
- An exchange swaps a few numbers between states (T or λ), never the
  topology.
- Hamiltonian replica exchange with different parameters gives the replicas
  that differ their own topology. Each replica holds a `shared_ptr` either to
  the common topology or to its own modified copy. Only the replicas that
  differ pay for a copy.

**Limitations**
- One more level of structure: kernels receive a topology and a state.

**Performance**
- One topology in memory and in cache for all replicas.
- The `shared_ptr` is dereferenced once per kernel call, never per atom. A
  kernel takes `const Topology&` and raw spans for its loops, so the inner
  loop costs the same as a hand-written array loop.

### Suggested choice: option B

**Why:** it costs nothing in the inner loops. It saves memory and cache when
there are replicas. It makes the topology's read-only status a compile-time
fact rather than a convention. It also handles the Hamiltonian case
naturally: share by default, copy only what differs.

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
own the memory. They are views that give the compiler the simplest possible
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

### Suggested choice: option B, interleaved

**Why:** the work that dominates CPU time (pair loops and bonded terms) needs
all three components of scattered atoms, and option B serves it best. It
gives up nothing in element-wise loops, and it matches every file and
external code we exchange coordinates with. The SoA argument comes from GPUs.
In our design the GPU keeps its own buffers in its own layout, so that
argument doesn't bind the CPU side. If a benchmark ever shows a hot CPU loop
that SoA would speed up, kernels that take spans keep the change contained.

## 3. Topology and parameters

**The decision:** how does the topology hold atoms, bonded terms,
exclusions, regions and parameters?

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
    std::vector<Region>      regions;         // common, A, B, QM, ML ...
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
- `Bond` and `BondType` are trivially copyable, so vectors of them can cross
  MPI or a C interface as raw bytes.

**Limitations**
- Many members to broadcast; section 7 answers that.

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
two-call broadcast, is available without its bookkeeping (section 7).

## 4. Several replicas

**The decision:** when many replicas share one topology (temperature or
Hamiltonian replica exchange, λ windows), how are their states stored, and
where do they run?

```mermaid
flowchart LR
    subgraph A["Option A: one State per replica"]
        direction TB
        A0["State 0: xyz[3n]"]
        A1["State 1: xyz[3n]"]
        A2["State 2: xyz[3n]"]
    end
    subgraph B["Option B: replica-major batch"]
        direction TB
        B0["xyz[replica][3n] in one block"]
    end
    A -->|"one per MPI rank or GPU<br/>(pmemd.cuda style)"| RUN1["many processes"]
    B -->|"all on one device,<br/>one kernel launch"| RUN2["one process"]
```

### Option A: one `State` object per replica

```cpp
std::vector<Replica> replicas = make_replicas(top, temperatures);
for (auto& r : replicas) compute_forces(*r.topology, r.state, r.nlist);
attempt_exchanges(replicas);                // swaps T or λ, never coordinates
```

**Benefits**
- Each replica is an ordinary system; every kernel and plugin works
  unchanged.
- Maps directly onto MPI: one replica (or a group of replicas) per rank.

**Limitations**
- Many small replicas on one device each launch their own kernels.

**Performance**
- On CPUs and for medium-to-large systems this is the right layout: each
  replica fills a rank's cores.
- On a GPU, a small system (a few thousand atoms) cannot fill the device, so
  running small replicas one at a time leaves most of the GPU idle.

### Option B: replica-major batched arrays

```cpp
struct StateBatch {                         // all replicas in one block
    std::size_t natom = 0, nrep = 0;
    std::vector<double> xyz;                // nrep * 3 * natom
    std::vector<double> temperature;        // nrep
    std::span<double> coords(std::size_t r) {
        return {xyz.data() + r * 3 * natom, 3 * natom};
    }
};
```

**Benefits**
- One kernel launch computes all replicas.

**Limitations**
- A second code path in the kernels (a batch index), and plugins must accept
  batches or be called per replica.

**Performance**
- For many small replicas on one GPU, much faster than option A: the device is
  full and launch overhead is paid once. On CPUs it brings little.

### Suggested choice: option A now; keep option B possible

**Why:** the first implementation is CPU and MPI, where one state per replica
is the natural and fastest layout. Option B pays off only for many small
replicas on one GPU. Two things keep it open without building it now:
- a replica's coordinates are always reached through a `std::span` of 3n
  numbers, which a batch can hand out just as well (`coords(r)` above);
- the topology is shared, so a batch needs no topology changes.

## 5. Alchemical changes

**The decision:** for alchemical free energy (molecule A morphing into B), do
we store two complete systems (multisander style) or one system in which the
common atoms appear once (pmemd style)? Or both?

```mermaid
flowchart TB
    subgraph A["Option A: independent copies"]
        TA["Topology A (all atoms)"] --> EA["E_A, F_A"]
        TB["Topology B (all atoms)"] --> EB["E_B, F_B"]
        EA & EB --> MIX["mix: E = (1-λ) E_A + λ E_B"]
    end
    subgraph B["Option B: shared atoms, weighted regions"]
        T["One topology:<br/>common + region A + region B"] --> R["per-region energies"]
        R --> SUM["E = E_common + (1-λ) E_A + λ E_B<br/>(+ softcore terms)"]
    end
```

### Option A: independent copies (multisander style)

```cpp
Replica a{std::make_shared<const Topology>(read_parm7("ligand_A.parm7")), state, {}};
Replica b{std::make_shared<const Topology>(read_parm7("ligand_B.parm7")), state, {}};
for (int step = 0; step < nsteps; ++step) {
    b.state.xyz = a.state.xyz;              // keep the copies identical
    const Result ra = compute(a), rb = compute(b);
    const double lam = a.state.lambda;
    for (std::size_t k = 0; k < ra.force.size(); ++k)
        a.state.force[k] = (1 - lam) * ra.force[k] + lam * rb.force[k];
    const double dEdl = rb.energy - ra.energy;          // for TI
    integrate(a.state);
}
```

**Benefits**
- Each copy is an ordinary system, so every force term, plugin and analysis
  works unchanged.
- The end states may differ in anything: atom count, force field, a QM region
  in one end state only.

**Limitations**
- The copies must be kept identical (coordinates, box) every step.

**Performance**
- About twice the cost: the common atoms (protein, water: usually over 99%)
  are computed twice. Memory for topology and neighbor lists is doubled too.

### Option B: shared atoms with weighted regions (pmemd style)

```cpp
// One topology; region A (weight 1-λ) and region B (weight λ) never interact.
const Energies e = compute_by_region(*rep.topology, rep.state);
const double lam  = rep.state.lambda;               // λ is state, not topology
const double E    = e.common + (1 - lam) * e.region_a + lam * e.region_b;
const double dEdl = e.region_b - e.region_a + e.softcore_dlambda;
```

**Benefits**
- One set of coordinates: nothing to keep in step.
- Energies at other λ values (for FEP and MBAR) are recombinations of the
  stored region energies, except for the softcore terms.

**Limitations**
- Every force term must understand regions, weights, A–B exclusions and
  softcore, external QM and ML plugins included.
- End states that differ in many atoms, or in the model (QM in one end only),
  are hard to express.

**Performance**
- The common part is computed once. Only the few changing atoms cost extra,
  so a typical alchemical step costs little more than plain MD.
- Per-region energy accumulation adds a few accumulators per kernel, which is
  cheap if region membership is precomputed per atom (a small integer array
  in the topology) rather than tested in the loop.

### Option C: support both

The two strategies are two arrangements of the same pieces: option B is one
replica with weighted regions, and option A is two replicas whose energies and
forces the ensemble layer mixes.

```cpp
// B: one replica, one Hamiltonian with weighted regions
Hamiltonian h;
h.add(mm_kernels, region_common, Weight::constant(1.0));
h.add(mm_kernels, region_a, Weight::of_lambda([](double l) { return 1 - l; }));
h.add(mm_kernels, region_b, Weight::of_lambda([](double l) { return l; }));

// A: two plain replicas, mixed by the ensemble layer
Ensemble ens;
ens.add_replica(read_parm7("ligand_A.parm7"));
ens.add_replica(read_parm7("ligand_B.parm7"));
ens.mix_linear();                           // uses each state's λ
```

**Benefits**
- Users get the fast layout when it applies and the general one when it
  doesn't, in one engine.

**Limitations**
- Two code paths to test.

**Performance**
- Each case runs at the speed of its own option. The shared/per-replica
  topology split of section 1 already allows both.

### Suggested choice: option C, built in the order B then A

**Why:** option B is the performance case Amber users expect from pmemd, so
the kernels must support weighted regions from the start. Retrofitting regions
into kernels later would touch every kernel. Option A comes almost for free
once replicas exist (section 4) and covers what option B can't (different
models in the two end states). Section 1 already makes both possible: λ in the
state, region definitions and λ-dependence in the topology.

## 6. What the sampling methods require

This section is a checklist, not a choice. These are the capabilities the
methods above need from the data structures and from every force provider.

| Method | Needs | Implication |
|--------|-------|-------------|
| Monte Carlo barostat | cheap snapshot/restore of coordinates and box; energy-only evaluation; molecule definitions | `State` is copyable; force providers offer an energy-only path; `Topology::molecules` |
| Temperature replica exchange | one topology, many states; cheap exchanges | sections 1 and 4: exchanges swap `temperature` |
| Hamiltonian replica exchange | cross-energies: replica i's coordinates under replica j's Hamiltonian | energies kept split by term and region, so only the differing terms are re-evaluated |
| TI | dE/dλ every step | region energies plus the softcore derivative |
| FEP, MBAR | energies at several λ values | region energies recombined; softcore terms re-evaluated |

```cpp
// The MC barostat move, using only the structures above.
const State saved = rep.state;                  // snapshot: one copy of a few vectors
const double e_old = energy_only(*rep.topology, rep.state);
scale_box_by_molecule(rep.state, rep.topology->molecules, trial_volume);
const double e_new = energy_only(*rep.topology, rep.state);
if (!metropolis_accept(e_old, e_new, rep.state.temperature, /* ... */))
    rep.state = saved;                          // restore
```

**Performance notes**
- A snapshot copies 3n coordinates and the box: far cheaper than the energy
  evaluations around it. Velocities and forces need not be copied for this
  move. A `Snapshot` type holding only `xyz` and `box` makes that explicit.
- An energy-only path skips the force accumulation, which is a large share
  of a nonbonded kernel's time. That is why every provider should offer it.

## 7. Broadcasting with MPI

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
`MPI_Bcast` calls take milliseconds. The reason to pack is convenience and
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
- No templates, easy to read.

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
| `std::vector<std::unique_ptr<Base>>` | a list of owned polymorphic objects | the size, then a tag and object per entry |
| raw pointer, reference, `std::span` | a view into data owned elsewhere | **not sent**; rebuilt after unpacking, by a `rebuild_derived()` function |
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

## 8. Private members and accessors, or public data?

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
  1.09}`), compiler-written `operator==`, and the member visitor of section 7.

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
  if the class has an invariant, `struct` if the members can vary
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

## What else it affects

- [Page 2, plugin interface](02-plugin-interface.md): coordinates and forces
  cross the boundary as one pointer and one count (interleaved layout);
  plugins need an energy-only path and per-region energies (section 6).
- [Page 3, neighbor lists](03-neighbor-lists.md): one neighbor list per
  replica's state; the `NeighborList` invariant of section 8.
- [Page 4, several QM regions](04-multiple-qm-regions.md): regions are
  defined in the topology; their derived data is rebuilt after broadcast.
- [Page 5, MPI rank groups](05-mpi-rank-groups.md): replicas map to ranks or
  rank groups (section 4); broadcasts run on a group's communicator.
- [Page 9, precision and determinism](09-precision-and-determinism.md) and
  [page 10, GPU portability](10-gpu-portability.md): the GPU side picks its
  own buffer layouts and converts at upload and download.
