# 0. Data structures: coordinates, topology, broadcasting, encapsulation

This page covers the data structures everything else is built on. It asks four
questions, each in its own section:

1. [How should coordinates, velocities and forces be laid out in CPU memory?](#1-coordinates-velocities-and-forces)
2. [How should the topology and the force-field parameters be organized?](#2-topology-and-parameters)
3. [How do we broadcast such objects with MPI, robustly?](#3-broadcasting-with-mpi)
4. [Private members with getters and setters, or public data?](#4-private-members-and-accessors-or-public-data)

Every section explains the options with small code samples, lists their
benefits and limitations, and ends with a **suggested choice**. The suggestions
are a starting point for discussion. None of them has been decided.

The code samples are illustrations, simplified to show one idea. They are
written in modern C++ (C++20). Data lives in standard containers. Raw pointers
appear only where data crosses a C interface (MPI, a plugin, a GPU API). Owning
pointers are `std::unique_ptr` or `std::shared_ptr`, and `new` never appears.

## Introduction

The architecture draft started from the rule "favor a structure of arrays
(SoA) over an array of structures (AoS)", which is the usual advice for GPU
codes. For the CPU driver that rule deserves a second look:

- A GPU build copies coordinates into device buffers anyway. The GPU code can
  choose its own layout for those buffers, whatever the CPU layout is.
- An MD code almost never reads one component of a position without the other
  two. A distance needs x, y and z together, and a force adds to all three.

The same questions come up for the topology and the parameters: how many
arrays, which types, and who may change them. The old Amber habit was to pack
everything into one integer array and one real array. That made it easy to
broadcast an object with a few MPI calls instead of one call per variable.
Modern C++ offers other ways to get the same benefit without the bookkeeping.

### The use case these choices serve

The suggestions below assume the use case the architecture record already
decided (Q2, Q5, Q8, Q9, Q13 in `ARCHITECTURE.md`):

- **A CPU implementation first**, in double precision, with data structures
  designed so that several GPUs or nodes can be added later.
- **Parallelism starts with MPI**, across nodes, later with domain
  decomposition.
- **GPU builds keep the work on the GPU.** Whatever can run on the GPU runs
  there, so coordinates stay on the device between steps. The host copy is
  refreshed only when it is needed: output, a CPU-only force provider, a
  checkpoint.
- **The topology is read once.** Rank 0 reads the parm7 (or the new JSON
  input), then sends it to the other ranks. After setup it changes rarely, for
  example when λ or a QM region changes.
- **Per-step data is coordinates, velocities and forces.** These are what the
  inner loops touch millions of times.

```mermaid
flowchart LR
    F[("parm7 / JSON<br/>input files")] -->|"read once<br/>(rank 0)"| T0["Topology<br/>+ parameters<br/>(rank 0)"]
    T0 -->|"pack, MPI_Bcast,<br/>unpack (section 3)"| TN["Topology<br/>+ parameters<br/>(every rank)"]
    TN --> K["Force kernels<br/>(bonds, LJ, PME)"]
    C["Coordinates,<br/>velocities, forces<br/>(section 1)"] <-->|"every step"| K
    C <-->|"upload / download<br/>only when needed<br/>(own GPU layout)"| G["GPU buffers"]
```

The topology is written once and read many times, and it crosses MPI once.
The coordinates are written and read every step, by every kernel. The two have
different needs, so they don't have to follow the same layout rule.

## 1. Coordinates, velocities and forces

**The decision:** in CPU memory, do we store the positions of n atoms as three
separate arrays (`x[n]`, `y[n]`, `z[n]`, the SoA layout) or as one array of
3n numbers in which each atom's x, y and z sit next to each other
(`x0 y0 z0 x1 y1 z1 ...`, called "interleaved" here)? The same choice applies to
velocities and forces.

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
    P["pair (i, j) in a<br/>neighbor list"] -->|"3 places in memory<br/>per atom"| SOA
    P -->|"1 place in memory<br/>per atom"| AOS
```

A CPU reads memory in cache lines of 64 bytes, which is 8 doubles. A
neighbor-list loop visits atoms in a scattered order. For each atom it touches,
option A loads three cache lines, one from each array. Option B loads one,
because the three components sit next to each other.

### Option A: separate x, y, z arrays (SoA)

```cpp
struct Coordinates {
    std::vector<double> x, y, z;            // one entry per atom
};

// A pair loop: each atom costs three scattered loads.
void lj_forces(const Coordinates& r, Coordinates& f,
               const std::vector<std::pair<int, int>>& pairs) {
    for (auto [i, j] : pairs) {
        const double dx = r.x[i] - r.x[j];
        const double dy = r.y[i] - r.y[j];
        const double dz = r.z[i] - r.z[j];
        const double s = pair_scale(dx * dx + dy * dy + dz * dz);
        f.x[i] += s * dx;  f.y[i] += s * dy;  f.z[i] += s * dz;
        f.x[j] -= s * dx;  f.y[j] -= s * dy;  f.z[j] -= s * dz;
    }
}
```

**Benefits**
- Loops that run over all atoms in order (the integrator, a thermostat, a
  center-of-mass sum) vectorize easily: a SIMD register gets four or eight
  x values in one load.
- It is the layout many GPU kernels prefer, so a GPU build could copy the
  arrays to the device without reordering.

**Limitations**
- Pair loops and bonded terms visit atoms in a scattered order and need all
  three components. Each atom then costs three cache lines instead of one,
  and three times as many entries in the hardware's address-translation
  cache.
- Every function that handles coordinates needs three arrays (or a struct of
  three), and every C interface needs three pointers.
- The interface to the outside world is interleaved anyway: rst7, NetCDF,
  ParmEd and most ML and QM codes store `x y z` per atom. Option A converts at
  every such boundary.

### Option B: interleaved 3×n array

```cpp
struct Coordinates {
    std::vector<double> xyz;                // 3 * natom: x0 y0 z0 x1 y1 z1 ...

    std::size_t size() const { return xyz.size() / 3; }
    std::span<double, 3> operator[](std::size_t i) {
        return std::span<double, 3>(xyz.data() + 3 * i, 3);
    }
    std::span<const double, 3> operator[](std::size_t i) const {
        return std::span<const double, 3>(xyz.data() + 3 * i, 3);
    }
};

// The same pair loop: each atom costs one load.
void lj_forces(const Coordinates& r, Coordinates& f,
               const std::vector<std::pair<int, int>>& pairs) {
    for (auto [i, j] : pairs) {
        auto ri = r[i], rj = r[j];
        auto fi = f[i], fj = f[j];
        const double d[3] = {ri[0] - rj[0], ri[1] - rj[1], ri[2] - rj[2]};
        const double s = pair_scale(d[0] * d[0] + d[1] * d[1] + d[2] * d[2]);
        for (int k = 0; k < 3; ++k) { fi[k] += s * d[k];  fj[k] -= s * d[k]; }
    }
}

// The integrator is still one plain loop over 3 * natom numbers,
// which the compiler vectorizes as well as it would option A.
void drift(Coordinates& r, const Coordinates& v, double dt) {
    for (std::size_t k = 0; k < r.xyz.size(); ++k) r.xyz[k] += dt * v.xyz[k];
}

// A C interface (a plugin, MPI, a file writer) takes one pointer and a count.
extern "C" void plugin_set_coordinates(const double* xyz, int natom);
// plugin_set_coordinates(r.xyz.data(), static_cast<int>(r.size()));
```

**Benefits**
- Scattered access (neighbor lists, bonded terms, QM and ML regions picked by
  index) costs one cache line per atom.
- Element-wise loops (integrators, thermostats, scaling) are a single loop over
  3n contiguous numbers. They vectorize just as well as in option A, because
  they treat x, y and z the same.
- It matches rst7, NetCDF, ParmEd and the QM and ML codes, so data crosses
  files and plugins with no reordering.
- One pointer and one count describe the whole array at a C boundary.

**Limitations**
- A loop that reads only one component (for example the z coordinate for a
  membrane profile) reads three times the data it needs. Such loops are rare
  and not in the inner kernels.
- A GPU kernel that wants SoA or padded `float4` data needs a conversion on
  upload and download. With the GPU-resident design this happens only on
  output steps, so its cost is small.

### Option C: hide the layout behind a view

Whichever layout we choose, the kernels can reach the data through a small
view type, so that a later change of layout touches one file. The view costs
nothing at run time.

```cpp
class CoordView {                           // non-owning: the data stays in Coordinates
public:
    explicit CoordView(std::span<double> xyz) : xyz_(xyz) {}
    double& x(std::size_t i) { return xyz_[3 * i]; }
    double& y(std::size_t i) { return xyz_[3 * i + 1]; }
    double& z(std::size_t i) { return xyz_[3 * i + 2]; }
private:
    std::span<double> xyz_;
};
```

**Benefits**
- Kernels don't depend on the layout; benchmarks can compare A and B later
  without rewriting kernels.

**Limitations**
- One more type to learn. It does not remove the decision: files, plugins and
  MPI still see the real layout.

### Suggested choice: option B, interleaved, used through `std::span`

Store positions, velocities and forces as one `std::vector<double>` of 3n
numbers each. Kernels use `std::span` views (option C) where that keeps them
readable.

**Why:** the CPU work that dominates the run time is pair loops and bonded
terms, which visit atoms in a scattered order and always need all three
components. Option B serves those loops best. It gives up nothing in the
element-wise loops, and it matches every file and external code we exchange
coordinates with. The usual argument for SoA comes from GPUs. In our design,
coordinates live on the GPU between steps and the GPU code chooses its own
layout for its buffers, so that argument does not bind the CPU layout. If a
benchmark later shows a hot CPU loop that SoA would speed up, the views keep
that change contained.

This revises the draft guideline "favor SoA" for the host side. The GPU side
keeps whatever layout its kernels need.

## 2. Topology and parameters

**The decision:** how do we hold the parm7 content (atoms, charges, masses,
atom types, bonds, angles, dihedrals, exclusions) and the parameters (force
constants, equilibrium values, Lennard-Jones tables)?

```mermaid
flowchart TB
    subgraph A["Option A: two long arrays"]
        IA["ints: natom | nbond | bond i,j,type ... | angle i,j,k,type ..."]
        RA["reals: charges ... | masses ... | bond k, r0 ... "]
        OF["offset table:<br/>where each section starts"]
    end
    subgraph B["Option B: one vector per field"]
        B1["bond_i, bond_j, bond_type"]
        B2["bond_k, bond_r0"]
    end
    subgraph C["Option C: one vector per term,<br/>each entry a small struct"]
        C1["bonds: {i, j, type} {i, j, type} ..."]
        C2["bond_types: {k, r0} {k, r0} ..."]
    end
```

### Option A: one integer array and one real array, with accessors

This is the classic Fortran Amber layout: every integer goes into one array,
every real into another, and an offset table says where each section starts.

```cpp
class Topology {
public:
    int natom() const { return ints_[0]; }
    int nbond() const { return ints_[1]; }
    std::span<const int> bond_atoms() const {          // i, j, type, i, j, type, ...
        return {ints_.data() + off_.bonds, 3 * static_cast<std::size_t>(nbond())};
    }
    std::span<const double> charges() const {
        return {reals_.data() + off_.charges, static_cast<std::size_t>(natom())};
    }
    void set_charge(int atom, double q) { reals_[off_.charges + atom] = q; }
private:
    struct Offsets { std::size_t bonds = 0, charges = 0 /* ... one per section */; };
    std::vector<int>    ints_;
    std::vector<double> reals_;
    Offsets             off_;
};
```

**Benefits**
- Two MPI calls broadcast the whole topology.
- It maps directly onto parm7's `%FLAG` sections, which are flat lists too.

**Limitations**
- Every field needs an accessor written by hand, plus an entry in the offset
  table. A wrong offset silently reads another section's numbers.
- Adding atoms or bonds (a QM link atom, a new restraint) shifts every later
  section and invalidates the offsets.
- Strings (atom names, residue names) and booleans don't fit either array.
- The types say nothing: a bond's atom index and a residue count are both just
  `int` in the same array.
- Debuggers and readers see two anonymous arrays instead of named data.

### Option B: one vector per field

```cpp
struct Topology {
    std::vector<std::string> atom_names;
    std::vector<double> charges, masses;
    std::vector<int> atom_types;

    std::vector<int> bond_i, bond_j, bond_type;   // one entry per bond
    std::vector<double> bond_k, bond_r0;          // one entry per bond type
    // ... angles, dihedrals, exclusions, LJ tables
};
```

**Benefits**
- Every field is named and typed. Adding a field is adding one line.
- Fields that are used alone (the charges for the PME grid, the masses for the
  integrator) are contiguous.

**Limitations**
- A bond is split across three vectors that must stay the same length. Code
  that adds or sorts bonds has to update all three in step.
- The bonded kernels read i, j and type together, so they touch three arrays
  per bond: the same cost as SoA coordinates in section 1.
- Many separate vectors to broadcast (section 3 deals with that).

### Option C: one vector per term, each entry a small struct

```cpp
struct Bond     { int i, j, type; };           // what a bonded kernel reads together
struct BondType { double k, r0; };             // E = k (r - r0)^2, k in kcal/mol/Å²
struct Angle    { int i, j, k, type; };
struct AngleType{ double k, theta0; };

struct Topology {
    // per atom: fields that are often used alone stay separate vectors
    std::vector<std::string> atom_names;
    std::vector<double> charges, masses;
    std::vector<int> atom_types;

    // per term: what a kernel reads together sits together
    std::vector<Bond>      bonds;
    std::vector<BondType>  bond_types;
    std::vector<Angle>     angles;
    std::vector<AngleType> angle_types;
    // ... dihedrals, exclusions, LJ tables

    bool operator==(const Topology&) const = default;   // used by the tests in section 3
};

double bond_energy(const Topology& top, const Coordinates& r) {
    double e = 0.0;
    for (const auto& [i, j, type] : top.bonds) {
        const auto [k, r0] = top.bond_types[type];
        const double d = distance(r[i], r[j]) - r0;
        e += k * d * d;
    }
    return e;
}
```

**Benefits**
- A bond is one object. It can't be half-added, and sorting or filtering bonds
  (for example the bonds inside a QM region) is one standard algorithm call.
- The kernel reads one contiguous record per term, which is the access
  pattern of bonded loops.
- `Bond` and `BondType` are trivially copyable, so a vector of them can cross
  MPI or a C interface as raw bytes.
- Per-atom fields that are used alone (charges, masses) stay in their own
  vectors, so each kind of data gets the layout its users need.
- The struct documents itself: field names, types, and the force-constant
  convention next to the data.

**Limitations**
- Still many members to broadcast; section 3 answers that.
- A GPU kernel may want a different layout for the bonded terms (sorted by
  type, split by warp). That is a GPU upload step, as for coordinates.

### Suggested choice: option C, per-term vectors of small structs, plus per-atom vectors

**Why:** this applies the reasoning of section 1 to the topology. Data that is
read together is stored together (a bond's atoms and type), and data that is
read alone stays alone (charges, masses). Every field is named and typed, so a
wrong offset can't happen, and adding a term type is one struct and one vector.
Option A's only real advantage, broadcasting in two calls, can be had without
its bookkeeping (section 3). Its other benefit, the match with parm7's flat
sections, matters only in the parm7 reader, which is one function.

## 3. Broadcasting with MPI

**The decision:** rank 0 reads the input and builds the topology. How do the
other ranks get a copy, with few MPI calls, in a way that does not break when
someone adds a member to the struct?

```mermaid
flowchart LR
    T0["Topology<br/>(rank 0)"] -->|"visit_members:<br/>one list of members"| P["Packer<br/>→ a vector of bytes"]
    P -->|"MPI_Bcast size,<br/>MPI_Bcast bytes"| U["Unpacker<br/>(every other rank)"]
    U -->|"visit_members:<br/>the same list"| TN["Topology<br/>(every rank)"]
    TST["round-trip test:<br/>unpack(pack(t)) == t"] -.->|"catches a member<br/>missing from the list"| P
```

A note on cost first. The topology is broadcast once, at setup. Even 100
separate `MPI_Bcast` calls take milliseconds. The reason to pack is
convenience and robustness, not speed. The per-step data that does cross MPI
every step (coordinates, forces) is already one flat array in section 1.

### Option A: a hand-written pack and unpack per class

This is the habit from the Fortran code, updated to C++: each class writes a
`pack()` that copies its members into a buffer and an `unpack()` that reads
them back in the same order.

```cpp
std::vector<std::byte> Topology::pack() const {
    std::vector<std::byte> buf;
    append(buf, charges.size());  append(buf, charges);
    append(buf, bonds.size());    append(buf, bonds);
    // ... every member, in order
    return buf;
}
void Topology::unpack(std::span<const std::byte> buf) {
    std::size_t pos = 0;
    charges.resize(read<std::size_t>(buf, pos));  read_into(buf, pos, charges);
    bonds.resize(read<std::size_t>(buf, pos));    read_into(buf, pos, bonds);
    // ... every member, in the same order
}
```

**Benefits**
- No library, no templates. Easy to understand.

**Limitations**
- Every member is listed twice, in two functions that must agree. Adding a
  member and forgetting one of the two lists compiles fine and sends garbage
  or nothing.

### Option B: list the members once, and let generic code pack, broadcast and unpack

Each struct names its members exactly once, in a `visit_members` function.
One small generic packer and unpacker, written once for the whole code,
handle any struct that has that function.

```cpp
struct Topology {
    std::vector<double>    charges, masses;
    std::vector<int>       atom_types;
    std::vector<Bond>      bonds;
    std::vector<BondType>  bond_types;
    // ...
    bool operator==(const Topology&) const = default;

    template <class F> void visit_members(F&& f) {         // THE list of members
        f(charges); f(masses); f(atom_types); f(bonds); f(bond_types);
    }
};

class Packer {                                             // written once
public:
    template <class T> requires std::is_trivially_copyable_v<T>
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
    void operator()(const std::vector<std::string>& v) {
        (*this)(static_cast<std::uint64_t>(v.size()));
        for (const auto& s : v) (*this)(s);
    }
    template <class T> requires requires(T& t, Packer& p) { t.visit_members(p); }
    void operator()(T& nested) { nested.visit_members(*this); }   // structs inside structs

    std::vector<std::byte> bytes;
private:
    void append(const void* p, std::size_t n) {
        const auto* b = static_cast<const std::byte*>(p);
        bytes.insert(bytes.end(), b, b + n);
    }
};
// class Unpacker: the mirror image (resize, then copy out of the bytes).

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

The guard against a forgotten member is a test. C++20 can generate
`operator==` that compares every member, so a round trip through the packer
must give back an equal object:

```cpp
TEST(Topology, BroadcastRoundTrip) {
    Topology t = make_test_topology();      // fills EVERY member with non-default data
    Packer p;  t.visit_members(p);
    Topology back;  Unpacker u(p.bytes);  back.visit_members(u);
    EXPECT_EQ(back, t);                     // fails if visit_members misses a member
}
```

**Benefits**
- Each member is listed once. Packing and unpacking can't disagree, because
  both run the same list.
- Two MPI calls broadcast any object, nested structs included.
- The same `visit_members` list can drive other jobs: checkpoint files, a
  checksum to verify that all ranks hold the same topology, a debug printout.
- Small: the packer and unpacker are about 100 lines, written once.

**Limitations**
- Adding a member still requires adding it to `visit_members`. The round-trip
  test catches a miss only if `make_test_topology()` gives the new member a
  non-default value, so that helper must be kept up to date too.
- Raw bytes assume every rank uses the same binary format (same endianness,
  same compiler layout). That holds on any cluster we run on, but it would not
  hold for files read on another machine. Checkpoint files would need a
  portable format on top.

### Option C: a serialization library (for example cereal)

Libraries such as [cereal](https://uscilab.github.io/cereal/) (header-only,
BSD license) provide the packer and unpacker of option B, for all standard
containers, maps, strings, smart pointers and nested types.

```cpp
struct Topology {
    std::vector<double> charges;
    std::vector<Bond>   bonds;
    template <class Archive> void serialize(Archive& ar) { ar(charges, bonds); }
};
```

**Benefits**
- The same one-list design as option B, with everything already written and
  tested, including portable archive formats for files.

**Limitations**
- A dependency for something option B does in about 100 lines.
- The library's format is its own; a C or Fortran code can't read it.

### Option D: one `MPI_Bcast` per member

```cpp
bcast_vector(top.charges, comm);   // size first, then data
bcast_vector(top.bonds, comm);
// ... one line per member
```

**Benefits**
- The simplest possible code; the cost is irrelevant at setup.

**Limitations**
- Same weakness as option A: the list of members lives apart from the struct,
  and a forgotten member is silently not sent.

### Suggested choice: option B, the one-list visitor with an in-house packer

**Why:** it keeps what was good about the old packed arrays, a couple of MPI
calls for a whole object, without making the data itself flat. The struct
stays readable (section 2), the members are listed once, and a defaulted
`operator==` plus one round-trip test per struct turns "forgot to broadcast a
new member" into a failing test instead of a silent bug. If we later need
portable checkpoint files, option C can replace the packer behind the same
`visit_members` lists.

## 4. Private members and accessors, or public data?

**The decision:** do the data structures keep their members private, with a
`get_...()` and `set_...()` function for each, or are they plain structs with
public members?

```mermaid
flowchart TB
    Q{"Does the type have an invariant?<br/>(a rule its members must obey<br/>together, at all times)"}
    Q -->|"no: members can vary<br/>independently"| S["struct with public members<br/>Topology, BondType,<br/>SimulationSettings"]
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
- A later rule (a range check, a log message) can be added in the setter
  without changing callers.
- A breakpoint in the setter shows every change to that member.

**Limitations**
- Four functions to say "two numbers". For passive data the getter and setter
  give exactly the access a public member gives, with more code to read.
- Structured bindings (`auto [k, r0] = type;`), aggregate initialization
  (`BondType{300.0, 1.09}`) and a defaulted `operator==` stop working or need
  extra code.
- The visitor of section 3 needs access to the members anyway.

### Option B: public data for passive structs; private members only where there is an invariant

```cpp
struct BondType { double k = 0.0, r0 = 0.0; };    // passive data: public

class NeighborList {                               // has an invariant: private
public:
    // Rebuilds the list for these positions; afterwards pairs() is valid
    // until any atom has moved more than half the skin distance.
    void build(const Coordinates& r, const Box& box);
    bool needs_rebuild(const Coordinates& r) const;
    std::span<const std::pair<int, int>> pairs() const { return pairs_; }
private:
    std::vector<std::pair<int, int>> pairs_;
    Coordinates positions_at_build_;               // must match pairs_: the invariant
    double skin_ = 2.0;                            // Å
};
```

**Benefits**
- Passive data reads as what it is. Aggregate initialization, structured
  bindings, defaulted comparison and the section-3 visitor work directly.
- A class with private members now signals "there is a rule here", which tells
  the reader where to be careful.
- This is the current mainstream advice. The C++ Core Guidelines say: use
  `class` if the class has an invariant and `struct` if the members can vary
  independently (rule C.2), and avoid trivial getters and setters (rule C.131).

**Limitations**
- If a rule appears later for a public member, its callers must change. In
  practice the compiler finds every caller, and a refactoring tool does it in
  minutes.
- Anyone can write any member of a public struct. Read-only access has to come
  from `const` references in function signatures.

### Suggested choice: option B

**Why:** most of our data (topology, parameters, settings, per-term records)
is passive: its members can change independently, and there is no rule to
protect. Wrapping it in getters and setters adds code and blocks the C++
features that the other sections rely on (aggregates, structured bindings,
defaulted `operator==`, the member visitor). The objects that do have rules
(neighbor lists, cell grids, PME grids, the state of a QM region) get private
members and functions that keep the rule. That makes "private" informative
again. Read-only access everywhere else comes from passing `const Topology&`.

## What else it affects

- [Page 1, topology, replicas and sampling](01-topology-replicas-sampling.md):
  how replicas share the topology and own their coordinates builds on the
  structures here.
- [Page 2, plugin interface](02-plugin-interface.md): coordinates and forces
  cross the plugin boundary as one pointer and one count with the interleaved
  layout.
- [Page 3, neighbor lists](03-neighbor-lists.md): the `NeighborList` class with
  an invariant is the example of section 4.
- [Page 5, MPI rank groups](05-mpi-rank-groups.md): the broadcast of section 3
  runs on whichever communicator a rank group uses.
- [Page 9, precision and determinism](09-precision-and-determinism.md) and
  [page 10, GPU portability](10-gpu-portability.md): the GPU side chooses its
  own buffer layout and converts at upload and download.
