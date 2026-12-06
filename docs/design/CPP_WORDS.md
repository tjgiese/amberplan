# C++ words used in the design pages

> **Reference page (2026-12-05).** Each design page lists the C++ words it
> uses and links the first use of each word to its entry here. Each entry
> says what the word means, what it is for, and the closest thing in Fortran,
> sander or pmemd. The code samples are simplified; the design pages hold the
> real declarations.

[alignas](#alignas) ·
[Base class](#base-class) ·
[const](#const) ·
[Container](#container) ·
[Handle](#handle) ·
[Invariant](#invariant) ·
[Move-only type](#move-only-type) ·
[Owning pointer](#owning-pointer) ·
[Polymorphic](#polymorphic) ·
[RAII](#raii) ·
[Raw pointer](#raw-pointer) ·
[Reference](#reference) ·
[Serialization](#serialization) ·
[Span](#span) ·
[Struct and class](#struct-and-class) ·
[Template](#template) ·
[Trivially copyable](#trivially-copyable) ·
[View](#view) ·
[Virtual call](#virtual-call) ·
[Virtual function](#virtual-function)

## alignas

Tells the compiler to place every object of a type at an address that is a
multiple of the given number of bytes. `alignas(32)` on a 32-byte record
puts each record at the start of a 32-byte block, so one aligned 256-bit
vector load reads it, and no record straddles two 64-byte cache lines
(`PackedAtom`, [page 2, section 2](02-data-structures.md#2-coordinates-velocities-and-forces)).
`static_assert(sizeof(PackedAtom) == 32)` makes the build fail if the record
ever grows. Fortran has no portable equivalent; compilers offer directives
such as `!DIR$ ATTRIBUTES ALIGN`.

```cpp
struct alignas(32) PackedAtom { double x, y, z, q; };   // starts on a 32-byte boundary
static_assert(sizeof(PackedAtom) == 32);
std::vector<PackedAtom> atoms(n);                        // every element aligned (C++17 and later)
```

## Base class

A list of functions that several kinds of objects promise to supply, without
saying how. Each kind is a **derived class** that supplies its own versions.
`ForceProvider` ([page 2](02-data-structures.md)) is a base class: it says
that every force provider has a `setup` and an `evaluate` function. The MM
kernels, a QM plugin and an ML plugin are three derived classes of it.

```cpp
struct ForceProvider {                                    // the base class
    virtual ~ForceProvider() = default;
    virtual void evaluate(const State&, Evaluation&) = 0; // simplified
};

struct DftbPlugin : ForceProvider {                       // a derived class
    void evaluate(const State&, Evaluation&) override;    // its own version
};
```

**What it is for:** code that uses force providers is written once, against
the base class, and works with every kind, including kinds added later.

**Closest in Fortran:** an abstract type with deferred procedures, extended
by other types (Fortran 2003). Amber's Fortran does not use this feature.

See also [virtual function](#virtual-function), [virtual call](#virtual-call)
and [polymorphic](#polymorphic).

## const

`const` marks data as read-only through that name. A function that receives a
`const Topology&` cannot change the topology: the compiler refuses code that
tries. `std::shared_ptr<const Topology>` is a pointer to a topology that
nobody holding the pointer may change.

**What it is for:** data shared by many systems, or by every rank, cannot be
changed by accident.

**Closest in Fortran:** `intent(in)` on an argument.

## Container

An object that holds and owns a list of elements. `std::vector<T>` holds a
list whose length is set at run time, and frees its memory itself.
`std::array<T, N>` holds exactly N elements. In both, the elements are
contiguous in memory.

**What it is for:** memory is allocated and freed with the object, never by
hand.

**Closest in Fortran:** `std::vector` is like an `allocatable` array;
`std::array` is like an array of constant size.

## Handle

A reference to something the program uses that is not plain data: an MPI
communicator, a GPU buffer, an open file, a loaded plugin. A handle means
something only on the rank that created it.

**What it is for:** it lets the program use a resource that the operating
system, MPI or a GPU driver manages. It is never sent to another rank; each
rank creates its own.

**Closest in sander:** an MPI communicator (an integer) and a Fortran unit
number are handles.

## Invariant

A rule that several members of an object must obey together at all times. For
example, a neighbor list must match the coordinates it was built from. A type
with an invariant keeps its members private and changes them only through its
own functions, which keep the rule.

**What it is for:** it tells the reader where to be careful, and lets the
compiler stop code that would break the rule.
[Page 2](02-data-structures.md), section 14, uses it to decide which types
hide their members.

**Closest in Fortran:** `private` components of a derived type, changed only
by the module's own procedures.

## Move-only type

A type whose objects can be handed on (**moved**) but not copied. Moving
gives the resource to the new object and leaves the old one empty. The
`Communicator` of [page 3](03-parallelization.md) is move-only: a copy would
give two objects that both believe they must free the same MPI communicator.

```cpp
Communicator(const Communicator&) = delete;               // no copies: a compile error
Communicator(Communicator&& o) noexcept                   // a move: o is left empty
    : comm_(std::exchange(o.comm_, MPI_COMM_NULL)) {}
```

`std::unique_ptr` (an [owning pointer](#owning-pointer)) is move-only for
the same reason.

**What it is for:** a resource has exactly one owner at any time, and the
compiler checks it.

**Closest in Fortran:** `call move_alloc(from, to)`, which hands an
allocatable array to another variable and leaves `from` unallocated. An MPI
communicator in sander is an integer that any code can copy; freeing it once
is left to the programmer.

## Owning pointer

A pointer that frees the object it points to automatically when the object is
no longer needed. There are two kinds:
- `std::unique_ptr<T>` has exactly one owner, and the object is freed with
  that owner.
- `std::shared_ptr<T>` can have several owners, and the object is freed when
  the last one goes away. `std::shared_ptr<const Topology>` therefore means
  "shared by every system that uses it, and read-only to all of them".

**What it is for:** memory is never freed twice or forgotten, and the code
has no deallocation calls. Owning pointers are also called smart pointers.

**Closest in Fortran:** a `std::unique_ptr` is like an `allocatable`
component, freed with the object that holds it. Fortran has nothing like a
`std::shared_ptr`; in sander, module arrays allocated once and never freed
play that role.

## Polymorphic

An object used through its [base class](#base-class), whose actual kind is
known only at run time. A list of them, such as a Hamiltonian's parameter
builders (`std::vector<std::unique_ptr<ParameterBuilder>>`), can hold a
QM-region parameter builder next to a REST2 parameter builder.

**What it is for:** one list, one loop, many kinds. Sending such an object to
another rank needs a tag that says which kind it is
([page 2](02-data-structures.md), section 12).

**Closest in Fortran:** a `class(base_type)` variable (Fortran 2003).

## RAII

"Resource acquisition is initialization": an object takes a resource when it
is created and gives it back in its destructor, when the object goes away, at
the end of its scope or when its owner is freed. A `std::vector` frees its
memory this way, a file object closes its file, and the `Communicator` of
[page 3](03-parallelization.md) calls `MPI_Comm_free`.

**What it is for:** the release is never forgotten, also when a function
returns early or stops with an error.

**Closest in Fortran:** an `allocatable` local array, deallocated
automatically when the routine returns; for derived types, a final procedure
(Fortran 2003).

## Raw pointer

A raw pointer (`double*`) holds the address of an object and nothing else. It
does not say who frees the memory, or how many elements follow.

**What it is for:** C needs it. The design uses raw pointers only at the MPI
calls and the plugin interface, and as short-lived local [views](#view)
inside a kernel.

**Closest in Fortran:** a `pointer` variable, or `c_loc(x)` when passing an
array to C.

## Reference

`T&` is a reference: another name for an existing object. A function that
takes `const Topology& top` receives the caller's topology itself, not a
copy; inside the function, `top` is just a local name for it.

**What it is for:** passing large objects without copying them.

**Closest in Fortran:** Fortran passes arguments this way by default.

## Serialization

Turning an object into a flat sequence of bytes, to send it with MPI or write
it to a file, and turning the bytes back into the object. Also called packing
and unpacking.

**What it is for:** an object made of vectors and pointers is scattered over
memory; MPI and files need one contiguous block.

**Closest in sander and pmemd:** the broadcast routines that send the input
data array by array. Every new variable must be added to them by hand.
[Page 2](02-data-structures.md), section 12, decides how the new code does
it.

## Span

`std::span<T>` is the simplest [view](#view): the address of the first
element of a contiguous array, plus the number of elements.

```cpp
void bond_kernel(std::span<const Bond> bonds, std::span<const double> xyz,
                 std::span<double> force);              // works on any contiguous array
```

**What it is for:** a kernel takes spans and does not care which
[container](#container) holds the data, and its inner loop sees a plain
contiguous array.

**Closest in Fortran:** an assumed-shape dummy argument,
`real(8), intent(in) :: x(:)`: the routine sees the caller's memory, with its
length, and copies nothing.

## Struct and class

A `struct` is a set of named members, like a Fortran derived type. A `class`
is the same thing with its members private by default. Both can have
functions attached (member functions).

**What it is for:** the design writes `struct` for passive data whose members
can take any values, and `class` for types with an [invariant](#invariant)
([page 2](02-data-structures.md), section 14).

**Closest in Fortran:** `type :: ... end type`, with type-bound procedures as
the member functions.

## Template

A function or struct written once with a type left open, for example
`template <class T> void pack(const T& x)`. The compiler writes a separate
version for each type it is used with.

**What it is for:** one routine for many types, with no run-time cost.
[Page 2](02-data-structures.md), section 12, uses templates so that one
packing routine handles every struct.

**Closest in Fortran:** a generic interface, except that in Fortran every
version is written out by hand.

## Trivially copyable

A struct that contains only numbers (no vectors or pointers inside), so its
bytes can be copied as they are.

**What it is for:** a vector of such structs can be sent with one MPI call,
or copied to a GPU, without [serialization](#serialization).

**Closest in Fortran:** a derived type of plain numbers declared `bind(c)`.

## View

Something that reads (or writes) data stored elsewhere, without copying it and
without owning it: when the view goes away, the data stays. A [span](#span)
is the simplest view; a [raw pointer](#raw-pointer) used only to read an
array inside a loop is another.

**What it is for:** a kernel does not depend on who owns the data.

**Closest in Fortran:** passing an array, or an array section, to a
subroutine.

Note: the **parameter view** of PITI ([page 2](02-data-structures.md),
section 8) is not a view in this sense. It is a small table that each state
owns, recomputed when λ changes; the kernels read it through spans.

## Virtual call

A call through a [base class](#base-class), for example `p.evaluate(...)`
where `p` is a `ForceProvider&`. At run time the program finds out which
derived class `p` really is and runs that class's version.

**What it is for:** the calling code never changes when a new kind is added.
In sander the same choice is made with flags tested inside `force()` (is
QM/MM on?), and adding a method means adding another test there.

**Cost:** one indirect jump, a few nanoseconds. The design uses virtual calls
once per force provider per step, never inside a loop over atoms or pairs.

**Closest in Fortran:** calling a type-bound procedure on a `class(...)`
variable (Fortran 2003).

## Virtual function

A function marked `virtual` in a [base class](#base-class). Each derived class
can supply its own version, marked `override`. Writing `= 0` after it means
the base class has no version, so every derived class must supply one.

`virtual ~ForceProvider() = default;` declares the destructor, the cleanup
function run when an object is freed. Making it virtual ensures that freeing
an object through its base class runs the derived class's cleanup.

**What it is for:** it marks which functions each kind supplies.

**Closest in Fortran:** a deferred type-bound procedure (Fortran 2003).
