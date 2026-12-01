# 2. Plugin interface: lifecycle, fragments, capabilities

Survey questions: **Q18** (capability query). Related: **Q26** (energy-only
and per-region energies, on [page 1](01-topology-replicas-sampling.md)).
Decided: **Q29** (containers across the plugin boundary, 2026-12-01).

## The concern, in the operator's words

How the engine and a plugin should exchange data, and why plugins exist at
all:

> Should the functions accept C++ containers, like `std::vector`, or, if the
> function doesn't create or destroy memory, write the function with C-style
> arguments (integer array size and raw pointer to the data)? How do
> "plug-ins" work? For example, we might want to write some GPL QM software
> that can be distributed separately and "inserted" into the proprietary
> package.

> Does the plugin need to be compiled using shared data structures, then? I
> want the plugins to be GPL or any license, but the main program is
> proprietary.

The Gemini session summary turned this into a rule ("Never expose C++
standard library containers (`std::vector`, `std::string`), exceptions,
templates, or vtables across shared-library plugin boundaries"). On
2026-12-01 the operator questioned that rule:

> Perhaps that guideline was premature or misinterpreted. Should the
> interfaces avoid the standard library containers? Or no? What is the best
> way to write the interface? The containers allow for better memory
> management and nested lists, and I think it would adhere more closely to the
> nonbond list interface that LAMMPS uses.

The answer is now decided: see [How data crosses the
boundary](#how-data-crosses-the-boundary-decided) below.

## The problem in plain words

A **plugin** is a separately compiled shared library (`libqm.so`,
`libmace.so`) that the engine loads while it runs. It computes energies and
forces for some atoms: a QM code for the active site, an ML potential for a
ligand. The engine and the plugin may be built by different people, with
different compilers, under different licences. They can only talk through a
plain C interface: functions, C structs, numbers and raw pointers. That is the
**ABI** (application binary interface): what the two compiled pieces agree on
at the level of bytes.

Three things have to be settled for that interface.

- **Lifecycle.** In what order the engine calls the plugin: load the library,
  create an instance, tell it which atoms it owns, evaluate every step,
  destroy it at the end.
- **Fragments.** One plugin may serve several groups of atoms. A QM code may
  treat two separate active sites; an ML model may cover a hundred small
  molecules. Each such group is a **fragment**. Loading the model once and
  registering many fragments avoids loading a 500 MB ML model a hundred times.
- **Capabilities.** Not every plugin can do everything. Some cannot compute
  the **virial** (the tensor a virial-based barostat needs for pressure
  control); some cannot handle a periodic box; some can evaluate many
  fragments in one batched call. If the engine assumes everything works, a
  missing feature shows up as a wrong number in the middle of a run. If the
  plugin reports what it supports right after loading, the engine can refuse
  an impossible setup at the start, with a clear message.

Q18 asks how that report is shaped. The lifecycle and fragments are described
here because the report only makes sense inside them.

A proposal from another AI model (Gemini), supplied by the operator, covers
all three: a handshake after loading that reports capability flags (virial,
per-fragment energies, periodic cells, batching, neighbor-list needs); one
plugin instance holding the heavy model state, with an `init_fragment` call per
fragment returning an integer `frag_id`; and the engine, not the plugin,
turning atom selections such as `"@1-20,:3"` (Amber mask syntax) into index
arrays. Its code sketch is kept in
[examples/gemini-abi-sketch.md](../examples/gemini-abi-sketch.md) as ideas,
not as a template.

## The picture: one plugin from load to unload

```mermaid
flowchart TB
    IN["Input file<br/>plugin block,<br/>fragments, masks"] --> PARSE
    subgraph HOST["Engine"]
        PARSE["Resolve masks<br/>to atom indices"]
        CHECK["Check version<br/>and capabilities<br/>against the run"]
        STEP["MD step loop"]
        SOA[("SoA arrays<br/>x, y, z, fx, fy, fz")]
    end
    subgraph PLUG["Plugin library (C interface)"]
        CREATE["create:<br/>load model once"]
        CAPS["report<br/>capabilities"]
        FRAG["init_fragment<br/>once per fragment"]
        EVAL["eval:<br/>all fragments"]
        DESTROY["destroy"]
    end
    PARSE --> CREATE --> CAPS --> CHECK
    CHECK -->|"index arrays,<br/>options"| FRAG
    FRAG --> STEP
    STEP -->|"pointers into SoA,<br/>box, weights"| EVAL
    EVAL -->|"forces +=,<br/>energies"| SOA
    STEP -->|"end of run"| DESTROY
```

The engine owns the coordinate and force arrays. The plugin owns its model and
its per-fragment bookkeeping. Every arrow that crosses into the plugin box is a
C function call with raw pointers and counts.

## What the Gemini sketch shows, and what it leaves out

The sketch shows the create / `init_fragment` / `eval` / destroy lifecycle,
index arrays resolved by the engine, key/value text options that each plugin
parses itself, forces accumulated (`+=`) into the engine's arrays, and
optional functions found by symbol lookup.

Compared with the architecture record it leaves out:

- device (GPU) pointers and the CUDA/HIP stream the plugin should run on;
- a capability query (this page's question);
- an error-message query (C++ exceptions cannot cross a C interface, so
  errors must be codes plus a way to fetch the text);
- units stated in the header;
- precision: everything is `double`;
- atom indices as 32-bit `int`, which caps system size at about 2 billion
  atoms;
- weights that change during a run: the sketch fixes each fragment's `weight`
  at registration, but a λ-weight changes every step (see
  [page 1](01-topology-replicas-sampling.md));
- energy-only evaluation and per-region energies in one call (Q26);
- several replicas' coordinates in one call (Q24);
- thread safety, and the virial convention under periodic boundaries.

A second sketch adds a capability struct with a bitmask (`EXT_CAP_VIRIAL`,
`EXT_CAP_NEIGHBOR_LIST`, `EXT_CAP_MPI`, `EXT_CAP_MULTI_FRAG`); its MPI part is
on [page 5](05-mpi-rank-groups.md).

## How data crosses the boundary (decided)

**Decided (operator, 2026-12-01; [ARCHITECTURE.md §8](../ARCHITECTURE.md#8-plugin-architecture-and-the-licensing-boundary)).**
Both sides keep their data in C++ containers. Only the thin layer where the
two compiled pieces meet is plain C. A small header-only C++ wrapper, shipped
with the interface and compiled into every plugin, turns the C views back into
containers and spans, so a plugin author writes ordinary C++ and never
handles the raw pointers.

```mermaid
flowchart LR
    subgraph host["Engine (proprietary build)"]
        HV["std::vector x, y, z, f<br/>neighbor list (offsets + indices)"]
    end
    subgraph abi["C interface: amber_plugin.h"]
        C["pointer + count<br/>offsets + indices<br/>error codes"]
    end
    subgraph plug["Plugin (any compiler, any licence)"]
        W["amber_plugin.hpp<br/>header-only wrapper:<br/>std::span, std::vector"] --> K["plugin's own C++<br/>(torch, Fortran QM ...)"]
    end
    HV -->|".data(), .size()"| C --> W
```

### Why a `std::vector` cannot simply be passed across

- **Its layout belongs to the compiler that built it.** A `std::vector` or
  `std::string` is laid out by the standard library it was compiled with
  (GCC's libstdc++ or LLVM's libc++, their versions, debug settings, GCC's
  old and new string ABI). If the engine and a plugin were built differently,
  each reads the other's object as garbage, and nothing reports an error.
  This is the normal case for the ML plugins on [page 6](06-ml-library-versions.md),
  each built against its own pinned library stack. (Unverified example:
  older PyTorch wheels were built with GCC's old string ABI,
  `_GLIBCXX_USE_CXX11_ABI=0`.)
- **Memory could be freed by the wrong side.** If a plugin resized a vector
  the engine created, the plugin's allocator would free the engine's memory.
  That works only while both share one C++ runtime.
- **The licence boundary needs a small, self-contained header.** A GPL plugin
  compiles against `amber_plugin.h` and nothing else from the engine.
- **Other languages.** A C interface can also be implemented in Fortran or
  reached from Python (`ctypes`); a C++ one cannot.

### Why not a C++ interface with a compatible-compiler rule?

A natural alternative is a C++ interface that passes `std::vector`, `std::string`
and engine classes directly, and simply requires every plugin to be built
with the same or a compatible compiler. This is roughly how LAMMPS's own
plugins work (unverified, from memory). Requiring a compatible compiler is a
reasonable rule, and on Linux, where GCC and Clang share the libstdc++
standard library and libstdc++ stays backward compatible, it is mostly enough
for plugins whose source you compile yourself. The C interface is still the
better choice, for four reasons that a compiler rule does not cover:

1. **Prebuilt libraries inside a plugin.** A plugin is often a thin layer
   around a library that arrives already compiled: libtorch for an ML model,
   a vendor's QM library. The plugin must match that library's
   standard-library settings to talk to it, and the engine's settings to talk
   to the engine. If the two differ (for example GCC's old and new
   `std::string` layout, chosen by `_GLIBCXX_USE_CXX11_ABI`; older PyTorch
   wheels used the old one, unverified), no build of the plugin satisfies
   both. With a C interface the plugin matches only its library; the engine
   sees plain C.
2. **Build settings change container layouts.** Debug or checked builds of
   the standard library (`_GLIBCXX_DEBUG`, sanitizer builds) lay out
   `std::vector` differently. A plugin built that way and loaded into a
   release engine reads garbage, with no error message. A C struct of
   pointers and counts has one layout in every build.
3. **Engine versions.** If engine classes cross the interface, adding one
   member to one of them changes its layout, and every plugin must be rebuilt
   for every engine version, including plugins whose authors have moved on.
   A versioned C struct can grow (new fields at the end, a size or version
   field at the front) without breaking plugins that are already built. This,
   more than the compiler, is what a C++ interface ties a plugin to.
4. **Other languages and platforms.** A Fortran QM code, or a Python model
   reached through `ctypes`, can implement a C interface but not a C++ one.
   macOS uses libc++ by default rather than libstdc++, so "compatible
   compiler" means different things on different platforms.

What the C interface costs, by comparison, is small and paid once: the
header-only wrapper below, which gives plugin authors the same containers and
spans on their side that the engine has on its side.

### The rules

1. **Plain C at the boundary.** Functions, C structs, fixed-width integers,
   `double`/`float`, and pointer-plus-count pairs. No standard-library types,
   exceptions, templates or virtual functions cross it.
2. **Containers on both sides.** The engine owns `std::vector`s and passes
   `.data()` and `.size()`. The plugin wrapper turns them back into
   `std::span`s (no copy) or `std::vector`s (a copy it owns).
3. **Nested lists as offsets plus indices** (compressed sparse row, CSR):
   `offsets[i]` to `offsets[i+1]` is atom `i`'s part of one flat `index`
   array. A LAMMPS neighbor list (`numneigh[i]` neighbors starting at
   `firstneigh[i]`) holds the same information, so plugins written for that
   layout map onto it directly (LAMMPS details from memory, unverified; see
   [page 3](03-neighbor-lists.md)). CSR is also the layout a GPU kernel wants.
4. **Explicit ownership: whoever allocates, frees.** Inputs are read-only
   views, valid only during the call; a plugin that needs them later copies
   them (as `init_fragment` copies its atom indices). Outputs go into buffers
   the engine owns. A result whose size only the plugin knows is returned in
   a plugin-owned buffer together with a matching `release` call.
5. **Errors as return codes**, plus a call that returns the last error's text.
   The wrapper converts exceptions to codes inside the plugin, and the engine
   converts codes back to exceptions on its side.
6. **One interface version**, checked at load; the wrapper header carries the
   same version.

The code below is illustration, simplified to show the idea. It is not
proposed code.

```c
/* amber_plugin.h: the only file both sides compile against. Plain C. */
typedef struct { int64_t n; const double* data; } amb_in_f64;   /* read-only view   */
typedef struct { int64_t n; double*       data; } amb_out_f64;  /* engine-owned out */
typedef struct {                       /* nested list: offsets + indices (CSR)   */
    int64_t        n_rows;             /* atoms that own a list                  */
    const int64_t* offsets;            /* n_rows + 1 entries                     */
    const int64_t* index;              /* offsets[n_rows] entries, 0-based       */
} amb_csr;

int         amb_eval(void* handle, amb_in_f64 x, amb_in_f64 y, amb_in_f64 z,
                     const amb_csr* neighbors, double* energy,
                     amb_out_f64 fx, amb_out_f64 fy, amb_out_f64 fz); /* 0 = ok */
const char* amb_last_error(void* handle);
```

```cpp
// Engine side: owns everything in containers, hands out views for one call.
struct CsrList { std::vector<std::int64_t> offsets, index; };

amb_in_f64  in (const std::vector<double>& a) { return {std::int64_t(a.size()), a.data()}; }
amb_out_f64 out(std::vector<double>& a)       { return {std::int64_t(a.size()), a.data()}; }

amb_csr nb{ std::int64_t(nl.offsets.size()) - 1, nl.offsets.data(), nl.index.data() };
if (plugin.eval(h, in(s.x), in(s.y), in(s.z), &nb, &energy,
                out(s.fx), out(s.fy), out(s.fz)) != 0)
    throw PluginError(plugin.last_error(h));      // codes become exceptions here
```

```cpp
// Plugin side. amber_plugin.hpp is header-only and compiled INTO the plugin,
// so it always matches the plugin's own compiler.
namespace amb {
inline std::span<const double> view(amb_in_f64 v) { return {v.data, std::size_t(v.n)}; }
inline std::span<const std::int64_t> row(const amb_csr& c, std::int64_t i) {
    return {c.index + c.offsets[i], std::size_t(c.offsets[i + 1] - c.offsets[i])};
}
}

extern "C" int amb_eval(void* h, amb_in_f64 x, amb_in_f64 y, amb_in_f64 z,
                        const amb_csr* nb, double* energy,
                        amb_out_f64 fx, amb_out_f64 fy, amb_out_f64 fz) {
    try {
        auto& model = *static_cast<MyModel*>(h);          // the plugin's own C++ state
        for (std::int64_t i = 0; i < nb->n_rows; ++i)
            for (std::int64_t j : amb::row(*nb, i)) model.add_pair(i, j);
        *energy += model.run(amb::view(x), amb::view(y), amb::view(z),
                             fx.data, fy.data, fz.data);  // forces accumulated (+=)
        return 0;
    } catch (const std::exception& e) {
        return model_fail(h, e.what());                   // stored for amb_last_error
    }
}
```

**Benefits**

- Memory safety where the code lives: every object on both sides is owned by
  a container; the raw pointers exist only for the duration of one call.
- Nested lists, including LAMMPS-style neighbor lists, cross without copies.
- A plugin built with any compiler, any pinned library stack or any licence
  still loads.
- Plugin authors write ordinary C++ against the wrapper.

**Limitations**

- The wrapper header is extra code to write once and to version with the
  interface.
- Every new kind of data needs a C view type (a flat array, a CSR list, a
  string as pointer plus length).
- The ownership rules (views valid only during the call, `release` for
  plugin-owned results) must be documented and tested; the compiler does not
  check them.

## The lifecycle, as the engine would drive it

The code on this page is illustration, simplified to show one idea each. It
is not proposed code. Engine-side objects own their data in C++ containers;
raw pointers appear only in the calls into the plugin.

```cpp
// Engine side. LoadedPlugin wraps the C function pointers and the opaque handle.
LoadedPlugin plugin = LoadedPlugin::open("libqm.so");   // dlopen + dlsym
plugin.create(config);                       // model loaded once, inside the plugin
PluginCaps caps = plugin.capabilities();     // the Q18 question: how this is read

if (run.needs_virial() && !caps.virial)
    throw SetupError("plugin 'qm' has no virial; use a Monte Carlo barostat");

for (const FragmentSpec& f : input.fragments("qm")) {
    std::vector<std::int64_t> idx = topology.select(f.mask);   // engine resolves "@1-20,:3"
    int id = plugin.init_fragment(f.label.c_str(), idx.size(), idx.data(),
                                  f.options);                 // plugin copies idx
    region_of[id] = f.region;
}

for (int step = 0; step < nsteps; ++step) {
    plugin.eval(state.x.size(), state.x.data(), state.y.data(), state.z.data(),
                state.box.data(), weights.data(),            // weights passed per call
                &energy, state.fx.data(), state.fy.data(), state.fz.data());
}
plugin.destroy();                            // also run by LoadedPlugin's destructor
```

## The options for the capability report

### Q18-A: one versioned struct, filled once at load

The plugin fills a C struct. Its first field is the struct's own size, so a
newer engine can tell which fields an older plugin knows about, and fields can
be added later without breaking old plugins.

```c
/* In the shared C header. */
typedef struct {
    uint32_t struct_size;        /* sizeof as the plugin was compiled */
    uint32_t abi_version;
    uint32_t has_virial;         /* 0 or 1 */
    uint32_t has_periodic;
    uint32_t has_energy_only;    /* Q26 */
    uint32_t has_region_energies;/* Q26 */
    uint32_t max_batch_fragments;/* 1 = no batching */
    uint32_t needs_neighbor_list;/* page 3 */
    double   neighbor_cutoff_A;  /* Angstrom */
} ext_caps_t;

int ext_get_caps(void* handle, ext_caps_t* out);
```

```cpp
// Engine side: copy into an engine-owned struct, then check.
ext_caps_t raw{}; raw.struct_size = sizeof raw;
plugin.get_caps(plugin.handle(), &raw);
PluginCaps caps = PluginCaps::from(raw);   // fields beyond raw.struct_size stay "no"
```

**Benefits**

- Every capability has a fixed name and type; the compiler catches typos on
  both sides.
- Cheap and simple to check: read once at load.
- The list of capabilities is documented in one place, the header.

**Limitations**

- Every new capability needs a header change and a new interface version.
- A plugin that wants to report something the struct has no field for (a
  method-specific limit, say) cannot.
- The `struct_size` rule must be followed exactly by every plugin author, or
  older and newer builds misread each other.

### Q18-B: a query function by name

The engine asks for each capability by a text key; the plugin answers with a
text value, or "unknown".

```c
/* Returns 0 and fills value if known; 1 if the key is unknown. */
int ext_query(void* handle, const char* key, char* value, size_t value_len);
```

```cpp
// Engine side: keys and answers live in std::string.
std::string ask(const LoadedPlugin& p, const std::string& key) {
    std::array<char, 256> buf{};
    if (p.query(p.handle(), key.c_str(), buf.data(), buf.size()) != 0) return "";
    return std::string(buf.data());
}

bool virial         = ask(plugin, "virial") == "yes";
std::string rcut    = ask(plugin, "neighbor.cutoff_A");  // text: engine must parse it
std::string fmt     = ask(plugin, "neighbor.format");    // free-form, any new key works
double cutoff_A     = rcut.empty() ? 0.0 : std::stod(rcut);
```

**Benefits**

- New capabilities need no header change: a new key is enough.
- A plugin can report method-specific facts (largest basis set, supported
  elements) the engine did not foresee.
- Old plugins simply answer "unknown" to new keys.

**Limitations**

- Spelling and value formats are checked only at run time; a typo in a key
  silently reads as "unknown".
- The engine must parse text answers (numbers, yes/no), each with its own
  error handling.
- Without discipline, keys multiply and differ between plugins; a registry of
  keys is still needed.

### Q18-C: a fixed struct for the core, a query by name for extensions

The capabilities every run depends on (virial, periodic box, energy-only,
per-region energies, batching, neighbor list) go in the struct of Q18-A.
Anything else goes through the query of Q18-B.

```cpp
PluginCaps caps = PluginCaps::from(read_caps_struct(plugin));  // checked strictly
if (run.uses_constant_pressure() && !caps.virial && !run.uses_mc_barostat())
    throw SetupError("plugin 'qm' cannot run with a virial-based barostat");

// Extensions: optional, plugin-specific, used only by code that knows the key.
std::string max_l = ask(plugin, "qm.max_angular_momentum");
if (!max_l.empty() && basis.max_l() > std::stoi(max_l))
    throw SetupError("basis set exceeds what plugin 'qm' supports");
```

**Benefits**: the checks every run relies on are strict and typed; growth at
the edges needs no interface change.

**Limitations**: two mechanisms to document and test; someone has to decide,
for each new capability, whether it belongs in the struct (and a version bump)
or in the query.

## What a missing capability means

Whatever shape is chosen, the engine needs a rule for each missing
capability. A fallback is only safe where one is defined. A plugin with no
virial can still run at constant pressure under a Monte Carlo barostat (which
needs energies only), but not under a virial-based barostat; the engine
should refuse that run at setup rather than use a zero virial. The Gemini
proposal suggests the engine "skip or zero/handle virial accumulation"; a
silent zero would give a wrong pressure, so this is where the proposal needs
a stricter rule.

## What else it affects

- [Page 3](03-neighbor-lists.md), **Q20**: the neighbor list crosses the
  boundary as a C view (pairs or CSR) under the rules above.

- [Page 1](01-topology-replicas-sampling.md), **Q26**: energy-only and
  per-region energies are two of the capabilities this report would carry;
  Q26 decides whether they are required or optional.
- [Page 3](03-neighbor-lists.md), **Q20**: whether a plugin wants the engine's
  neighbor list is a capability.
- [Page 5](05-mpi-rank-groups.md), **Q27, Q28**: MPI support is a capability.
- [Page 6](06-ml-library-versions.md), **Q19**: a worker process would sit
  behind the same interface.
- **Q10** (licensing, needs legal advice): a self-contained C header makes
  separate builds possible; it does not by itself settle whether a GPL plugin
  and a proprietary engine form one combined work.
- **Q13**: masks like `"@1-20,:3"` resolved by the engine assume the input
  keeps Amber's selection language.

## The survey question

- **Q29** (decided 2026-12-01) Containers on both sides, plain C views at the
  boundary, a header-only C++ wrapper in each plugin.

- **Q18** How should a plugin report what it supports: one versioned
  structure filled once at load, a query by name, or a fixed structure for the
  core plus a query by name for extensions?
