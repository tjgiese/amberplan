# 4. Files, the existing tools, and Python

> **Incomplete: not ready for discussion.** This page is a draft placeholder
> (marked 2026-12-07). It keeps its material in one place until the page is
> rewritten in the current page form ([how the pages are written](HOW_TO_WRITE.md)).
> Its contents are unfinished and may disagree with pages 1–3.

> **Old page numbers.** This page has not yet been rewritten for the new
> page order ([page 1, the development order](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps)). Until 2026-12-05 it was page 3.
> Page numbers in its text are the old ones: old page 3 is now
> [page 4](04-files-input-python.md), old page 4 is
> [kept as a source](earlier/README.md), and old page 7 is now
> [page 9](09-qm-ml-regions.md). The links point to the right files.

> **Draft (2026-12-02), new page format.** The input format (systems,
> Hamiltonians, groups, tasks, the groupfile converter) moved to
> [old page 4](earlier/old-04-input-file-format.md).
> **Decided (operator, 2026-11-30):**
> - Read the existing parm7, rst7, NetCDF, DISANG and mdin files;
>   a new JSON format replaces mdin, with a converter from mdin. The reader
>   detects JSON or mdin, and stops with an error message when an mdin uses
>   unsupported options.
> - Keep tleap and parmchk2 unchanged initially; replace them
>   eventually.
> - Thin Python bindings for setup and analysis are required; a full
>   Python API is optional, not required. Embedding Python can be a pain, and
>   someone who doesn't use it shouldn't be forced to build it.

1. [How the readers fit the data structures](#1-how-the-readers-fit-the-data-structures)
2. [The Python bindings](#2-the-python-bindings)

Each option has **Benefits**, **Limitations** and **Performance** lists and
each decision ends with a **suggested choice** for discussion. Code samples
are illustrations in modern C++ (C++20).

## Introduction

Users notice this part first: their existing parm7 and rst7 files, their mdin
inputs and their scripts. The decisions above keep all of them working and
add a structured input (page 4) and Python bindings.

One guideline frames the Python question. A workflow tool, even a visual
node editor, should generate validated inputs and run configurations. It
should never act as an interpreter inside the MD step loop. Authoring is
separate from execution.

```mermaid
flowchart LR
    subgraph FILES["Files"]
        P7[("parm7")]
        R7[("rst7 / NetCDF")]
        MD[("mdin + groupfile")]
        JS[("JSON input")]
        DI[("DISANG")]
    end
    subgraph READ["Readers (rank 0)"]
        RP["parm7 → Topology<br/>(EP → virtual sites,<br/>1-based → 0-based)"]
        RC["rst7/NetCDF → State"]
        CV["mdin/groupfile → RunPlan<br/>(converter; unsupported<br/>options are errors)"]
        RJ["JSON → RunPlan"]
    end
    PY["Python bindings<br/>(optional module):<br/>build RunPlan, read files,<br/>analyse results"]
    P7 --> RP
    R7 --> RC
    MD --> CV
    JS --> RJ
    DI --> RJ
    RP & RC & CV & RJ --> BC["MPI broadcast<br/>(page 2)"]
    PY -.->|"writes JSON or<br/>calls the readers"| RJ
```

## 1. How the readers fit the data structures

**The decision:** where does conversion from old formats happen, and what do
the readers produce?

### Option A: the engine works on file-shaped data

**Benefits**
- No conversion step.

**Limitations**
- The parm7's flat `%FLAG` sections, 1-based indices and its extra points
  stored as zero-mass "atoms" would leak into every kernel.

**Performance**
- Kernels would pay for layouts chosen for files, not for computation (page 2,
  section 3).

### Option B: readers convert into page 2's structures, once, on rank 0

```cpp
Topology read_parm7(const std::filesystem::path& file) {
    const Parm7Sections raw = parse_parm7(file);                // %FLAG sections, 1-based
    Topology top;
    top.charges = scale_charges(raw.real("CHARGE"));            // parm7 stores q * 18.2223
    top.bonds   = bonds_from(raw.ints("BONDS_INC_HYDROGEN"),
                             raw.ints("BONDS_WITHOUT_HYDROGEN"));   // → 0-based Bond{i, j, type}
    top.virtual_sites = extra_points_to_virtual_sites(raw);     // TIP4P/Ew M sites (page 4)
    return top;
}

RunPlan read_input(const std::filesystem::path& file) {
    return looks_like_json(file) ? parse_json_plan(file)
                                 : convert_mdin(file);          // throws on unsupported options
}
```

**Benefits**
- Every format quirk lives in one reader; everything downstream sees one
  model.
- 0-based indices everywhere inside the engine, so plugins never see 1-based
  ones (page 6).
- The mdin converter is the single place that knows mdin and groupfile rules
  (page 4).

**Limitations**
- Writers (restart, trajectory, and a parm7 writer if ParmEd round-trips are
  needed) convert back.

**Performance**
- Reading happens once at setup, on rank 0, followed by one broadcast.

### Suggested choice: option B

**Why:** it keeps the decided compatibility at the edges and lets the core
use the layouts chosen for speed. The converter's error for unsupported mdin
options is where the decision's error message lives.

## 2. The Python bindings

**The decision:** how are thin bindings provided, with the full API optional?

### Option A: embed Python in the engine

**Benefits**
- Scripts can run inside the simulation.

**Limitations**
- Every build depends on Python, which is what the decision rules out ("one
  shouldn't be forced to build the code to add it").

**Performance**
- A Python callback inside the step loop would cost far more than a step.

### Option B: an optional extension module that links the engine library

```cpp
// amber_py.cpp: built only when the user asks (e.g. -DAMBER_PYTHON=ON), with nanobind.
NB_MODULE(amber, m) {
    nb::class_<RunPlan>(m, "RunPlan")
        .def(nb::init<>())
        .def("add_system", &RunPlan::add_system)
        .def("to_json", &to_json);                              // authoring: validated input
    m.def("read_parm7", &read_parm7);
    nb::class_<State>(m, "State")
        .def_prop_ro("xyz", [](State& s) {                       // NumPy view, no copy
            return nb::ndarray<nb::numpy, double, nb::shape<-1, 3>>(
                s.xyz.data(), {s.xyz.size() / 3, 3}, nb::handle());
        });
}
```

**Benefits**
- The engine never depends on Python; the module is a separate build target.
- Setup ("build a RunPlan, write JSON") and analysis ("read results, look at
  coordinates") are what the decision requires, and both happen outside the
  step loop.
- Page 2's interleaved coordinates map onto an n × 3 NumPy array with no copy.

**Limitations**
- Bindings must follow the engine's C++ types (handled by the binding
  library, but each exposed type is maintained).

**Performance**
- Zero-copy array views; nothing runs in the step loop.

### Option C: a full Python API driving the step loop

This is optional per the decision. If it is added later, it builds on option
B's module (the same bindings, plus a call that advances N steps). It never
calls Python per step.

### Suggested choice: option B now; option C later, as an extension of the same module

**Why:** option B is exactly the required thin bindings, with no Python in
the engine build. A later full API extends the module rather than embedding
Python.

## What else it affects

- [Page 2](02-data-structures.md): readers produce `Topology`, `State` and
  the `RunPlan`, then broadcast them.
- [Old page 4](earlier/old-04-input-file-format.md): the JSON format and the mdin/groupfile
  converter.
- [Page 6](06-neighbor-lists.md): 0-based indices inside the engine.
- [Page 1](01-scope-and-roadmap.md): which formats the first milestone reads.
