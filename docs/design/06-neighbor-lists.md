# 6. Neighbor lists between the engine and plugins

> **Incomplete: not ready for discussion.** This page is a draft placeholder
> (marked 2026-12-07). It keeps its material in one place until the page is
> rewritten in the current page form ([how the pages are written](HOW_TO_WRITE.md)).
> Its contents are unfinished and may disagree with pages 1–3.

> **Old page numbers.** This page has not yet been rewritten for the new
> page order ([page 1, the development order](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps)).
> Page numbers in its text are the old ones: old page 3 is now
> [page 4](04-files-input-python.md), old page 4 is
> [kept as a source](earlier/README.md), and old page 7 is now
> [page 9](09-qm-ml-regions.md). The links point to the right files.

> **Draft (2026-12-02), new page format.** Builds on
> [page 2](02-data-structures.md) (interleaved coordinates, one state per
> system) and [page 5](05-plugins-mpi-and-library-versions.md) (plugins, fragments, requests).

1. [Who builds a plugin's neighbor list](#1-who-builds-a-plugins-neighbor-list)
2. [The one documented format](#2-the-one-documented-format)
3. [Neighbor lists in QM/MM: the embedding list](#3-neighbor-lists-in-qmmm-the-embedding-list)
4. [Small systems: a box smaller than the cutoff allows](#4-small-systems-a-box-smaller-than-the-cutoff-allows)

Each option has **Benefits**, **Limitations** and **Performance** lists and
each decision ends with a **suggested choice** for discussion. Code samples are
modern C++ (C++20); raw pointers only in the plain-C plugin interface.

## Introduction

Most force calculations only look at particle pairs closer than a cutoff: 9 Å
for MM Lennard-Jones, 5 or 6 Å for many ML potentials. The list of those pairs
is the **neighbor list**. Building it is a large part of a step's cost, so it
is built with a margin (a skin, say 2 Å) and rebuilt only when some atom has
moved far enough.

Different plugins may need a neighbor list, and different packages implement
neighbor lists differently. So a plugin should say whether it needs one and,
if so, in which form. The engine builds a list for its own MM kernels anyway.
The questions are whether plugins can reuse it, and in which form it crosses
the interface. Page 5 settled how data crosses: C views of engine-owned
containers, with nested lists as offsets plus indices (CSR), which holds the
same information as LAMMPS's per-atom lists.

A neighbor list is not one agreed thing. Crossing an interface, these details
must be fixed: index base, half or full list, pair or per-atom layout,
periodic images (an integer shift per pair, or ghost atoms), cutoff, whether
bonded exclusions are removed, host or GPU memory, and how a plugin learns the
list was rebuilt.

```mermaid
flowchart LR
    S[("State of one system<br/>xyz, box")]
    subgraph ENG["Engine (per system)"]
        NL["list builder<br/>cutoff = max needed + skin"]
        MM["MM kernels<br/>(internal format, e.g. GPU tiles)"]
        EMB["QM embedding list<br/>(section 3)"]
    end
    subgraph PA["plugin that asks for a list"]
        A["eval"]
    end
    subgraph PB["plugin that builds its own"]
        B["own builder + eval"]
    end
    S --> NL
    NL -->|"internal"| MM
    NL -->|"documented CSR view<br/>(section 2)"| A
    NL --> EMB
    S -->|"xyz + box only"| B
```

A neighbor list belongs to one system's state, because each system has its
own coordinates (page 2). The exclusions it uses come from the shared
topology.

## 1. Who builds a plugin's neighbor list

### Option A: the engine always supplies one documented format

**Benefits**
- Built once per system, however many plugins use it.
- Every plugin sees the same pairs.

**Limitations**
- The format is frozen into the interface.
- A plugin whose model wants another layout converts every step.

**Performance**
- No duplicated list building, and on a GPU the list stays in device memory.
- The engine's internal MM list (GPU tiles, clusters) is rarely the
  documented format, so the engine builds or converts a second list anyway,
  out to the largest cutoff any plugin asks for.

### Option B: every plugin builds its own

```cpp
// Plugin side: its own list in its own containers.
struct MlFragmentState {
    std::vector<std::int64_t> edge_i, edge_j;     // the model's layout
    std::vector<std::int32_t> shift;              // 3 per edge
    void rebuild_if_needed(std::span<const double> xyz, std::span<const double, 9> box);
};
```

**Benefits**
- The smallest interface: coordinates and box.
- Each plugin uses the layout and rebuild rule its model expects.

**Limitations**
- Each plugin must handle triclinic boxes, box changes and periodic images on
  its own, and plugins may disagree at the cutoff margin.

**Performance**
- For a small ML or QM region, building its own list is cheap.
- For an ML potential over the whole system, a second list build can be a
  large share of the step.

### Option C: each plugin declares what it wants

The capability struct of page 5 says whether the plugin wants the engine's
list and with which cutoff. The engine supplies the documented format to those
that ask, and coordinates and box to the others.

```cpp
if (caps.wants_neighbor_list)
    nlists.request(system_id, caps.neighbor_cutoff_angstrom);   // build out to this cutoff
// each step, per fragment:
EvalRequest req = make_request(system, fragment);
if (caps.wants_neighbor_list) req.neighbors = nlists.view(system_id, fragment);
plugin.eval(req, result);
```

**Benefits**
- Plugins that benefit from sharing share; simple ones start with
  coordinates and box and switch later.

**Limitations**
- The engine maintains the documented format and the "own list" path.

**Performance**
- Whole-system ML potentials reuse the engine's list, and small regions pay
  nothing extra.

### Suggested choice: option C, with exactly one documented format

**Why:** whole-system ML potentials are where list building costs most, and
they gain from sharing. Small QM and ML regions don't, and shouldn't be forced
to. Allowing only one format (section 2) keeps the engine's side bounded.

## 2. The one documented format

**The decision:** if the engine supplies a list, which layout?

### Option A: a pair list (two index arrays, "COO", PyTorch's `edge_index`)

**Benefits**
- What message-passing ML models consume directly.

**Limitations**
- Doesn't match page 5's rule for nested lists (CSR).

**Performance**
- One entry per pair; on a GPU it's ready for the model with no conversion.

### Option B: per-atom lists as offsets plus indices (CSR), full list, with shifts

```c
typedef struct {
    int64_t        n_rows;      /* particles that own a list (the fragment's) */
    const int64_t* offsets;     /* n_rows + 1 */
    const int64_t* index;       /* neighbor particle indices, 0-based          */
    const int32_t* shift;       /* 3 per entry: periodic image of the neighbor  */
    double         cutoff_angstrom;
    uint64_t       build_id;    /* changes whenever the list is rebuilt         */
    int32_t        on_device;   /* 1: GPU memory, on the stream given to eval   */
} amb_neighbors;
```

```cpp
// A plugin that wants COO expands CSR once per rebuild (cheap, in the wrapper):
for (std::int64_t r = 0; r < nb.n_rows; ++r)
    for (std::int64_t k = nb.offsets[r]; k < nb.offsets[r + 1]; ++k) {
        edge_i.push_back(rows[r]);  edge_j.push_back(nb.index[k]);
    }
```

**Benefits**
- Page 5's nested-list rule, and the same information as LAMMPS's per-atom
  lists.
- A full list (each pair in both rows) suits ML models and per-atom work.
- `build_id` lets a plugin rebuild its own derived data only when the list
  changed.

**Limitations**
- ML plugins expand to COO, which the header-only wrapper does once per
  rebuild.

**Performance**
- CSR is compact and is also the layout GPU kernels prefer for per-atom work.
- The expansion to COO happens once per rebuild, not every step.

### Suggested choice: option B, full CSR with shifts, 0-based

**Why:** it follows the nested-list rule already decided, carries everything
(periodic images, cutoff, rebuild marker), and converts to COO in a few lines
in the wrapper. Indices are 0-based everywhere inside the engine; the base is
converted only at file input and output, so plugins never see 1-based
indices.

## 3. Neighbor lists in QM/MM: the embedding list

A QM plugin rarely wants a neighbor list for its own atoms: a QM region is
small. But QM/MM needs one thing that is a neighbor-list job: choosing the
**embedding charges**, the MM particles (virtual sites such as TIP4P M
included) within the embedding cutoff of the QM region. Page 5's request
carries exactly those positions and charges.

```cpp
// Engine side, each step (or each list rebuild): the particles near the QM fragment.
std::vector<std::int64_t> embed = nlists.within(system_id, fragment.particles,
                                                embedding_cutoff);   // from the engine's list
fill_embedding(request, state.xyz, topology.charges, embed);         // virtual sites included
```

**Benefits**
- The engine's existing list answers it, so no QM code needs a list builder.
- The embedding is decided in one place, the same for every QM plugin.

**Limitations**
- The embedding cutoff must be covered by the engine's list cutoff, or the
  engine builds the embedding from a cell grid instead.

**Performance**
- Reuses a list the engine maintains anyway. Choosing the embedding costs
  little compared with any QM step.

### Suggested choice: the engine builds the embedding list from its own neighbor list

**Why:** together with the link atoms the engine places (decided), this
keeps all geometry handling in the engine. QM plugins receive atoms and point
charges and nothing else.

## 4. Small systems: a box smaller than the cutoff allows

> Moved here from [page 1](01-scope-and-roadmap.md) (its former section 5),
> 2026-12-05, unchanged except for the links.

Today's codes assume the **minimum image convention**: every particle
interacts with at most one image of every other particle. That holds only
while the cutoff is shorter than half the smallest width of the cell, so a
small periodic system with a normal cutoff is refused ("box too small").
The operator asked whether the new code should support explicit images or
replication to get around this.

```mermaid
flowchart LR
    Q{"cutoff < half the<br/>smallest cell width?"}
    Q -->|yes| MI["minimum image:<br/>one image per pair"]
    Q -->|no| R["refuse (today)"]
    Q -->|no| IM["option B: loop over<br/>the image shifts in reach"]
    Q -->|no| SC["option C: build a supercell<br/>large enough"]
```

### Option A: refuse, as today

**Benefits**
- Simplest; the neighbor list and every kernel stay minimum-image only.

**Limitations**
- Small test systems and small periodic QM or ML systems cannot be run with
  realistic cutoffs.

**Performance**
- No cost.

### Option B: explicit image shifts in the neighbor list

Each pair entry carries the lattice shift of the image it means, and pairs
are listed once for every image within the cutoff:

```cpp
struct PairEntry {
    std::int32_t i, j;
    std::array<std::int8_t, 3> shift;   // image of j: r_j + shift * box vectors
};
```

**Benefits**
- The state stays one copy of the cell; only the neighbor list knows about
  images.
- A particle can meet its own images, which a small box needs.
- Large boxes are unaffected: every shift is zero, as today.

**Limitations**
- Every kernel that reads the list must apply the shift (it is one extra
  vector add).
- The real-space Ewald sum and any cutoff-based embedding must use the same
  image list.

**Performance**
- Costs only when the box is small; the extra shift add is cheap.

### Option C: replicate the cell into a supercell

**Benefits**
- The kernels stay minimum-image only; the supercell is just a bigger system.

**Limitations**
- The state is no longer the physical cell: replicas must be kept identical
  (or forces summed back), and the output must be mapped back to the cell.
- QM or ML plugins would see the replicated atoms as real atoms unless told
  otherwise.

**Performance**
- The cost grows with the number of copies, all of them computed.

### Suggested choice: option B, designed into the neighbor list from step 4

**Why:** it keeps one copy of the state and confines images to the neighbor
list, which this page owns. Adding the shift field when periodicity is first
written (step 4) costs almost nothing; adding it later touches every kernel.
Plugins receive the shifts through the documented format of section 2.

## What else it affects

- [Page 2](02-data-structures.md): one neighbor list per system state;
  `NeighborList` is the example of a class with an invariant.
- [Old page 4](earlier/old-04-input-file-format.md): several systems per rank means several
  lists per rank, one per system.
- [Page 5](05-plugins-mpi-and-library-versions.md): "wants a neighbor list"
  and its cutoff are capabilities; the request carries the list view and the
  embedding.
- [Page 9](09-qm-ml-regions.md): link atoms and periodic images come
  from the same engine geometry code as the shifts in a neighbor list.
- [Page 1](01-scope-and-roadmap.md): step 4 (periodicity) writes the shift
  field from the start (section 4).
