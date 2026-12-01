# 3. Neighbor lists between the engine and plugins

Survey questions: **Q20** (neighbor lists across the plugin interface).

## The concern, in the operator's words

> Different plugins may require a nonbond list, but different packages
> implement nonbond lists differently. So perhaps it should provide some
> information about whether it needs a nonbond list and, if so, what format
> the nonbond list should be stored as.

And, on how the list should cross the plugin boundary (2026-12-01):

> The containers allow for better memory management and nested lists, and I
> think it would adhere more closely to the nonbond list interface that LAMMPS
> uses.

How data crosses the boundary is decided on [page 2](02-plugin-interface.md#how-data-crosses-the-boundary-decided):
the engine keeps the list in C++ containers and passes a C view (pointers
plus counts); a header-only wrapper on the plugin side turns it back into
spans or vectors. A per-atom list crosses as offsets plus indices (CSR), the
same information as LAMMPS's `numneigh`/`firstneigh`. This page is about
*which* list and *who builds it*.

## The problem in plain words

Most force calculations only look at atom pairs closer than a **cutoff**
(for example 9 Å for MM Lennard-Jones, 5 or 6 Å for many ML potentials). The
list of those pairs is the **neighbor list**. Building it is a large part of
the cost of a step, so engines build it with a margin (a **skin**, say 2 Å
beyond the cutoff) and rebuild it only every few steps, when some atom has
moved far enough to matter.

The engine builds a list for its own MM forces. An ML or QM plugin also needs
to know which atoms are near which. Two ways to get there:

- **Reuse the engine's list.** No repeated work, but the list's exact form
  becomes part of the interface, and every plugin must read it correctly.
- **Let the plugin build its own** from the coordinates and the periodic box.
  The interface stays small; some work is repeated.

A neighbor list is not one agreed thing. To pass one across an interface,
these details must be fixed and written down:

| Detail | Choices |
|--------|---------|
| Index base | 0-based (C, C++) or 1-based (Fortran) |
| Half or full list | each pair once (i < j), or twice (i→j and j→i) |
| Layout | pair list (two arrays `i[]`, `j[]`, also called COO or `edge_index`), or per-atom lists (offsets + neighbors, "jagged") |
| Periodic images | an integer **shift** per pair (which copy of the box `j` sits in), or "ghost" atoms whose coordinates already include the shift |
| Cutoff and skin | the list's cutoff, and whether pairs beyond the plugin's own cutoff are included |
| Exclusions | whether bonded pairs (1-2, 1-3, scaled 1-4) are left out or marked |
| Memory | host or GPU, and which stream it was built on |
| Freshness | how the plugin learns the list was rebuilt |

ML potentials add their own preferences: many message-passing models expect a
full pair list with integer shifts, as a tensor on the GPU.

A proposal from another AI model (Gemini), supplied by the operator, suggests
letting each plugin declare which it wants, and fixing the index base,
half/full, shift convention, cutoff and units in the interface whenever a list
crosses it.

## The picture

```mermaid
flowchart LR
    S[("State<br/>coords, box")]
    subgraph ENG["Engine"]
        NL["Neighbor list builder<br/>cutoff + skin"]
        MM["MM kernels"]
    end
    subgraph PA["Plugin that takes<br/>the engine's list"]
        PAE["eval"]
    end
    subgraph PB["Plugin that builds<br/>its own list"]
        PBL["own list builder"]
        PBE["eval"]
    end
    S --> NL
    NL -->|"internal format"| MM
    NL -->|"documented format:<br/>pairs, shifts, cutoff"| PAE
    S -->|"coords + box only"| PBL --> PBE
```

The list belongs to a state, because each replica has its own coordinates
(see [page 1](01-topology-replicas-sampling.md)); the exclusions it uses come
from the shared topology.

## How other engines do it (unverified)

The Gemini proposal included summaries, from yet another model, of how four
engines expose neighbor data. The proposal itself labels them "strictly as
unverified hypotheses". Nobody in this project has checked them against the
engines' code. They are listed here so they can be checked, not relied on.

| Engine | Reported behaviour (**unverified**) |
|--------|-------------------------------------|
| OpenMM (`openmm-torch`) | Does not expose its private GPU tile lists; the ML force receives positions and box vectors and may build a pair list with periodic shifts itself (for example with NNPOps). |
| GROMACS (NNPot, TorchScript) | Unpacks its cluster lists into tensors (`atom-positions`, `pairs`, `shifts`, optionally `mm-positions` and `mm-charges`) when `pair-cutoff > 0`. |
| LAMMPS (`pair_style`, ML-IAP) | Exposes its `NeighList` (`inum`, `ilist`, `numneigh`, `firstneigh`), with special-bond bits masked by `NEIGHMASK`, and ghost atoms that carry periodic shifts in their coordinates. |
| Amber (`sander`, `pmemd`) | Partial access in sander's QM/MM and `EXTERN` interfaces (converting 1-based Fortran indices to 0-based where needed); pmemd's GPU tile lists are private. |

The survey's background for Q20 summarizes this as "OpenMM's ML plugins build
their own, while LAMMPS and GROMACS can pass theirs"; that summary rests on
the same unverified notes.

## The options

The code on this page is illustration, simplified to show one idea each. It
is not proposed code. Engine-side objects own their data in C++ containers;
raw pointers appear only where the list is handed to a plugin.

### Q20-A: the engine always supplies one documented format

```c
/* In the shared C header: the one neighbor-list format. */
typedef struct {
    int64_t        n_pairs;
    const int64_t* i;          /* 0-based atom indices, full list (i->j and j->i) */
    const int64_t* j;
    const int32_t* shift;      /* 3 per pair: box copy of j, in cell vectors */
    double         cutoff_A;   /* pairs within this distance, Angstrom */
    uint64_t       build_id;   /* changes whenever the list is rebuilt */
    int            on_device;  /* 1 = GPU memory, on the stream passed to eval */
} ext_nlist_t;
```

```cpp
// Engine side: the list is owned in std::vectors; the plugin sees a view.
struct PairList {
    std::vector<std::int64_t> i, j;
    std::vector<std::int32_t> shift;   // 3 per pair
    double cutoff_A = 0.0;
    std::uint64_t build_id = 0;
};
ext_nlist_t view{ static_cast<int64_t>(pl.i.size()), pl.i.data(), pl.j.data(),
                  pl.shift.data(), pl.cutoff_A, pl.build_id, 0 };
plugin.eval_with_list(handle, &view, state.x.data(), /* ... */ state.fx.data());
```

**Benefits**

- The list is built once per state, however many plugins use it.
- One format to document and test; every plugin sees the same pairs, so
  results are consistent between plugins.
- On the GPU the list can stay in device memory: no copies.

**Limitations**

- The engine's internal list (tuned for its MM kernels, perhaps GPU tiles) is
  rarely the format a plugin wants, so the engine may build and convert a
  second list anyway.
- The list must be built out to the largest cutoff any plugin needs.
- A plugin whose model wants another layout (per-atom lists, ghost atoms) must
  convert it every step.
- The format is frozen in the interface; changing it later breaks plugins.

### Q20-B: plugins always build their own

```cpp
// Engine side: pass only coordinates and the box.
plugin.eval(handle, state.x.size(),
            state.x.data(), state.y.data(), state.z.data(),
            state.box.data(),          // 3x3 cell vectors, row-major, Angstrom
            &energy, state.fx.data(), state.fy.data(), state.fz.data());

// Plugin side: its own list, in its own containers, rebuilt as it sees fit.
struct MlPluginState {
    std::vector<std::int64_t> edge_i, edge_j;   // the model's preferred layout
    std::vector<float>        shifts;
    double cutoff_A = 5.0;
    void rebuild_if_needed(std::size_t n, const double* x, const double* y,
                           const double* z, const double* box);
};
```

**Benefits**

- The smallest interface: coordinates and box, nothing about lists.
- Each plugin uses exactly the layout, cutoff and rebuild rule its model
  expects; no conversion.
- The engine's internal list stays private and can change freely.

**Limitations**

- Repeated work: each plugin builds a list the engine may already have.
  For a small ML region this is cheap; for an ML potential over the whole
  system it can be a large part of the step.
- Each plugin must handle periodic boundaries, triclinic boxes and box changes
  (from a barostat) correctly on its own.
- Different plugins may disagree at the margins (rounding at the cutoff).

### Q20-C: each plugin declares which it wants

The plugin's capability report ([page 2](02-plugin-interface.md)) says whether
it wants the engine's list, and with which cutoff. The engine then supplies
the documented format of Q20-A to those that ask, and coordinates and box to
the others.

```cpp
PluginCaps caps = plugin.capabilities();
if (caps.needs_neighbor_list) {
    if (caps.neighbor_format != NlistFormat::FullPairsWithShifts)
        throw SetupError("plugin 'mace' asks for an unsupported list format");
    nlists.request(state_id, caps.neighbor_cutoff_A);   // build out to this cutoff
}

for (int step = 0; step < nsteps; ++step) {
    if (caps.needs_neighbor_list)
        plugin.eval_with_list(handle, nlists.view(state_id), /* coords, forces */);
    else
        plugin.eval(handle, /* coords, box, forces */);
}
```

**Benefits**

- Plugins that gain from sharing can share; plugins that prefer their own
  keep them.
- Simple plugins can start with coordinates and box and switch later.

**Limitations**

- The engine still has to implement and maintain the documented format of
  Q20-A, plus the "own list" path.
- Two paths to test for each plugin feature that touches neighbors.
- If more formats are allowed over time, the engine ends up supporting several.

## What else it affects

- [Page 1](01-topology-replicas-sampling.md): neighbor lists belong to a
  state, so batched replicas (Q24) mean one list per replica.
- [Page 2](02-plugin-interface.md), **Q18**: "needs a neighbor list", its
  cutoff and format are capabilities.
- [Page 4](04-multiple-qm-regions.md), **Q21** (decided: the engine places link
  atoms and supplies a QM region's periodic images): images and the shifts in
  a neighbor list are the same information, from the same engine code.
- **One index base inside the engine** (0-based), converted only at file
  input and output, means the contract states the base once and removes a
  class of plugin bugs.
- **Q12** (which ML families first): the first models' preferred layouts are
  the practical test of any documented format.

## The survey question

- **Q20** Who should provide a plugin's neighbor list: the engine always, in
  one documented format; each plugin from the coordinates and box; or each
  plugin declares which it wants?
