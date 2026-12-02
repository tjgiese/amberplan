# 7. Regions, coupling schemes and force composition

> **Draft (2026-12-02), new page format.** Builds on
> [page 13](13-input-file-format.md), where a system's energy model is its
> **Hamiltonian**: a list of force providers, each with a selection, the MM
> terms it replaces, a weight and a rank task. Decided background:
> electrostatic embedding, additive, ONIOM possible (Q3); everything that can
> run on the GPU runs there (Q5); regions are fixed at setup (Q6).

1. [Regions and couplings as providers](#1-regions-and-couplings-as-providers)
2. [Additive and subtractive composition](#2-additive-and-subtractive-composition)
3. [Force composition: who writes which forces, in which order](#3-force-composition)
4. [Placement on devices](#4-placement-on-devices)
5. [What fixed regions buy](#5-what-fixed-regions-buy)

Each option has **Benefits**, **Limitations** and **Performance** lists and
each decision ends with a **suggested choice** for discussion. Code samples
are illustrations in modern C++ (C++20).

## Introduction

The point of the rewrite is a fresh code base for GPU acceleration, QM/MM,
ML models, and **composite systems**: several MM, QM and ML regions in one
simulation, interacting with each other. The original guidelines asked for
separate index lists for QM atoms, boundary MM atoms and link atoms (so that
nothing copies the whole system), and for explicit accumulation semantics:
every array that receives forces or energies must say whether it is
overwritten (`=`) or added to (`+=`), especially where QM/MM forces add onto
MM forces.

Earlier drafts described a composite system as a graph of regions and
couplings. Page 13 gives that graph a concrete form:
- a **region** is a selection with a provider that computes it;
- a **coupling** is the set of MM terms a provider replaces, together with
  what its request carries (embedding charges, page 2).

The decisions left for this page are how composition works in that form, how
forces from several providers are combined, and where providers run.

```mermaid
flowchart LR
    S[("State<br/>xyz, box, λ")]
    subgraph H["Hamiltonian (one system)"]
        P1["MM kernels<br/>all particles, minus replaced terms<br/>weight 1, task 'mm', GPU"]
        P2["QM plugin<br/>active site + link atoms<br/>replaces its MM terms<br/>weight 1, task 'qm', CPU"]
        P3["ML plugin<br/>ligand<br/>replaces its MM terms<br/>weight 1, task 'mm', GPU"]
    end
    E[("Evaluation slot<br/>energy, per-provider energies,<br/>force array")]
    S --> P1 & P2 & P3
    P1 -->|"+= w·F"| E
    P2 -->|"+= w·F on QM atoms<br/>and embedding charges"| E
    P3 -->|"+= w·F"| E
```

## 1. Regions and couplings as providers

The coupling schemes, written as providers:

| Scheme | Provider for the inner region | Replaced MM terms | Request carries |
|--------|------------------------------|-------------------|-----------------|
| Mechanical embedding | QM/ML on the region, in vacuum | bonded terms inside the region; intra-region nonbonded | its atoms only |
| **Electrostatic embedding (decided)** | QM on the region + link atoms | the above, plus region–environment electrostatics | its atoms + embedding charges (page 3) |
| Polarizable embedding | QM + polarizable MM | as electrostatic | plus induced dipoles; an iteration (page 4) |

```cpp
// Electrostatic embedding of an active site, as page 13's provider uses.
const TermMask replaced = TermMask::bonded_within(site)
                        | TermMask::nonbonded_within(site)
                        | TermMask::electrostatics_between(site, everything_else);
h.providers.push_back({mm_kernels(), all, TermMask::except(replaced), Weight::constant(1), "mm"});
h.providers.push_back({qm_plugin("dftb"), site, replaced, Weight::constant(1), "qm"});
// Van der Waals between the site and its environment stays in the MM provider.
```

This replaces the earlier `Region` / coupling-edge objects. Nothing is lost:
- the region graph is the list of providers with their selections;
- each edge is a term mask plus what the request carries.

The index lists the guidelines asked for are the selections and the
embedding list, precomputed at setup (section 5).

### Suggested choice: express every coupling as providers with term masks

**Why:** it is the same structure page 13 uses for alchemical changes. One
mechanism covers composite systems, MM → QM/MM transformations and
subtractive layers (section 2). There is no separate region-graph type to
keep consistent with the Hamiltonian.

## 2. Additive and subtractive composition

**Decided (Q3):** additive composition, with the flexibility to implement
ONIOM. With weighted providers, the flexibility costs nothing: subtractive
composition is just a provider with weight −1.

```cpp
// Additive (decided default): E = E_MM(outer, masked) + E_QM(inner, embedded)
// Subtractive (ONIOM):        E = E_low(real) + E_high(model) - E_low(model)
h.providers.push_back({mm_kernels(),    all,   TermMask::all(), Weight::constant(+1), "mm"});
h.providers.push_back({qm_plugin("hf"), model, TermMask::none(), Weight::constant(+1), "qm"});
h.providers.push_back({mm_kernels(),    model, TermMask::none(), Weight::constant(-1), "mm"});
```

**Benefits**
- ONIOM needs no special code path: the same providers, weights and force
  accumulation.
- Mixed schemes (an ONIOM layer inside an additive QM/MM system) are lists of
  providers too.

**Limitations**
- Electrostatic embedding inside ONIOM layers, and link-atom projection of
  the three gradients, need care. That is a property of ONIOM, not of this
  structure.

**Performance**
- The low-level calculation on the model system is an extra MM evaluation of
  a few atoms: negligible next to the high-level one.

### Suggested choice: weights that may be negative; ONIOM as three providers

**Why:** it keeps the decided additive default and makes ONIOM a matter of
input, which is the flexibility Q3 asked for.

## 3. Force composition

**The decision:** several providers produce forces for the same particles.
Who writes into which array, with `=` or `+=`, and in what order?

### Option A: each provider writes its own buffer; the engine sums them

```cpp
std::vector<std::vector<double>> per_provider(h.providers.size(),
                                              std::vector<double>(3 * n, 0.0));
for (std::size_t p = 0; p < h.providers.size(); ++p)
    h.providers[p].evaluate(top, state, per_provider[p]);         // writes with =
sum_weighted(per_provider, weights(h, state.lambda), eval.force);
```

**Benefits**
- Each provider's forces are kept separately, which helps debugging and
  per-provider analysis.

**Limitations**
- A full-size force array per provider, mostly zeros for a small QM region.

**Performance**
- One extra pass over 3n numbers per provider per step, and memory per
  provider. For many providers or large systems that is a real cost on a GPU.

### Option B: every provider adds its weighted forces into the slot's one buffer

```cpp
eval.zero();                                                   // the ONLY "="
for (const auto& use : h.providers)                            // input order
    use.provider->accumulate(top, state, use.weight(state.lambda), eval);   // += w·F
spread_virtual_site_forces(top.virtual_sites, eval.force);     // page 13, once
```

The rule is written once: an evaluation slot is zeroed at the start of an
evaluation, and every provider only ever adds, already multiplied by its
weight. A provider on another task (a QM plugin) returns its forces on its
own particles. The MM task's root adds them in the same input order.

**Benefits**
- One force array per evaluation slot (page 13 already has two slots).
- The accumulation semantics the guidelines asked for are one rule for the
  whole engine: zero once, then `+=`.
- A fixed order of addition makes results reproducible for a given task
  layout (page 9).

**Limitations**
- Per-provider forces are not kept. Per-provider *energies* are kept (TI,
  FEP and MBAR need them), and a debug option can enable option A.

**Performance**
- No extra arrays and no summing pass. Small providers touch only their own
  particles' forces.

### Suggested choice: option B, with option A as a debug mode

**Why:** it is the fastest and the simplest rule to state. The only reason
for per-provider force buffers is debugging, which a build or run option can
serve.

## 4. Placement on devices

**Decided (Q5):** if everything can run on the GPU, everything runs on the
GPU. What runs on the CPU is what can't run on the GPU, or what the input
says to run there.

Placement is therefore a property of each provider use, set by the input with
a default of "GPU if the provider supports it" (a capability, page 2):

```json
{ "method": "qm", "plugin": "orca", "selection": "site", "device": "cpu", "task": "qm" }
```

**Benefits**
- No placement logic to invent; the decision is followed literally.

**Limitations**
- A CPU provider in a GPU run needs the coordinates downloaded and its forces
  uploaded every step.

**Performance**
- The GPU state stays on the device. Only the CPU provider's particles move
  each step, and a QM provider on its own task (page 13) overlaps with the GPU
  MM work, so its transfer cost hides behind the QM calculation.

### Suggested choice: per-provider device in the input, default from the capability

**Why:** it is the decision as stated, made concrete in the one place
(the provider use) that already holds a provider's other settings.

## 5. What fixed regions buy

**Decided (Q6):** regions are fixed at setup for the whole run. Everything
derived from them can be computed once:
- term masks;
- per-particle region indices for per-provider energy accumulation;
- the lists of bonded terms each provider owns;
- link-atom definitions.

```cpp
struct ProviderSetup {                 // built once at setup, read-only afterwards
    std::vector<std::int32_t> bond_terms, angle_terms, dihedral_terms;   // owned terms
    std::vector<std::uint8_t> particle_flag;      // in this provider's selection?
    std::vector<LinkAtom>     links;              // engine-placed (Q21)
};
```

**Performance**
- No membership tests in inner loops. Each kernel iterates over the term
  list it owns, built once.
- The embedding list still changes as atoms move (page 3), but it is rebuilt
  with the neighbor list, not every step.

## What else it affects

- [Page 13](13-input-file-format.md): providers, term masks, weights, tasks;
  virtual-site force spreading.
- [Page 2](02-plugin-interface.md): requests carry embedding charges; device
  support is a capability.
- [Page 3](03-neighbor-lists.md): the embedding list.
- [Page 4](04-multiple-qm-regions.md): polarizable embedding and several QM
  regions.
- [Page 8](08-long-range-electrostatics.md): long-range electrostatics with
  QM and ML providers.
- [Page 9](09-precision-and-determinism.md): the fixed order of accumulation.
