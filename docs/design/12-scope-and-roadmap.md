# 12. Scope, scale and the first milestone

Survey questions: **Q1** (users and use cases), **Q2** (scale target),
**Q16** (how many executables), **Q17** (order of development).

## The concern, in the operator's words

The purpose of the rewrite (operator, 2026-11-29):

> The purpose of the rewrite is to create a fresh code base that better
> supports GPU acceleration, QM/MM, machine learning models, and composite
> systems composed of multiple MM, QM, and machine learning regions that can
> interact with each other.

The project context from the original guidelines (architecture record, §1):

> * **Domain:** Molecular Dynamics (MD) with QM/MM (Quantum Mechanics / Molecular Mechanics) support, including semiempirical methods (e.g., MNDO/d, PM3).
> * **Execution Targets:** Dual CPU and GPU (CUDA/HIP) support, built across multiple executable configurations combining hardware backends and numerical precision models.
> * **Licensing & Modularity:** Proprietary core MD engine with support for external plugins (such as GPL-licensed QM modules) loaded dynamically at runtime.

## The problem in plain words

A rewrite cannot serve every Amber use on day one. Four scope decisions set
the priorities for everything on the other pages:

- **Who first (Q1).** Amber serves long classical simulations of proteins and
  nucleic acids on one GPU, QM/MM reaction studies, free-energy calculations,
  and more. The first release needs a short list of simulations that must
  work.
- **How big (Q2).** pmemd.cuda runs one simulation as fast as possible on one
  GPU; its multi-GPU use is mainly many simulations at once (replica
  exchange). **Domain decomposition** instead splits one simulation's box
  into pieces, one per GPU or node, each owning the atoms in its piece and
  exchanging a layer of neighbouring atoms (the **halo**) every step, as
  GROMACS and NAMD do. Designing for this changes the core data structures
  and is much harder to add later.
- **How many builds (Q16).** The draft builds separate executables per
  hardware backend and precision model (as pmemd.cuda has SPFP and DPFP).
  Every combination must be compiled and tested on real GPUs.
- **In what order (Q17).** The architecture record proposes four phases, each
  proving one part of the design before the next builds on it.

## The picture: the proposed phases and what each proves

```mermaid
flowchart LR
    P1["Phase 1: MM only<br/>PME on one GPU,<br/>pmemd energies + speed"]
    P2["Phase 2: one QM region<br/>semiempirical,<br/>electrostatic embedding"]
    P3["Phase 3: one ML region<br/>one model family,<br/>one runtime"]
    P4["Phase 4: composites<br/>several regions,<br/>schemes from Q3"]
    P1 -->|"proves: data layout,<br/>kernels, I/O"| P2
    P2 -->|"proves: plugin interface,<br/>coupling, boundary"| P3
    P3 -->|"proves: ML runtime,<br/>zero-copy GPU passing"| P4
    Q1[("Q1: first users")] -.-> P1
    Q2[("Q2: scale")] -.-> P1
    Q16[("Q16: builds")] -.-> P1
```

The dotted arrows show that the scope answers shape phase 1 itself: the first
milestone cannot be defined until it is clear who it serves and at what
scale.

The code sketches below are illustrations, simplified to show one idea; they
are not proposed code.

## Users and use cases (Q1)

Q1 is open. The main candidates for the first release, and what each pulls
the design toward:

```yaml
# One possible way to write the answer down: the first release's must-run list.
must_run:
  - name: plain biomolecular MD
    target: pmemd.cuda speed on one GPU, same energies
    pulls_toward: [fast MM kernels, PME, MC barostat]
  - name: QM/MM free energy
    target: semiempirical QM region, TI or umbrella sampling
    pulls_toward: [QM plugin interface, embedding, replicas, λ]
  - name: ML/MM
    target: one ML potential for a ligand or active site
    pulls_toward: [ML runtime, float32 region, neighbor lists]
```

- **Plain MD first**: the largest existing user base, a clear performance
  target (pmemd.cuda), but it exercises none of the new features that
  motivate the rewrite.
- **QM/MM or ML/MM first**: tests the composite design from the start, but
  the users are fewer, and plain MD still has to be fast for the MM part.
- **Free-energy work first**: a large, demanding user group; it forces early
  decisions on replicas and alchemical layout (page 1).

## Scale target (Q2)

### Q2-A: single GPU, maximum throughput

```cpp
struct State {                        // every atom on one device
    std::vector<double> x, y, z, vx, vy, vz;
    Box box;
};
NeighborList nl = build_neighbor_list(state);   // global, one GPU
```

**Benefits**: simplest data structures; matches pmemd.cuda's strength; all
data in one memory, so regions and plugins see everything.

**Limitations**: system size limited by one GPU's memory; one simulation
cannot use more hardware to go faster.

### Q2-B: several GPUs in one node, sharing one simulation

```cpp
struct DeviceShare {
    int                 device;
    std::vector<int>    owned_atoms;  // this GPU computes forces for these
    DeviceBuffer<float> x, y, z;      // local copies, peer-to-peer exchange
};
std::vector<DeviceShare> shares(n_gpus);
exchange_peer_to_peer(shares);        // NVLink / Infinity Fabric each step
```

**Benefits**: faster single simulations on multi-GPU nodes, without
cross-node networking; fast GPU-to-GPU links make exchanges cheap.

**Limitations**: atom ownership and force reduction across devices; each
region and plugin must state whether it can be split; gains depend on the
node's GPU interconnect.

### Q2-C: multi-node domain decomposition

```cpp
struct Domain {                       // one per MPI rank
    std::vector<int>    owned;        // atoms in my piece of the box
    std::vector<int>    halo;         // neighbours' atoms within the cutoff
    std::vector<double> x, y, z;      // owned + halo, local indexing
};
void step(Domain& d) {
    exchange_halo(d);                 // MPI each step
    compute_forces(d);
    return_halo_forces(d);
    if (atoms_moved_far(d)) redistribute(d);   // atoms change owner
}
```

**Benefits**: very large systems and strong scaling across nodes; the design
is in place from the start.

**Limitations**: every structure uses local indices and changes owner as
atoms move; PME needs a distributed FFT; a QM or ML region may span several
domains; single-GPU speed often suffers from the extra bookkeeping.

### Q2-D: single GPU first, designed so B or C can follow

```cpp
struct State {
    std::vector<double> x, y, z;
    std::vector<int>    global_id;    // identity of each local atom
    int n_owned = 0;                  // == size() on one GPU; < size() later
};
```

**Benefits**: the first release stays simple while keeping local and global
atom identity apart, which is the step that is hardest to retrofit.

**Limitations**: the extra indirection costs a little even when unused, and
"designed for" is only proven when multi-GPU work begins.

## How many executables (Q16)

Q16 is open. The count is a product: backends (CPU, CUDA, HIP, ...) ×
precision models (Q9) × plugin sets. Each entry must be built and tested on
real hardware (CI with GPU runners, §14). The main possibilities:

```cmake
# One executable per backend × precision (pmemd.cuda style)
foreach(backend IN ITEMS cpu cuda hip)
  foreach(prec IN ITEMS dpfp spfp)
    add_executable(amber_md_${backend}_${prec} ${CORE_SOURCES})
    target_compile_definitions(amber_md_${backend}_${prec}
        PRIVATE AMBER_BACKEND_${backend} AMBER_PREC_${prec})
  endforeach()
endforeach()
# Alternative: one executable per backend, precision chosen at run time;
# plugins are always separate shared libraries loaded at run time.
```

- **Many executables** (precision fixed at build time): each one is small and
  fully optimized, but the matrix grows quickly and every cell needs testing.
- **Few executables** (precision and plugins chosen at run time): fewer
  builds and simpler packaging, but each binary carries every variant, and
  compile times grow.
- **Tested on every change vs nightly**: a few key combinations on every
  change, the full matrix less often, trades CI cost against how quickly a
  broken combination is found.

## Order of development (Q17)

Q17 asks whether the phase order in the picture is right, and what the first
milestone's acceptance test is. One way to state such a test:

```python
# Phase 1 acceptance test (illustration): compare with pmemd.cuda.
SYSTEMS = ["dhfr_jac", "factor_ix", "cellulose", "stmv"]   # common benchmarks

def test_phase1(system):
    ref = run("pmemd.cuda", system, steps=1)
    new = run("amber_md_cuda_spfp", system, steps=1)
    for term in ["bond", "angle", "dihedral", "vdw", "elec_pme"]:
        assert rel_diff(new.energy[term], ref.energy[term]) < 1e-6
    assert max_force_diff(new, ref) < 1e-4                  # kcal/mol/Å
    assert nve_drift(new, ns=10) < ref_drift(system) * 1.5
    assert new.ns_per_day >= 0.9 * ref.ns_per_day
```

The thresholds and systems above are placeholders; choosing them is the
question.

- **The proposed order** (MM, QM, ML, composites) builds on a fast,
  validated MM core, and each phase proves one layer. Its limitation: the
  features that motivate the rewrite arrive last, and design flaws in the
  region model may surface late.
- **Composites early** (for example a minimal MM + QM region in phase 1,
  slow but correct): tests the region graph and plugin interface first, at
  the cost of a slower path to pmemd.cuda speed.
- **ML before QM**: ML/MM interest is growing and ML plugins are often
  simpler to connect; QM/MM is the established Amber strength and the
  draft's stated domain.

## What else it affects

Every other page depends on these answers. In particular:

- [Topology, replicas and sampling methods](01-topology-replicas-sampling.md):
  which sampling methods the first users need (Q25).
- [Regions and how they couple](07-regions-and-coupling.md): which coupling
  schemes phase 2 and phase 4 need (Q3).
- [Numerical precision and determinism](09-precision-and-determinism.md):
  precision per region multiplies the executable count (Q9).
- [GPU portability](10-gpu-portability.md): each backend is another column
  of the build matrix (Q7).
- [Files, input and a Python API](11-files-input-python.md): what the first
  users' workflows need (Q13–Q15).
- [MPI rank groups](05-mpi-rank-groups.md): multi-node scale and rank groups (Q27).

## The survey questions

- **Q1** Who are the first users, and which three or four kinds of simulation
  must the first release run?
- **Q2** Which scale should the design target: single GPU, several GPUs in one
  node, multi-node domain decomposition, or single GPU first with data
  structures designed for more?
- **Q16** Which executables (backend × precision × options) are needed, and
  which combinations are worth testing on every change?
- **Q17** Is the proposed order of development right, and what should the
  first milestone's acceptance test be?
