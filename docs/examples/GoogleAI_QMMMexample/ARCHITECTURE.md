# Codebase Architecture & Algorithm Reference

This repository implements a parallel, MPI-distributed Molecular Dynamics (MD) and Quantum Mechanics / Molecular Mechanics (QM/MM) simulation framework in modern **C++20** with native support for **arbitrary non-orthogonal (triclinic) unit cells** ($\mathbf{H} = [\mathbf{a}, \mathbf{b}, \mathbf{c}]$).

---

## 1. Repository File Map

The codebase is organized into two standalone executables (`mm_mpi` and `qmmm_mpi`) built from a modular set of zero-overhead C++20 header libraries:

| File | Role | Key Classes / Functions |
| :--- | :--- | :--- |
| **`CMakeLists.txt`** | Build configuration | Compiles `mm_mpi` and `qmmm_mpi` with C++20, `-O3 -march=native`, `MPI::MPI_CXX`, and `FFTW3`. |
| **`triclinic_md_aligned.hpp`** | Pure-MM spatial & force engine | `TriclinicBox`, `PosType`, `ForceVec`, `AtomStorage`, `TriclinicNeighborList`, `compute_lj_forces_unrolled4` |
| **`triclinic_mpi_domain.hpp`** | Pure-MM 3D MPI decomposition | `TriclinicMPIDomain` (fractional partitioning, 6-way staged halo sweeps, reverse force summation) |
| **`main_mm_mpi.cpp`** | Pure-MM executable driver | NVE Velocity-Verlet loop, $O(N^2)$ Step 0 force/energy verification, skin-triggered rebuilds |
| **`qmmm_nlist.hpp`** | Zero-copy QM/MM neighbor lists | `SystemStorage` (`[[x,y,z],...]`), `QMMMNeighborList`, `compute_qmmm_lj_forces_unrolled4` |
| **`qmmm_mpi_driver.hpp`** | QM/MM MPI domain & host coupling | `TriclinicQMMMDomain`, `evaluate_qm_region`, `external_qm_engine_evaluate` |
| **`esp_prolate_solver_pot.hpp`** | Ewald Summation with Prolates (ESP) | `ProlateKernel` ($\psi_0$ PSWF), `FFTWBatch1D`, `ESPProlateSolver` (inline analytic potential) |
| **`pme_bspline_solver.hpp`** | Smooth Particle Mesh Ewald (PME) | `BSplinePMEKernel` (Cardinal B-splines), `PMEBSplineSolver` (inline analytic potential) |
| **`qmmm_esp_decoupling.hpp`** | Periodic QM/MM mesh decoupling | `ScreeningKernel` concept, `PeriodicQMMMDecoupler<KernelT>` |
| **`qmmm_dynamic_charges.hpp`** | Polarized QM SCF charge interface | `DynamicQMMMInterface`, `external_qm_engine_evaluate_polarized` (`MPI_Comm_split`) |
| **`qmmm_charge_response.hpp`** | Coupled-perturbed charge gradients | `ChargeResponseGradientCorrector<KernelT>` ($\partial E_{\text{LR}}/\partial q_i \cdot \partial q_i/\partial \mathbf{R}_\alpha$) |
| **`main_qmmm_mpi.cpp`** | QM/MM executable driver | Full Velocity-Verlet QM/MM driver with runtime `--electrostatics esp|pme` switching |

---

## 2. Core Algorithmic Pipeline

### A. Arbitrary Triclinic Coordinate Mapping (`TriclinicBox`)
Every non-orthogonal unit cell defined by lattice vectors $\mathbf{a}, \mathbf{b}, \mathbf{c}$ (stored as columns of $\mathbf{H} \in \mathbb{R}^{3\times 3}$) is mapped to fractional coordinates $\mathbf{s} = \mathbf{H}^{-1}\mathbf{r} \in [0, 1)^3$.
* **Domain Partitioning:** In $\mathbf{s}$-space, the tilted box becomes a unit cube partitioned into orthogonal $P_x \times P_y \times P_z$ rank subdomains.
* **Exact Halo Width:** Each rank imports ghost atoms within fractional thickness $\Delta s_\alpha = r_{\text{cut}} \|\mathbf{H}^{-\mathsf{T}}\hat{\mathbf{e}}_\alpha\|$, guaranteeing complete coverage perpendicular to every tilted face.

### B. Hybrid Spatial Binning & Half-Shell Verlet Lists
1. **Spatial Cell Sorting:** Before rebuilding neighbor lists, local atoms $[0, N_{\text{local}})$ are sorted by their spatial bin index so neighboring atoms occupy contiguous L1 cache lines.
2. **Half-Cutoff Cartesian Sub-Binning:** All local and ghost atoms are converted to Cartesian space ($\mathbf{r} = \mathbf{H}\mathbf{s}$) and binned into an Axis-Aligned Bounding Box (AABB) with cell edge $\approx 0.5(r_{\text{cut}} + r_{\text{skin}})$.
3. **5x5x5 Half-Shell Stencil:** Iterates over 63 forward/origin bins, cutting search volume by ~42% relative to $r_{\text{cut}}$-sized bins. A deterministic coordinate/ID tie-breaker (`strict_coordinate_less`) guarantees every cross-rank pair is evaluated by exactly one MPI rank under Newton's 3rd law.

### C. Long-Range Electrostatics: ESP Prolate vs. Smooth PME
Both `ESPProlateSolver` and `PMEBSplineSolver` share an identical C++20 interface backed by `FFTW3` (`fftw_plan_many_dft`) and `MPI_Alltoallv` slab transposes:
* **ESP Prolate (`esp_prolate_solver_pot.hpp`):** Uses the zero-th order Prolate Spheroidal Wave Function $\psi_0(c, x)$ for both real-space splitting and compact reciprocal-space charge spreading/interpolation. Maximizes simultaneous spatial and spectral energy concentration, enabling smaller FFT meshes and narrower spreading stencils ($P = 4\text{--}6$).
* **Smooth PME (`pme_bspline_solver.hpp`):** Uses standard Gaussian $\text{erfc}(\alpha r)/r$ real-space screening and even-order Cardinal B-splines $M_P(u)$ for direct accuracy and performance benchmarking against ESP.
* **Single-Pass Analytic Mesh Potential:** Both solvers accumulate per-atom electrostatic mesh potentials $\phi_i^{\text{mesh}} = \sum_{\mathbf{g}} \Phi_{\text{grid}}(\mathbf{g}) W_x W_y W_z$ inline during the inverse-FFT force gather loop with zero extra FFTs or finite differences.

### D. Self-Consistent Polarizable QM/MM Coupling
For simulations where QM partial charges fluctuate dynamically with the MM environment:
1. **`DynamicQMMMInterface`:** Splits `MPI_COMM_WORLD` via `MPI_Comm_split` so the external QM engine runs only on a dedicated sub-communicator (`max_qm_ranks`), then broadcasts updated SCF charges (`qm_charges_out`) and coupled-perturbed charge derivatives ($\partial q_i / \partial \mathbf{R}_\alpha$) to all ranks before spreading charges onto the FFT mesh.
2. **`PeriodicQMMMDecoupler<KernelT>`:** Analytically removes double-counted smooth reciprocal-mesh interactions for primary-cell QM–QM pairs and embedded QM–MM pairs within $r_{\text{elec}}$.
3. **`ChargeResponseGradientCorrector<KernelT>`:** Evaluates the exact Pulay/chain-rule force $-\sum_{i \in \text{QM}} \phi_i^{\text{LR}} (\partial q_i / \partial \mathbf{R}_\alpha)$ using the decoupled long-range mesh potential $\phi_i^{\text{LR}}$, preserving exact energy conservation in NVE dynamics.

---

## 3. Timestep Execution Order (`main_qmmm_mpi.cpp`)

1. **Velocity-Verlet Half-Step:** Advance velocities by $\Delta t / 2$ and positions by $\Delta t$.
2. **Skin Criterion Check (`MPI_Allreduce`):**
   * *If max displacement $\le r_{\text{skin}} / 2$:* Perform fast 6-way forward ghost coordinate update and update cached QM–MM embedding coordinates.
   * *If max displacement $> r_{\text{skin}} / 2$:* Migrate atoms across fractional subdomain boundaries $\rightarrow$ 6-way ghost rebuild $\rightarrow$ spatial sort + rebuild `QMMMNeighborList`.
3. **QM Evaluation & Dynamic Charge Update:** Gather QM nuclei and deduplicated MM embedding charges $\rightarrow$ run QM SCF on `qm_comm` $\rightarrow$ broadcast new QM charges and $\partial q / \partial \mathbf{R}$ to all ranks.
4. **Force & Virial Assembly:**
   * Zero local and ghost forces.
   * Evaluate short-range MM–MM and QM–MM van der Waals forces (`compute_qmmm_lj_forces_unrolled4`).
   * Evaluate short-range real-space ESP/PME Coulomb forces (`compute_real_space`).
   * Spread updated charges onto the 3D FFT mesh, solve Poisson's equation via `FFTW3` + `MPI_Alltoallv`, and gather forces + analytic potentials $\phi_i^{\text{mesh}}$ (`compute_reciprocal_space_with_potential`).
   * Subtract periodic QM–QM / QM–MM mesh double counting (`PeriodicQMMMDecoupler::apply_correction`).
   * Apply direct QM and QM$\rightarrow$MM embedding forces (`DynamicQMMMInterface::apply_cached_forces`).
   * Apply charge-response gradient forces (`ChargeResponseGradientCorrector::apply_response_forces`).
5. **Reverse Ghost Force Sweep:** Sum forces accumulated on ghost atoms back onto their owning MPI ranks via a reverse 6-way MPI sweep.
6. **Velocity-Verlet Second Half-Step:** Complete velocity update by $\Delta t / 2$.
