#include "qmmm_nlist.hpp"
#include "qmmm_mpi_driver.hpp"
#include "esp_prolate_solver_pot.hpp"
#include "pme_bspline_solver.hpp"
#include "qmmm_esp_decoupling.hpp"
#include "qmmm_dynamic_charges.hpp"
#include "qmmm_charge_response.hpp"

#include <mpi.h>
#include <array>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <random>
#include <string>
#include <vector>

// ============================================================================
// Stand-In Coupled-Perturbed External QM Engine (C-ABI Compatible)
// ============================================================================
// Evaluates QM energy, nuclear forces, MM point-charge embedding forces,
// self-consistent polarized charges q_i(R), and analytical charge-response
// derivatives dq_i / dR_alpha (via coupled-perturbed SCF / Z-vector).
extern "C" void external_qm_engine_evaluate_polarized_cp(
    const qmmm::QMEngineContext* ctx,
    int n_qm,
    const double* qm_coords,      // [3 * n_qm]
    const int32_t* /*qm_types*/,  // [n_qm]
    int n_mm_embed,
    const double* mm_coords,      // [3 * n_mm_embed]
    const double* mm_charges,     // [n_mm_embed]
    double* qm_energy_out,
    double* qm_forces_out,        // [3 * n_qm]
    double* mm_forces_out,        // [3 * n_mm_embed]
    double* qm_charges_out,       // [n_qm]
    double* dq_dr_out)            // [n_qm * 3 * (n_qm + n_mm_embed)]
{
    const int n_total_pert = n_qm + n_mm_embed;
    double energy = 0.0;

    for (int i = 0; i < 3 * n_qm; ++i) qm_forces_out[i] = 0.0;
    for (int k = 0; k < 3 * n_mm_embed; ++k) mm_forces_out[k] = 0.0;
    if (dq_dr_out) {
        std::memset(dq_dr_out, 0, sizeof(double) * static_cast<size_t>(n_qm) * 3 * n_total_pert);
    }

    // 1. Polarizable QM Charge Model:
    //    Base charges q0_i + linear electronic polarizability response to external MM field
    //    projected onto neutral dipole-preserving charge-transfer modes.
    constexpr double k_harm = 12.0;
    constexpr double r0 = 1.10;
    constexpr double alpha_pol = 0.015; // Charge-response susceptibility (e / (e/A^2))

    std::vector<double> q0(n_qm, 0.0);
    std::vector<double> phi_ext(n_qm, 0.0);
    double phi_mean = 0.0;

    for (int i = 0; i < n_qm; ++i) {
        q0[i] = (i == 0) ? -0.40 : (0.40 / std::max(1, n_qm - 1));
        double xi = qm_coords[3 * i + 0];
        double yi = qm_coords[3 * i + 1];
        double zi = qm_coords[3 * i + 2];

        for (int k = 0; k < n_mm_embed; ++k) {
            double dx = xi - mm_coords[3 * k + 0];
            double dy = yi - mm_coords[3 * k + 1];
            double dz = zi - mm_coords[3 * k + 2];
            double r = std::sqrt(dx * dx + dy * dy + dz * dz + 1e-12);
            phi_ext[i] += mm_charges[k] / r;
        }
        phi_mean += phi_ext[i];
    }
    phi_mean /= std::max(1, n_qm);

    // Total QM charge remains strictly conserved: sum_i (phi_ext[i] - phi_mean) == 0
    for (int i = 0; i < n_qm; ++i) {
        qm_charges_out[i] = q0[i] - alpha_pol * (phi_ext[i] - phi_mean);
    }

    // 2. Analytical Coupled-Perturbed Charge Derivatives: dq_i / dR_alpha
    if (dq_dr_out && n_qm > 1) {
        const double inv_nqm = 1.0 / static_cast<double>(n_qm);
        for (int i = 0; i < n_qm; ++i) {
            double xi = qm_coords[3 * i + 0];
            double yi = qm_coords[3 * i + 1];
            double zi = qm_coords[3 * i + 2];

            for (int k = 0; k < n_mm_embed; ++k) {
                double dx = xi - mm_coords[3 * k + 0];
                double dy = yi - mm_coords[3 * k + 1];
                double dz = zi - mm_coords[3 * k + 2];
                double r2 = dx * dx + dy * dy + dz * dz + 1e-12;
                double r3 = r2 * std::sqrt(r2);
                double qk = mm_charges[k];

                // d(phi_ext[i]) / dR_qm[i] = -qk * (R_i - R_k) / r^3
                // d(phi_ext[i]) / dR_mm[k] = +qk * (R_i - R_k) / r^3
                double g_x = -alpha_pol * (-qk * dx / r3);
                double g_y = -alpha_pol * (-qk * dy / r3);
                double g_z = -alpha_pol * (-qk * dz / r3);

                // Distribute onto QM nuclear coordinate i and MM coordinate k
                // while enforcing sum_j dq_j / dR_alpha = 0
                for (int j = 0; j < n_qm; ++j) {
                    double coeff = ((j == i) ? 1.0 : 0.0) - inv_nqm;
                    size_t row_offset = static_cast<size_t>(j) * 3 * n_total_pert;

                    // Derivative w.r.t. QM atom i
                    dq_dr_out[row_offset + 3 * i + 0] += coeff * g_x;
                    dq_dr_out[row_offset + 3 * i + 1] += coeff * g_y;
                    dq_dr_out[row_offset + 3 * i + 2] += coeff * g_z;

                    // Derivative w.r.t. MM atom k
                    int mm_col = n_qm + k;
                    dq_dr_out[row_offset + 3 * mm_col + 0] -= coeff * g_x;
                    dq_dr_out[row_offset + 3 * mm_col + 1] -= coeff * g_y;
                    dq_dr_out[row_offset + 3 * mm_col + 2] -= coeff * g_z;
                }
            }
        }
    }

    // 3. Internal QM Covalent + Self-Consistent Electrostatic Energy & Hellmann-Feynman Forces
    for (int i = 0; i < n_qm; ++i) {
        for (int j = i + 1; j < n_qm; ++j) {
            double dx = qm_coords[3 * i + 0] - qm_coords[3 * j + 0];
            double dy = qm_coords[3 * i + 1] - qm_coords[3 * j + 1];
            double dz = qm_coords[3 * i + 2] - qm_coords[3 * j + 2];
            double r = std::sqrt(dx * dx + dy * dy + dz * dz + 1e-12);

            double dr = r - r0;
            energy += 0.5 * k_harm * dr * dr;
            double f_mag = -k_harm * dr / r;

            // Internal QM-QM Coulomb with polarized charges
            double qq = qm_charges_out[i] * qm_charges_out[j];
            energy += qq / r;
            f_mag += qq / (r * r * r);

            qm_forces_out[3 * i + 0] += f_mag * dx;
            qm_forces_out[3 * i + 1] += f_mag * dy;
            qm_forces_out[3 * i + 2] += f_mag * dz;
            qm_forces_out[3 * j + 0] -= f_mag * dx;
            qm_forces_out[3 * j + 1] -= f_mag * dy;
            qm_forces_out[3 * j + 2] -= f_mag * dz;
        }
    }

    // 4. Direct QM-MM Electrostatic Embedding Energy & Forces (Primary Image)
    for (int i = 0; i < n_qm; ++i) {
        double qi = qm_charges_out[i];
        double xi = qm_coords[3 * i + 0];
        double yi = qm_coords[3 * i + 1];
        double zi = qm_coords[3 * i + 2];

        for (int k = 0; k < n_mm_embed; ++k) {
            double dx = xi - mm_coords[3 * k + 0];
            double dy = yi - mm_coords[3 * k + 1];
            double dz = zi - mm_coords[3 * k + 2];
            double r2 = dx * dx + dy * dy + dz * dz + 1e-12;
            double r = std::sqrt(r2);
            double qq = qi * mm_charges[k];

            energy += qq / r;
            double f_over_r = qq / (r2 * r);

            qm_forces_out[3 * i + 0] += f_over_r * dx;
            qm_forces_out[3 * i + 1] += f_over_r * dy;
            qm_forces_out[3 * i + 2] += f_over_r * dz;

            mm_forces_out[3 * k + 0] -= f_over_r * dx;
            mm_forces_out[3 * k + 1] -= f_over_r * dy;
            mm_forces_out[3 * k + 2] -= f_over_r * dz;
        }
    }

    // Polarization self-energy penalty 0.5 / alpha * sum (q_i - q0_i)^2
    for (int i = 0; i < n_qm; ++i) {
        double dq = qm_charges_out[i] - q0[i];
        energy += 0.5 * (dq * dq) / alpha_pol;
    }

    (void)ctx;
    *qm_energy_out = energy;
}

// ============================================================================
// Templated QM/MM + Long-Range Electrostatics Execution Pipeline
// ============================================================================
template <typename LongRangeSolverT>
void run_qmmm_simulation(MPI_Comm world_comm,
                         const std::string& method_label,
                         qmmm::TriclinicBox& box,
                         qmmm::SystemStorage& sys,
                         size_t& n_local,
                         qmmm::TriclinicQMMMDomain& domain,
                         qmmm::QMMMNeighborList& nlist,
                         LongRangeSolverT& lr_solver,
                         qmmm::DynamicQMMMInterface& qm_interface,
                         double r_vdw,
                         double r_elec,
                         double r_skin,
                         double dt,
                         int n_steps)
{
    int rank = 0;
    MPI_Comm_rank(world_comm, &rank);

    using KernelT = std::remove_cvref_t<decltype(lr_solver.kernel())>;
    qmmm::PeriodicQMMMDecoupler<KernelT> decoupler(lr_solver.kernel(), r_elec);
    qmmm::ChargeResponseGradientCorrector<KernelT> resp_corrector(lr_solver.kernel(), r_elec);

    const double r_halo = std::max(r_vdw, r_elec) + r_skin;
    const double half_skin_sq = (0.5 * r_skin) * (0.5 * r_skin);

    // Initial migration, ghost build, and neighbor list build
    domain.migrate_atoms(sys, n_local, box);
    domain.build_ghosts(sys, n_local, box, r_halo);
    nlist.build(sys, n_local);

    std::vector<qmmm::Vec3> ref_pos(sys.pos.begin(), sys.pos.begin() + n_local);
    std::vector<qmmm::Vec3> vel(n_local, {0.0, 0.0, 0.0});
    std::vector<double> mass(n_local, 39.948);
    std::vector<double> phi_mesh_local;
    std::array<double, 6> virial_vdw{}, virial_sr{}, virial_rec{}, virial_dec{};

    auto evaluate_all_forces = [&](int step) -> double {
        // 1. Dynamic QM SCF Evaluation + Polarized Charge Update (before FFT mesh spread!)
        double e_qm = qm_interface.evaluate_and_update_charges(
            sys, n_local, nlist, box, step, external_qm_engine_evaluate_polarized_cp);

        // Refresh ghost QM charges if any QM atoms sit near subdomain boundaries
        domain.forward_ghost_positions(sys, n_local, box);

        // 2. Zero forces for accumulation
        std::fill(sys.force.begin(), sys.force.end(), qmmm::Vec3{0.0, 0.0, 0.0});

        // 3. Cached Hellmann-Feynman QM + QM->MM embedding forces
        qm_interface.apply_cached_forces(sys, n_local);

        // 4. Short-range LJ (MM-MM and QM-MM; skips QM-QM)
        double e_vdw_local = qmmm::compute_lj_forces_unrolled4(sys, nlist, n_local, r_vdw, virial_vdw);

        // 5. Real-space short-range screened Coulomb (skips QM-QM and embedded QM-MM)
        double e_sr_local = lr_solver.compute_real_space(sys, nlist, n_local, virial_sr);

        // 6. Distributed 3D FFT reciprocal-space electrostatics + inline analytic mesh potential
        double e_rec = lr_solver.compute_reciprocal_space_with_potential(
            sys, n_local, box, virial_rec, phi_mesh_local);

        // 7. Subtract primary-cell QM-QM and embedded QM-MM reciprocal-mesh double counting
        double e_dec = decoupler.apply_correction(
            world_comm, sys, n_local, nlist, box, qm_interface, virial_dec);

        // 8. Charge-response gradient correction: -sum_i phi_i^LR * (dq_i / dR_alpha)
        resp_corrector.apply_response_forces(
            world_comm, sys, n_local, nlist, box, qm_interface, phi_mesh_local);

        // 9. Reverse 6-way MPI sweep: sum ghost forces back onto owning MPI ranks
        domain.reverse_ghost_forces(sys, n_local);

        // 10. Self-energy correction
        double e_self_local = lr_solver.compute_self_energy(sys, n_local);

        double local_sum = e_vdw_local + e_sr_local + e_self_local;
        double global_sum = 0.0;
        MPI_Allreduce(&local_sum, &global_sum, 1, MPI_DOUBLE, MPI_SUM, world_comm);

        return e_qm + global_sum + e_rec + e_dec;
    };

    double e_pot0 = evaluate_all_forces(0);
    if (rank == 0) {
        std::printf("[%s] Step    0 | E_pot = %14.8f\n", method_label.c_str(), e_pot0);
    }

    int rebuild_count = 0;

    for (int step = 1; step <= n_steps; ++step) {
        // Velocity-Verlet Half-Step
        for (size_t i = 0; i < n_local; ++i) {
            double inv_m = 1.0 / mass[i];
            for (int d = 0; d < 3; ++d) {
                vel[i][d] += 0.5 * dt * sys.force[i][d] * inv_m;
                sys.pos[i][d] += dt * vel[i][d];
            }
        }

        // Skin Criterion Check
        double max_disp_sq = 0.0;
        for (size_t i = 0; i < n_local; ++i) {
            double dx = sys.pos[i][0] - ref_pos[i][0];
            double dy = sys.pos[i][1] - ref_pos[i][1];
            double dz = sys.pos[i][2] - ref_pos[i][2];
            max_disp_sq = std::max(max_disp_sq, dx * dx + dy * dy + dz * dz);
        }

        int need_rebuild = (max_disp_sq > half_skin_sq) ? 1 : 0;
        int global_rebuild = 0;
        MPI_Allreduce(&need_rebuild, &global_rebuild, 1, MPI_INT, MPI_MAX, world_comm);

        if (global_rebuild) {
            domain.migrate_atoms(sys, n_local, box);
            domain.build_ghosts(sys, n_local, box, r_halo);
            nlist.build(sys, n_local);
            ref_pos.assign(sys.pos.begin(), sys.pos.begin() + n_local);
            vel.resize(n_local, {0.0, 0.0, 0.0});
            mass.resize(n_local, 39.948);
            ++rebuild_count;
        } else {
            domain.forward_ghost_positions(sys, n_local, box);
            nlist.update_embedding_coords(sys);
        }

        double e_pot = evaluate_all_forces(step);

        // Velocity-Verlet Second Half-Step & Kinetic Energy
        double ke_local = 0.0;
        for (size_t i = 0; i < n_local; ++i) {
            double inv_m = 1.0 / mass[i];
            for (int d = 0; d < 3; ++d) {
                vel[i][d] += 0.5 * dt * sys.force[i][d] * inv_m;
                ke_local += 0.5 * mass[i] * vel[i][d] * vel[i][d];
            }
        }
        double ke_total = 0.0;
        MPI_Allreduce(&ke_local, &ke_total, 1, MPI_DOUBLE, MPI_SUM, world_comm);

        if (rank == 0 && (step % 10 == 0 || step == n_steps)) {
            std::printf("[%s] Step %4d | E_pot = %14.8f | E_kin = %12.8f | E_tot = %14.8f | Rebuilds = %d\n",
                        method_label.c_str(), step, e_pot, ke_total, e_pot + ke_total, rebuild_count);
        }
    }
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    int rank = 0, size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &size);

    // Parse CLI option: --electrostatics esp (default) | --electrostatics pme
    std::string mode = "esp";
    for (int i = 1; i < argc; ++i) {
        if (std::string(argv[i]) == "--electrostatics" && i + 1 < argc) {
            mode = argv[++i];
        }
    }

    // Non-orthogonal triclinic cell H = [a, b, c]
    qmmm::TriclinicBox box(
        qmmm::Vec3{24.0,  0.0,  0.0},
        qmmm::Vec3{ 4.5, 23.5,  0.0},
        qmmm::Vec3{ 3.0, -2.5, 24.0}
    );

    const double r_vdw = 8.5;
    const double r_elec = 10.0;
    const double r_skin = 1.2;
    const double dt = 0.002;
    const int n_steps = 50;

    qmmm::TriclinicQMMMDomain domain(MPI_COMM_WORLD);
    qmmm::QMMMNeighborList nlist(r_vdw, r_elec, r_skin);
    qmmm::DynamicQMMMInterface qm_interface(MPI_COMM_WORLD, /*max_qm_ranks=*/1);

    // Initialize a 3-atom QM solute at the center of the cell + 509 neutral-pair MM solvent atoms
    qmmm::SystemStorage sys;
    size_t n_local = 0;

    if (rank == 0) {
        qmmm::Vec3 qm_center = box.to_cartesian({0.5, 0.5, 0.5});
        std::array<qmmm::Vec3, 3> qm_offsets = {{
            { 0.00,  0.00, 0.00},
            { 0.96,  0.00, 0.00},
            {-0.24,  0.93, 0.00}
        }};

        uint64_t gid = 0;
        for (int q = 0; q < 3; ++q) {
            sys.pos.push_back({qm_center[0] + qm_offsets[q][0],
                               qm_center[1] + qm_offsets[q][1],
                               qm_center[2] + qm_offsets[q][2]});
            sys.force.push_back({0.0, 0.0, 0.0});
            sys.charge.push_back(q == 0 ? -0.40 : 0.20);
            sys.atom_type.push_back(0);
            sys.region.push_back(qmmm::Region::QM);
            sys.global_id.push_back(gid++);
        }

        const int n_grid = 8;
        std::mt19937_64 rng(2026);
        std::uniform_real_distribution<double> jitter(-0.08, 0.08);

        for (int iz = 0; iz < n_grid; ++iz) {
            for (int iy = 0; iy < n_grid; ++iy) {
                for (int ix = 0; ix < n_grid; ++ix) {
                    qmmm::Vec3 s{
                        (ix + 0.5) / n_grid + jitter(rng) / n_grid,
                        (iy + 0.5) / n_grid + jitter(rng) / n_grid,
                        (iz + 0.5) / n_grid + jitter(rng) / n_grid
                    };
                    qmmm::Vec3 r = box.to_cartesian(s);
                    // Skip sites overlapping the QM solute
                    double dx = r[0] - qm_center[0];
                    double dy = r[1] - qm_center[1];
                    double dz = r[2] - qm_center[2];
                    if (dx * dx + dy * dy + dz * dz < 6.25) continue;

                    sys.pos.push_back(r);
                    sys.force.push_back({0.0, 0.0, 0.0});
                    sys.charge.push_back((gid % 2 == 0) ? 0.15 : -0.15);
                    sys.atom_type.push_back(1);
                    sys.region.push_back(qmmm::Region::MM);
                    sys.global_id.push_back(gid++);
                }
            }
        }
        // Enforce exact net neutrality across MM charges
        double q_mm_sum = 0.0;
        size_t n_mm = 0;
        for (size_t i = 0; i < sys.size(); ++i) {
            if (sys.region[i] == qmmm::Region::MM) {
                q_mm_sum += sys.charge[i];
                ++n_mm;
            }
        }
        if (n_mm > 0) {
            double corr = q_mm_sum / static_cast<double>(n_mm);
            for (size_t i = 0; i < sys.size(); ++i) {
                if (sys.region[i] == qmmm::Region::MM) sys.charge[i] -= corr;
            }
        }
        n_local = sys.size();
    }

    if (mode == "pme") {
        // Standard Smooth PME: Gaussian alpha = 0.32 A^-1, B-spline order P = 6, 32^3 mesh
        pme::PMEBSplineSolver pme_solver(
            MPI_COMM_WORLD, r_elec, /*alpha=*/0.32, /*order=*/6, /*nx=*/32, /*ny=*/32, /*nz=*/32);
        run_qmmm_simulation(MPI_COMM_WORLD, "PME-BSpline", box, sys, n_local,
                            domain, nlist, pme_solver, qm_interface,
                            r_vdw, r_elec, r_skin, dt, n_steps);
    } else {
        // ESP Prolate: Compact PSWF window P = 5, bandwidth c = 6.5, compact 24^3 mesh
        esp::ESPProlateSolver esp_solver(
            MPI_COMM_WORLD, r_elec, /*order=*/5, /*c_param=*/6.5, /*nx=*/24, /*ny=*/24, /*nz=*/24);
        run_qmmm_simulation(MPI_COMM_WORLD, "ESP-Prolate", box, sys, n_local,
                            domain, nlist, esp_solver, qm_interface,
                            r_vdw, r_elec, r_skin, dt, n_steps);
    }

    MPI_Finalize();
    return 0;
}
