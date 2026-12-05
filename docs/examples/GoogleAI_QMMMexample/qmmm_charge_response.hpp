#pragma once

#include "qmmm_nlist.hpp"
#include "qmmm_esp_decoupling.hpp"
#include "qmmm_dynamic_charges.hpp"
#include <mpi.h>
#include <vector>
#include <array>
#include <cmath>
#include <cstdint>
#include <algorithm>
#include <unordered_map>

namespace qmmm {

// Computes the exact analytical charge-response gradient correction when QM partial charges
// fluctuate with nuclear coordinates:
//   F_alpha^resp = - sum_{i in QM} phi_i^LR * (dq_i / dR_alpha)
// where phi_i^LR is the outer-environment reciprocal electrostatic potential at QM atom i
// (interpolated analytically from the ESP/PME mesh minus the self-potential and decoupled
// primary-cell QM-QM / embedded QM-MM mesh potentials).
//
// Templated on any ScreeningKernel (esp::ProlateKernel or pme::BSplinePMEKernel).
template <ScreeningKernel KernelT>
class ChargeResponseGradientCorrector {
public:
    ChargeResponseGradientCorrector(const KernelT& kernel, double r_elec, double coulomb_const = 1.0)
        : kernel_(kernel), r_elec_(r_elec), r_elec_sq_(r_elec * r_elec), coulomb_const_(coulomb_const) {}

    // Applies the charge-response forces onto local QM atoms and local/ghost MM embedding atoms.
    // Must be called AFTER reciprocal-space potential interpolation and BEFORE reverse_ghost_forces().
    void apply_response_forces(SystemStorage& sys,
                               size_t n_local,
                               const TriclinicBox& box,
                               const DynamicQMMMInterface& qm_interface,
                               const std::vector<double>& phi_mesh_local,
                               const std::vector<double>& dq_dr_qm_global,
                               const std::vector<double>& dq_dr_mm_gathered,
                               MPI_Comm comm) const {
        const auto& global_qm_ids = qm_interface.global_qm_ids();
        const size_t n_qm = global_qm_ids.size();
        if (n_qm == 0) return;

        // 1. Collect per-QM-atom mesh potential phi_i^mesh across all MPI ranks
        std::vector<double> phi_mesh_qm_local(n_qm, 0.0);
        for (size_t i = 0; i < n_local; ++i) {
            if (sys.region[i] == Region::QM) {
                auto it = std::lower_bound(global_qm_ids.begin(), global_qm_ids.end(), sys.global_id[i]);
                if (it != global_qm_ids.end() && *it == sys.global_id[i]) {
                    size_t idx = static_cast<size_t>(std::distance(global_qm_ids.begin(), it));
                    phi_mesh_qm_local[idx] = phi_mesh_local[i];
                }
            }
        }

        std::vector<double> phi_mesh_qm(n_qm, 0.0);
        MPI_Allreduce(phi_mesh_qm_local.data(), phi_mesh_qm.data(), static_cast<int>(n_qm),
                      MPI_DOUBLE, MPI_SUM, comm);

        // 2. Subtract double-counted self-potential and decoupled primary-cell mesh potentials
        //    so phi_LR[i] represents strictly the long-range periodic environment potential.
        const auto& qm_coords = qm_interface.global_qm_coords();
        const auto& qm_charges = qm_interface.global_qm_charges();
        const auto& mm_charges = qm_interface.gathered_mm_charges();
        const size_t n_mm = mm_charges.size();

        const double self_coeff = kernel_.self_energy_coeff();
        std::vector<double> phi_lr(n_qm, 0.0);

        for (size_t a = 0; a < n_qm; ++a) {
            // Self-potential subtraction: dE_self / dq_a = -2 * self_coeff * coulomb_const * q_a
            double phi = phi_mesh_qm[a] + 2.0 * coulomb_const_ * self_coeff * qm_charges[a];

            // Subtract primary-cell QM-QM mesh potential (already included in QM Hamiltonian)
            for (size_t b = 0; b < n_qm; ++b) {
                if (a == b) continue;
                Vec3 dr = minimum_image_dr(qm_coords[a], qm_coords[b], box);
                double r = std::sqrt(dr[0] * dr[0] + dr[1] * dr[1] + dr[2] * dr[2]);
                if (r > 1e-12) {
                    double f_sr = 0.0, df_sr_dr = 0.0;
                    kernel_.eval_sr(r, f_sr, df_sr_dr);
                    double v_mesh_unit = coulomb_const_ * (1.0 - f_sr) / r;
                    phi -= qm_charges[b] * v_mesh_unit;
                }
            }

            // Subtract embedded QM-MM mesh potential (already included in QM external field)
            for (size_t k = 0; k < n_mm; ++k) {
                double dx = qm_coords[a][0] - mm_charges[k].x;
                double dy = qm_coords[a][1] - mm_charges[k].y;
                double dz = qm_coords[a][2] - mm_charges[k].z;
                double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 > 1e-24 && r2 < r_elec_sq_) {
                    double r = std::sqrt(r2);
                    double f_sr = 0.0, df_sr_dr = 0.0;
                    kernel_.eval_sr(r, f_sr, df_sr_dr);
                    double v_mesh_unit = coulomb_const_ * (1.0 - f_sr) / r;
                    phi -= mm_charges[k].q * v_mesh_unit;
                }
            }

            phi_lr[a] = phi;
        }

        // 3. Contract F_alpha^resp = - sum_{a in QM} phi_LR[a] * (dq_a / dR_alpha)
        //    Layout of dq_dr_qm_global: [n_qm][n_qm * 3] (row a = derivatives of q_a wrt all QM coords)
        if (dq_dr_qm_global.size() == n_qm * n_qm * 3) {
            for (size_t i = 0; i < n_local; ++i) {
                if (sys.region[i] != Region::QM) continue;
                auto it = std::lower_bound(global_qm_ids.begin(), global_qm_ids.end(), sys.global_id[i]);
                if (it == global_qm_ids.end() || *it != sys.global_id[i]) continue;
                size_t alpha = static_cast<size_t>(std::distance(global_qm_ids.begin(), it));

                double fx = 0.0, fy = 0.0, fz = 0.0;
                for (size_t a = 0; a < n_qm; ++a) {
                    const size_t base = (a * n_qm + alpha) * 3;
                    fx -= phi_lr[a] * dq_dr_qm_global[base + 0];
                    fy -= phi_lr[a] * dq_dr_qm_global[base + 1];
                    fz -= phi_lr[a] * dq_dr_qm_global[base + 2];
                }
                sys.force[i][0] += fx;
                sys.force[i][1] += fy;
                sys.force[i][2] += fz;
            }
        }

        // 4. Contract response forces onto MM embedding atoms and map back to local/ghost indices
        //    Layout of dq_dr_mm_gathered: [n_qm][n_mm * 3]
        if (n_mm > 0 && dq_dr_mm_gathered.size() == n_qm * n_mm * 3) {
            // Map local + ghost atoms by global_id for O(1) force scatter
            std::unordered_map<uint64_t, std::vector<size_t>> id_to_indices;
            id_to_indices.reserve(sys.size());
            for (size_t idx = 0; idx < sys.size(); ++idx) {
                if (sys.region[idx] == Region::MM) {
                    id_to_indices[sys.global_id[idx]].push_back(idx);
                }
            }

            const auto& gathered_mm_ids = qm_interface.gathered_mm_global_ids();
            for (size_t k = 0; k < n_mm; ++k) {
                double fx = 0.0, fy = 0.0, fz = 0.0;
                for (size_t a = 0; a < n_qm; ++a) {
                    const size_t base = (a * n_mm + k) * 3;
                    fx -= phi_lr[a] * dq_dr_mm_gathered[base + 0];
                    fy -= phi_lr[a] * dq_dr_mm_gathered[base + 1];
                    fz -= phi_lr[a] * dq_dr_mm_gathered[base + 2];
                }

                // Match the gathered MM image to this rank's local or ghost copy
                auto map_it = id_to_indices.find(gathered_mm_ids[k]);
                if (map_it != id_to_indices.end()) {
                    for (size_t target_idx : map_it->second) {
                        double dx = sys.pos[target_idx][0] - mm_charges[k].x;
                        double dy = sys.pos[target_idx][1] - mm_charges[k].y;
                        double dz = sys.pos[target_idx][2] - mm_charges[k].z;
                        if (dx * dx + dy * dy + dz * dz < 1e-16) {
                            sys.force[target_idx][0] += fx;
                            sys.force[target_idx][1] += fy;
                            sys.force[target_idx][2] += fz;
                            break;
                        }
                    }
                }
            }
        }
    }

private:
    const KernelT& kernel_;
    double r_elec_;
    double r_elec_sq_;
    double coulomb_const_;

    static Vec3 minimum_image_dr(const Vec3& r1, const Vec3& r2, const TriclinicBox& box) noexcept {
        Vec3 dr{r1[0] - r2[0], r1[1] - r2[1], r1[2] - r2[2]};
        Vec3 ds = box.to_fractional(dr);
        for (int d = 0; d < 3; ++d) {
            ds[d] -= std::round(ds[d]);
        }
        return box.to_cartesian(ds);
    }
};

} // namespace qmmm
