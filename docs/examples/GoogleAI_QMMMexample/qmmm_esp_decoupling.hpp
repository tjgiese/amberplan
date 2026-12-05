#pragma once

#include "qmmm_nlist.hpp"
#include "qmmm_mpi_driver.hpp"

#include <mpi.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <concepts>
#include <cstdint>
#include <unordered_set>
#include <vector>

namespace qmmm {

// C++20 concept matching both esp::ProlateKernel and pme::BSplinePMEKernel
template <typename K>
concept ScreeningKernel = requires(const K& k, double r, double& f_sr, double& df_sr_dr) {
    { k.eval_sr(r, f_sr, df_sr_dr) } -> std::same_as<void>;
    { k.self_energy_coeff() } -> std::convertible_to<double>;
};

// Analytically removes periodic reciprocal-mesh double counting for:
//   1. Primary-cell QM-QM pairs (already treated by the QM Hamiltonian)
//   2. Primary-cell embedded QM-MM pairs within r_elec (already treated by QM point-charge embedding)
// Works seamlessly with both ESP Prolate and Smooth B-Spline PME kernels.
template <ScreeningKernel KernelT>
class PeriodicQMMMDecoupler {
public:
    PeriodicQMMMDecoupler(const KernelT& kernel, double r_elec)
        : kernel_(kernel), r_elec_(r_elec), r_elec_sq_(r_elec * r_elec) {}

    // Subtracts E_mesh(r) = q_i * q_j * (1 - f_sr(r)) / r and its exact analytical forces + 6-component virial.
    // Must be called AFTER reciprocal-space mesh evaluation and BEFORE domain.reverse_ghost_forces().
    double apply_correction(SystemStorage& sys,
                            size_t n_local,
                            const QMMMNeighborList& nlist,
                            const TriclinicBox& box,
                            std::array<double, 6>& virial_corr,
                            MPI_Comm comm = MPI_COMM_WORLD) const {
        virial_corr.fill(0.0);

        // 1. Gather all primary-cell QM atoms across ranks into a coherent unwrapped frame
        struct QMSite {
            Vec3 pos;
            double charge;
            uint64_t global_id;
        };

        std::vector<double> local_qm_buf;
        for (size_t i = 0; i < n_local; ++i) {
            if (sys.region[i] == Region::QM) {
                local_qm_buf.push_back(sys.pos[i][0]);
                local_qm_buf.push_back(sys.pos[i][1]);
                local_qm_buf.push_back(sys.pos[i][2]);
                local_qm_buf.push_back(sys.charge[i]);
                local_qm_buf.push_back(static_cast<double>(sys.global_id[i]));
            }
        }

        int nprocs = 1, rank = 0;
        MPI_Comm_size(comm, &nprocs);
        MPI_Comm_rank(comm, &rank);

        int local_count = static_cast<int>(local_qm_buf.size());
        std::vector<int> counts(nprocs, 0), displs(nprocs, 0);
        MPI_Allgather(&local_count, 1, MPI_INT, counts.data(), 1, MPI_INT, comm);

        int total_doubles = 0;
        for (int p = 0; p < nprocs; ++p) {
            displs[p] = total_doubles;
            total_doubles += counts[p];
        }

        std::vector<double> global_qm_buf(total_doubles);
        MPI_Allgatherv(local_qm_buf.data(), local_count, MPI_DOUBLE,
                       global_qm_buf.data(), counts.data(), displs.data(), MPI_DOUBLE, comm);

        const size_t n_qm = total_doubles / 5;
        if (n_qm == 0) return 0.0;

        std::vector<QMSite> qm_sites(n_qm);
        for (size_t a = 0; a < n_qm; ++a) {
            qm_sites[a] = QMSite{
                {global_qm_buf[5 * a + 0], global_qm_buf[5 * a + 1], global_qm_buf[5 * a + 2]},
                global_qm_buf[5 * a + 3],
                static_cast<uint64_t>(global_qm_buf[5 * a + 4])
            };
        }

        std::sort(qm_sites.begin(), qm_sites.end(),
                  [](const QMSite& a, const QMSite& b) { return a.global_id < b.global_id; });

        // Unwrap QM coordinates around qm_sites[0] using minimum-image in fractional space
        const Vec3 s_ref = box.to_fractional(qm_sites[0].pos);
        for (size_t a = 1; a < n_qm; ++a) {
            Vec3 ds = box.to_fractional(qm_sites[a].pos);
            for (int d = 0; d < 3; ++d) {
                ds[d] -= s_ref[d];
                ds[d] -= std::round(ds[d]);
            }
            qm_sites[a].pos = qm_sites[0].pos + box.to_cartesian(ds);
        }

        double local_e_corr = 0.0;
        double wxx = 0.0, wyy = 0.0, wzz = 0.0;
        double wxy = 0.0, wxz = 0.0, wyz = 0.0;

        // 2. Subtract primary-cell QM-QM mesh double counting (evaluated on rank 0, forces applied on owning ranks)
        for (size_t a = 0; a < n_qm; ++a) {
            for (size_t b = a + 1; b < n_qm; ++b) {
                const double dx = qm_sites[a].pos[0] - qm_sites[b].pos[0];
                const double dy = qm_sites[a].pos[1] - qm_sites[b].pos[1];
                const double dz = qm_sites[a].pos[2] - qm_sites[b].pos[2];
                const double r2 = dx * dx + dy * dy + dz * dz;
                if (r2 < 1e-24) continue;

                const double r = std::sqrt(r2);
                const double inv_r = 1.0 / r;
                double f_sr = 0.0, df_sr_dr = 0.0;
                kernel_.eval_sr(r, f_sr, df_sr_dr);

                // Mesh contribution is V_mesh = q_a * q_b * (1 - f_sr(r)) / r
                const double qq = qm_sites[a].charge * qm_sites[b].charge;
                const double one_minus_fsr = 1.0 - f_sr;

                if (rank == 0) {
                    local_e_corr -= qq * one_minus_fsr * inv_r;
                }

                // F_mesh(a<-b) = -dV_mesh/dr * (r_ab / r)
                // dV_mesh/dr = qq * [ -df_sr_dr / r - (1 - f_sr) / r^2 ]
                // Subtracting F_mesh gives F_corr(a<-b) = +dV_mesh/dr * (r_ab / r)
                const double f_over_r = qq * (-df_sr_dr * inv_r - one_minus_fsr * inv_r * inv_r) * inv_r;
                const double fx = f_over_r * dx;
                const double fy = f_over_r * dy;
                const double fz = f_over_r * dz;

                // Apply force corrections to local QM atoms matching global_id
                for (size_t i = 0; i < n_local; ++i) {
                    if (sys.region[i] == Region::QM) {
                        if (sys.global_id[i] == qm_sites[a].global_id) {
                            sys.force[i][0] += fx;
                            sys.force[i][1] += fy;
                            sys.force[i][2] += fz;
                        } else if (sys.global_id[i] == qm_sites[b].global_id) {
                            sys.force[i][0] -= fx;
                            sys.force[i][1] -= fy;
                            sys.force[i][2] -= fz;
                        }
                    }
                }

                if (rank == 0) {
                    wxx += dx * fx; wyy += dy * fy; wzz += dz * fz;
                    wxy += dx * fy; wxz += dx * fz; wyz += dy * fz;
                }
            }
        }

        // 3. Subtract primary-cell embedded QM-MM mesh double counting
        // Each rank iterates over its own local QM atoms [0, n_local) against all local + ghost MM atoms
        // within r_elec (matching the exact embedding set passed to the QM solver).
        for (size_t i = 0; i < n_local; ++i) {
            if (sys.region[i] != Region::QM) continue;
            const Vec3 pi = sys.pos[i];
            const double qi = sys.charge[i];

            for (uint32_t uj : nlist.qm_embedding_indices()) {
                if (sys.region[uj] != Region::MM) continue;
                const Vec3 pj = sys.pos[uj];
                const double dx = pi[0] - pj[0];
                const double dy = pi[1] - pj[1];
                const double dz = pi[2] - pj[2];
                const double r2 = dx * dx + dy * dy + dz * dz;

                if (r2 < r_elec_sq_ && r2 > 1e-24) {
                    const double r = std::sqrt(r2);
                    const double inv_r = 1.0 / r;
                    double f_sr = 0.0, df_sr_dr = 0.0;
                    kernel_.eval_sr(r, f_sr, df_sr_dr);

                    const double qq = qi * sys.charge[uj];
                    const double one_minus_fsr = 1.0 - f_sr;

                    local_e_corr -= qq * one_minus_fsr * inv_r;

                    const double f_over_r = qq * (-df_sr_dr * inv_r - one_minus_fsr * inv_r * inv_r) * inv_r;
                    const double fx = f_over_r * dx;
                    const double fy = f_over_r * dy;
                    const double fz = f_over_r * dz;

                    // Force on local QM atom i
                    sys.force[i][0] += fx;
                    sys.force[i][1] += fy;
                    sys.force[i][2] += fz;

                    // Equal-and-opposite force on MM atom uj (may be ghost; summed back in reverse_ghost_forces)
                    sys.force[uj][0] -= fx;
                    sys.force[uj][1] -= fy;
                    sys.force[uj][2] -= fz;

                    wxx += dx * fx; wyy += dy * fy; wzz += dz * fz;
                    wxy += dx * fy; wxz += dx * fz; wyz += dy * fz;
                }
            }
        }

        double global_e_corr = 0.0;
        MPI_Allreduce(&local_e_corr, &global_e_corr, 1, MPI_DOUBLE, MPI_SUM, comm);

        std::array<double, 6> local_v{wxx, wyy, wzz, wxy, wxz, wyz};
        MPI_Allreduce(local_v.data(), virial_corr.data(), 6, MPI_DOUBLE, MPI_SUM, comm);

        return global_e_corr;
    }

private:
    const KernelT& kernel_;
    double r_elec_;
    double r_elec_sq_;
};

} // namespace qmmm
