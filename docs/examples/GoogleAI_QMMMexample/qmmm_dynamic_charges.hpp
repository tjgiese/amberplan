#pragma once

#include <mpi.h>
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <stdexcept>
#include <unordered_map>
#include <vector>

#include "qmmm_nlist.hpp"
#include "qmmm_mpi_driver.hpp"

namespace qmmm {

struct QMEngineContext {
    MPI_Comm qm_comm;
    int qm_rank;
    int qm_size;
    int64_t step;
    double box_H[9]; // Column-major 3x3 lattice vectors [a, b, c]
};

// ABI-stable C interface for external QM engines (C, C++, Fortran, Python ctypes)
// Computes QM energy, QM nuclear forces, MM embedding forces, SCF partial charges (qm_charges_out),
// and optional coupled-perturbed charge-response Jacobian dq_i / dR_alpha (dq_dr_out).
extern "C" void external_qm_engine_evaluate_polarized_cp(
    const QMEngineContext* ctx,
    int n_qm,
    const double* qm_coords,      // [3 * n_qm] contiguous [[x,y,z], ...]
    const int32_t* qm_types,      // [n_qm]
    int n_mm,
    const double* mm_coords,      // [3 * n_mm] contiguous [[x,y,z], ...]
    const double* mm_charges,     // [n_mm]
    double* qm_energy_out,        // scalar output
    double* qm_forces_out,        // [3 * n_qm] output
    double* mm_forces_out,        // [3 * n_mm] output
    double* qm_charges_out,       // [n_qm] converged SCF partial charges
    double* dq_dr_out             // [n_qm * 3 * (n_qm + n_mm)] dq_i / dR_alpha (nullable)
);

class DynamicQMMMInterface {
public:
    DynamicQMMMInterface(MPI_Comm world_comm, int max_qm_ranks = 1)
        : world_comm_(world_comm), max_qm_ranks_(std::max(1, max_qm_ranks)) {
        MPI_Comm_rank(world_comm_, &world_rank_);
        MPI_Comm_size(world_comm_, &world_size_);

        int active_ranks = std::min(world_size_, max_qm_ranks_);
        int color = (world_rank_ < active_ranks) ? 0 : MPI_UNDEFINED;
        MPI_Comm_split(world_comm_, color, world_rank_, &qm_comm_);

        if (qm_comm_ != MPI_COMM_NULL) {
            MPI_Comm_rank(qm_comm_, &qm_rank_);
            MPI_Comm_size(qm_comm_, &qm_size_);
        }
    }

    ~DynamicQMMMInterface() {
        if (qm_comm_ != MPI_COMM_NULL) {
            MPI_Comm_free(&qm_comm_);
        }
    }

    DynamicQMMMInterface(const DynamicQMMMInterface&) = delete;
    DynamicQMMMInterface& operator=(const DynamicQMMMInterface&) = delete;

    // 1. Gathers distributed QM nuclei and deduplicated MM embedding charges across ranks,
    // 2. Runs external QM SCF solver on qm_comm_,
    // 3. Broadcasts converged SCF partial charges (and optional dq/dR Jacobian) to all ranks,
    // 4. Updates sys.charge[i] on local AND ghost QM atoms before ESP/PME mesh spreading.
    double evaluate_and_update_charges(SystemStorage& sys,
                                       size_t n_local,
                                       const QMMMNeighborList& nlist,
                                       const TriclinicBox& box,
                                       int64_t step,
                                       bool compute_response_jacobian = true) {
        const size_t n_total = sys.size();

        // --- A. Gather local QM atoms across all MM ranks ---
        struct PackedQM {
            uint64_t gid;
            int32_t type;
            int32_t pad;
            double x, y, z;
            double q;
        };

        std::vector<PackedQM> local_qm;
        local_qm_indices_.clear();
        for (size_t i = 0; i < n_local; ++i) {
            if (sys.region[i] == Region::QM) {
                local_qm.push_back({sys.global_id[i], sys.atom_type[i], 0,
                                    sys.pos[i][0], sys.pos[i][1], sys.pos[i][2], sys.charge[i]});
                local_qm_indices_.push_back(i);
            }
        }

        int local_qm_bytes = static_cast<int>(local_qm.size() * sizeof(PackedQM));
        std::vector<int> qm_counts(world_size_, 0), qm_displs(world_size_, 0);
        MPI_Allgather(&local_qm_bytes, 1, MPI_INT, qm_counts.data(), 1, MPI_INT, world_comm_);

        int total_qm_bytes = 0;
        for (int r = 0; r < world_size_; ++r) {
            qm_displs[r] = total_qm_bytes;
            total_qm_bytes += qm_counts[r];
        }

        const int n_qm = total_qm_bytes / static_cast<int>(sizeof(PackedQM));
        last_n_qm_ = static_cast<size_t>(n_qm);
        last_qm_gids_.clear();
        last_qm_coords_.clear();
        last_mm_coords_.clear();
        last_mm_local_indices_.clear();
        last_dq_dr_.clear();

        if (n_qm == 0) {
            cached_qm_energy_ = 0.0;
            cached_qm_forces_.clear();
            cached_mm_forces_.clear();
            return 0.0;
        }

        std::vector<PackedQM> all_qm(n_qm);
        MPI_Allgatherv(local_qm.data(), local_qm_bytes, MPI_BYTE,
                       all_qm.data(), qm_counts.data(), qm_displs.data(), MPI_BYTE, world_comm_);

        std::sort(all_qm.begin(), all_qm.end(), [](const PackedQM& a, const PackedQM& b) {
            return a.gid < b.gid;
        });

        // Unwrap QM region into a single contiguous periodic image anchored at all_qm[0]
        Vec3 anchor{all_qm[0].x, all_qm[0].y, all_qm[0].z};
        Vec3 s_anchor = box.to_fractional(anchor);

        last_qm_gids_.resize(n_qm);
        last_qm_coords_.resize(n_qm);
        std::vector<int32_t> qm_types(n_qm);

        for (int k = 0; k < n_qm; ++k) {
            Vec3 r{all_qm[k].x, all_qm[k].y, all_qm[k].z};
            Vec3 ds = box.to_fractional(r) - s_anchor;
            for (int d = 0; d < 3; ++d) ds[d] -= std::round(ds[d]);
            Vec3 r_unwrapped = anchor + box.to_cartesian(ds);

            last_qm_gids_[k] = all_qm[k].gid;
            last_qm_coords_[k] = r_unwrapped;
            qm_types[k] = all_qm[k].type;
        }

        // Compute unwrapped QM centroid for consistent periodic unwrapping of MM embedding charges
        Vec3 qm_centroid{0.0, 0.0, 0.0};
        for (int k = 0; k < n_qm; ++k) {
            for (int d = 0; d < 3; ++d) qm_centroid[d] += last_qm_coords_[k][d];
        }
        for (int d = 0; d < 3; ++d) qm_centroid[d] /= static_cast<double>(n_qm);
        Vec3 s_centroid = box.to_fractional(qm_centroid);

        // --- B. Gather and deduplicate MM embedding point charges across ranks ---
        struct PackedMM {
            uint64_t gid;
            int32_t img_x, img_y, img_z;
            int32_t pad;
            double x, y, z;
            double q;
        };

        const auto& emb_charges = nlist.qm_embedding_charges();
        const auto& emb_indices = nlist.qm_embedding_indices();

        std::vector<PackedMM> local_mm;
        local_mm.reserve(emb_charges.size());
        for (size_t idx = 0; idx < emb_charges.size(); ++idx) {
            uint32_t u = emb_indices[idx];
            Vec3 r{emb_charges[idx].x, emb_charges[idx].y, emb_charges[idx].z};
            Vec3 ds = box.to_fractional(r) - s_centroid;
            int32_t ix = static_cast<int32_t>(std::round(ds[0]));
            int32_t iy = static_cast<int32_t>(std::round(ds[1]));
            int32_t iz = static_cast<int32_t>(std::round(ds[2]));
            for (int d = 0; d < 3; ++d) ds[d] -= std::round(ds[d]);
            Vec3 r_unwrapped = qm_centroid + box.to_cartesian(ds);

            local_mm.push_back({sys.global_id[u], ix, iy, iz, 0,
                                r_unwrapped[0], r_unwrapped[1], r_unwrapped[2], emb_charges[idx].q});
        }

        int local_mm_bytes = static_cast<int>(local_mm.size() * sizeof(PackedMM));
        std::vector<int> mm_counts(world_size_, 0), mm_displs(world_size_, 0);
        MPI_Allgather(&local_mm_bytes, 1, MPI_INT, mm_counts.data(), 1, MPI_INT, world_comm_);

        int total_mm_bytes = 0;
        for (int r = 0; r < world_size_; ++r) {
            mm_displs[r] = total_mm_bytes;
            total_mm_bytes += mm_counts[r];
        }

        const int raw_mm_count = total_mm_bytes / static_cast<int>(sizeof(PackedMM));
        std::vector<PackedMM> all_mm(raw_mm_count);
        if (total_mm_bytes > 0) {
            MPI_Allgatherv(local_mm.data(), local_mm_bytes, MPI_BYTE,
                           all_mm.data(), mm_counts.data(), mm_displs.data(), MPI_BYTE, world_comm_);
        }

        // Sort and deduplicate by (gid, img_x, img_y, img_z) so MM charges near subdomain boundaries appear once
        std::sort(all_mm.begin(), all_mm.end(), [](const PackedMM& a, const PackedMM& b) {
            if (a.gid != b.gid) return a.gid < b.gid;
            if (a.img_x != b.img_x) return a.img_x < b.img_x;
            if (a.img_y != b.img_y) return a.img_y < b.img_y;
            return a.img_z < b.img_z;
        });

        std::vector<PackedMM> unique_mm;
        unique_mm.reserve(all_mm.size());
        for (const auto& item : all_mm) {
            if (unique_mm.empty() ||
                unique_mm.back().gid != item.gid ||
                unique_mm.back().img_x != item.img_x ||
                unique_mm.back().img_y != item.img_y ||
                unique_mm.back().img_z != item.img_z) {
                unique_mm.push_back(item);
            }
        }

        const int n_mm = static_cast<int>(unique_mm.size());
        last_n_mm_ = static_cast<size_t>(n_mm);

        last_mm_coords_.resize(n_mm);
        std::vector<double> mm_q(n_mm);
        for (int m = 0; m < n_mm; ++m) {
            last_mm_coords_[m] = {unique_mm[m].x, unique_mm[m].y, unique_mm[m].z};
            mm_q[m] = unique_mm[m].q;
        }

        // Map unique MM embedding slot m -> local/ghost atom index in sys on this rank
        std::unordered_map<uint64_t, std::vector<size_t>> gid_to_sys_indices;
        gid_to_sys_indices.reserve(n_total);
        for (size_t idx = 0; idx < n_total; ++idx) {
            if (sys.region[idx] == Region::MM) {
                gid_to_sys_indices[sys.global_id[idx]].push_back(idx);
            }
        }

        last_mm_local_indices_.assign(n_mm, -1);
        for (int m = 0; m < n_mm; ++m) {
            auto it = gid_to_sys_indices.find(unique_mm[m].gid);
            if (it == gid_to_sys_indices.end()) continue;
            // Match exact periodic image if multiple ghost images of the same gid exist on this rank
            double best_d2 = 1e-8;
            for (size_t candidate : it->second) {
                Vec3 ds = box.to_fractional(sys.pos[candidate]) - s_centroid;
                for (int d = 0; d < 3; ++d) ds[d] -= std::round(ds[d]);
                Vec3 r_cand = qm_centroid + box.to_cartesian(ds);
                double dx = r_cand[0] - last_mm_coords_[m][0];
                double dy = r_cand[1] - last_mm_coords_[m][1];
                double dz = r_cand[2] - last_mm_coords_[m][2];
                double d2 = dx * dx + dy * dy + dz * dz;
                if (d2 < best_d2) {
                    best_d2 = d2;
                    last_mm_local_indices_[m] = static_cast<int32_t>(candidate);
                }
            }
        }

        // --- C. Execute external QM solver on qm_comm_ ---
        cached_qm_energy_ = 0.0;
        cached_qm_forces_.assign(n_qm, Vec3{0.0, 0.0, 0.0});
        cached_mm_forces_.assign(n_mm, Vec3{0.0, 0.0, 0.0});
        std::vector<double> new_qm_charges(n_qm, 0.0);

        const size_t n_total_qm_mm = static_cast<size_t>(n_qm + n_mm);
        if (compute_response_jacobian) {
            last_dq_dr_.assign(static_cast<size_t>(n_qm) * 3 * n_total_qm_mm, 0.0);
        }

        if (qm_comm_ != MPI_COMM_NULL) {
            QMEngineContext ctx{};
            ctx.qm_comm = qm_comm_;
            ctx.qm_rank = qm_rank_;
            ctx.qm_size = qm_size_;
            ctx.step = step;
            for (int c = 0; c < 3; ++c) {
                ctx.box_H[3 * c + 0] = box.H[c][0];
                ctx.box_H[3 * c + 1] = box.H[c][1];
                ctx.box_H[3 * c + 2] = box.H[c][2];
            }

            external_qm_engine_evaluate_polarized_cp(
                &ctx,
                n_qm,
                last_qm_coords_[0].data(),
                qm_types.data(),
                n_mm,
                n_mm > 0 ? last_mm_coords_[0].data() : nullptr,
                n_mm > 0 ? mm_q.data() : nullptr,
                &cached_qm_energy_,
                cached_qm_forces_[0].data(),
                n_mm > 0 ? cached_mm_forces_[0].data() : nullptr,
                new_qm_charges.data(),
                compute_response_jacobian ? last_dq_dr_.data() : nullptr
            );
        }

        // --- D. Broadcast QM energy, forces, SCF charges, and Jacobian from rank 0 to all MM ranks ---
        MPI_Bcast(&cached_qm_energy_, 1, MPI_DOUBLE, 0, world_comm_);
        MPI_Bcast(cached_qm_forces_[0].data(), 3 * n_qm, MPI_DOUBLE, 0, world_comm_);
        if (n_mm > 0) {
            MPI_Bcast(cached_mm_forces_[0].data(), 3 * n_mm, MPI_DOUBLE, 0, world_comm_);
        }
        MPI_Bcast(new_qm_charges.data(), n_qm, MPI_DOUBLE, 0, world_comm_);
        if (compute_response_jacobian && !last_dq_dr_.empty()) {
            MPI_Bcast(last_dq_dr_.data(), static_cast<int>(last_dq_dr_.size()), MPI_DOUBLE, 0, world_comm_);
        }

        // --- E. Update sys.charge[i] on all local AND ghost QM atoms on every rank ---
        std::unordered_map<uint64_t, double> qm_gid_to_charge;
        qm_gid_to_charge.reserve(n_qm);
        for (int k = 0; k < n_qm; ++k) {
            qm_gid_to_charge[last_qm_gids_[k]] = new_qm_charges[k];
        }

        for (size_t idx = 0; idx < n_total; ++idx) {
            if (sys.region[idx] == Region::QM) {
                auto it = qm_gid_to_charge.find(sys.global_id[idx]);
                if (it != qm_gid_to_charge.end()) {
                    sys.charge[idx] = it->second;
                }
            }
        }

        return cached_qm_energy_;
    }

    // Adds cached QM nuclear forces (to local QM atoms) and QM->MM electrostatic forces
    // (to local/ghost MM embedding atoms; call domain.reverse_ghost_forces() afterward).
    void apply_cached_forces(SystemStorage& sys, size_t n_local) const noexcept {
        if (last_n_qm_ == 0) return;

        // 1. Apply QM nuclear forces to local QM atoms
        for (size_t idx : local_qm_indices_) {
            uint64_t gid = sys.global_id[idx];
            auto it = std::lower_bound(last_qm_gids_.begin(), last_qm_gids_.end(), gid);
            if (it != last_qm_gids_.end() && *it == gid) {
                size_t k = static_cast<size_t>(std::distance(last_qm_gids_.begin(), it));
                sys.force[idx][0] += cached_qm_forces_[k][0];
                sys.force[idx][1] += cached_qm_forces_[k][1];
                sys.force[idx][2] += cached_qm_forces_[k][2];
            }
        }

        // 2. Apply QM->MM forces onto matching local or ghost MM atoms on this rank
        // (Deduped: each unique MM embedding atom is assigned to at most one rank's local/ghost entry
        //  if local, or accumulated via ghost entry if rank owns the ghost; to avoid duplicate addition
        //  across multiple ranks holding the same ghost, only add if atom is local OR if no rank owns it locally
        //  within the unwrapped cluster—here we scatter onto local if owned locally, else primary ghost rank).
        for (size_t m = 0; m < last_n_mm_; ++m) {
            int32_t sys_idx = last_mm_local_indices_[m];
            if (sys_idx >= 0 && static_cast<size_t>(sys_idx) < n_local) {
                sys.force[sys_idx][0] += cached_mm_forces_[m][0];
                sys.force[sys_idx][1] += cached_mm_forces_[m][1];
                sys.force[sys_idx][2] += cached_mm_forces_[m][2];
            }
        }
    }

    // Accessors used by ChargeResponseGradientCorrector
    [[nodiscard]] size_t last_n_qm() const noexcept { return last_n_qm_; }
    [[nodiscard]] size_t last_n_mm() const noexcept { return last_n_mm_; }
    [[nodiscard]] const std::vector<uint64_t>& last_qm_gids() const noexcept { return last_qm_gids_; }
    [[nodiscard]] const std::vector<Vec3>& last_qm_coords() const noexcept { return last_qm_coords_; }
    [[nodiscard]] const std::vector<Vec3>& last_mm_coords() const noexcept { return last_mm_coords_; }
    [[nodiscard]] const std::vector<int32_t>& last_mm_local_indices() const noexcept { return last_mm_local_indices_; }
    [[nodiscard]] const std::vector<double>& last_dq_dr() const noexcept { return last_dq_dr_; }

private:
    MPI_Comm world_comm_;
    MPI_Comm qm_comm_ = MPI_COMM_NULL;
    int world_rank_ = 0, world_size_ = 1;
    int qm_rank_ = 0, qm_size_ = 1;
    int max_qm_ranks_ = 1;

    size_t last_n_qm_ = 0;
    size_t last_n_mm_ = 0;
    double cached_qm_energy_ = 0.0;

    std::vector<size_t> local_qm_indices_;
    std::vector<uint64_t> last_qm_gids_;
    std::vector<Vec3> last_qm_coords_;
    std::vector<Vec3> last_mm_coords_;
    std::vector<int32_t> last_mm_local_indices_;
    std::vector<Vec3> cached_qm_forces_;
    std::vector<Vec3> cached_mm_forces_;
    std::vector<double> last_dq_dr_;
};

} // namespace qmmm
