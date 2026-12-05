#pragma once

#include "qmmm_nlist.hpp"
#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <numeric>
#include <vector>

namespace qmmm {

extern "C" void external_qm_engine_evaluate(int n_qm,
                                            const double* qm_coords,
                                            const int32_t* qm_types,
                                            int n_mm_charges,
                                            const double* mm_coords,
                                            const double* mm_charges,
                                            double* qm_energy_out,
                                            double* qm_forces_out,
                                            double* mm_forces_out);

class TriclinicQMMMDomain {
public:
    explicit TriclinicQMMMDomain(MPI_Comm world_comm = MPI_COMM_WORLD) {
        int size = 1;
        MPI_Comm_size(world_comm, &size);
        dims_ = {0, 0, 0};
        MPI_Dims_create(size, 3, dims_.data());
        std::array<int, 3> periods = {1, 1, 1};
        MPI_Cart_create(world_comm, 3, dims_.data(), periods.data(), 1, &cart_comm_);
        MPI_Comm_rank(cart_comm_, &rank_);
        MPI_Cart_coords(cart_comm_, rank_, 3, coords_.data());

        for (int d = 0; d < 3; ++d) {
            MPI_Cart_shift(cart_comm_, d, 1, &nbr_lo_[d], &nbr_hi_[d]);
            s_min_[d] = static_cast<double>(coords_[d]) / dims_[d];
            s_max_[d] = static_cast<double>(coords_[d] + 1) / dims_[d];
        }
    }

    ~TriclinicQMMMDomain() {
        if (cart_comm_ != MPI_COMM_NULL) {
            MPI_Comm_free(&cart_comm_);
        }
    }

    TriclinicQMMMDomain(const TriclinicQMMMDomain&) = delete;
    TriclinicQMMMDomain& operator=(const TriclinicQMMMDomain&) = delete;

    [[nodiscard]] MPI_Comm comm() const noexcept { return cart_comm_; }
    [[nodiscard]] int rank() const noexcept { return rank_; }
    [[nodiscard]] const std::array<int, 3>& dims() const noexcept { return dims_; }
    [[nodiscard]] const std::array<int, 3>& coords() const noexcept { return coords_; }

    [[nodiscard]] int owner_rank_of_fractional(const Vec3& s) const noexcept {
        std::array<int, 3> c{};
        for (int d = 0; d < 3; ++d) {
            double sw = s[d] - std::floor(s[d]);
            int idx = static_cast<int>(sw * dims_[d]);
            c[d] = std::clamp(idx, 0, dims_[d] - 1);
        }
        int owner = 0;
        MPI_Cart_rank(cart_comm_, c.data(), &owner);
        return owner;
    }

    // Multi-hop 6-way MPI migration for local atoms [0, n_local)
    void migrate_atoms(SystemStorage& sys, size_t& n_local, const TriclinicBox& box) {
        sys.resize(n_local); // Strip old ghosts

        struct PackedAtom {
            Vec3 s;
            Vec3 vel;
            double charge;
            int32_t atom_type;
            uint32_t region;
            uint64_t global_id;
        };

        std::vector<PackedAtom> local(n_local);
        for (size_t i = 0; i < n_local; ++i) {
            Vec3 s = box.to_fractional(sys.pos[i]);
            for (int d = 0; d < 3; ++d) s[d] -= std::floor(s[d]);
            local[i] = {s, sys.vel[i], sys.charge[i], sys.atom_type[i],
                        static_cast<uint32_t>(sys.region[i]), sys.global_id[i]};
        }

        for (int d = 0; d < 3; ++d) {
            if (dims_[d] == 1) continue;
            bool any_moved = true;
            while (any_moved) {
                std::vector<PackedAtom> send_lo, send_hi, keep;
                keep.reserve(local.size());

                for (const auto& a : local) {
                    double sd = a.s[d];
                    double d_lo = sd - s_min_[d];
                    if (d_lo > 0.5) d_lo -= 1.0;
                    if (d_lo < -0.5) d_lo += 1.0;

                    double d_hi = sd - s_max_[d];
                    if (d_hi > 0.5) d_hi -= 1.0;
                    if (d_hi < -0.5) d_hi += 1.0;

                    if (d_lo < 0.0 && std::abs(d_lo) <= std::abs(d_hi)) {
                        send_lo.push_back(a);
                    } else if (d_hi >= 0.0 && d_hi < std::abs(d_lo)) {
                        send_hi.push_back(a);
                    } else {
                        keep.push_back(a);
                    }
                }

                int local_moved = (send_lo.empty() && send_hi.empty()) ? 0 : 1;
                int global_moved = 0;
                MPI_Allreduce(&local_moved, &global_moved, 1, MPI_INT, MPI_SUM, cart_comm_);
                if (global_moved == 0) {
                    any_moved = false;
                    break;
                }

                auto recv_from_hi = exchange_vector(send_lo, nbr_lo_[d], nbr_hi_[d], 100 + d);
                auto recv_from_lo = exchange_vector(send_hi, nbr_hi_[d], nbr_lo_[d], 200 + d);

                keep.insert(keep.end(), recv_from_hi.begin(), recv_from_hi.end());
                keep.insert(keep.end(), recv_from_lo.begin(), recv_from_lo.end());
                local = std::move(keep);
            }
        }

        n_local = local.size();
        sys.resize(n_local);
        for (size_t i = 0; i < n_local; ++i) {
            for (int d = 0; d < 3; ++d) {
                local[i].s[d] = std::clamp(local[i].s[d] - std::floor(local[i].s[d]), 0.0, 1.0 - 1e-15);
            }
            sys.pos[i] = box.to_cartesian(local[i].s);
            sys.vel[i] = local[i].vel;
            sys.charge[i] = local[i].charge;
            sys.atom_type[i] = local[i].atom_type;
            sys.region[i] = static_cast<Region>(local[i].region);
            sys.global_id[i] = local[i].global_id;
        }
    }

    // 6-way staged halo construction with exact triclinic halo thickness
    void build_ghosts(SystemStorage& sys, size_t n_local, double r_halo, const TriclinicBox& box) {
        sys.resize(n_local);
        for (int d = 0; d < 3; ++d) {
            for (int dir = 0; dir < 2; ++dir) {
                stages_[d][dir].send_indices.clear();
                stages_[d][dir].pbc_shift = {0.0, 0.0, 0.0};
                stages_[d][dir].recv_count = 0;
            }
        }

        const Vec3 halo_s = box.fractional_halo(r_halo);

        struct GhostPack {
            Vec3 s;
            double charge;
            int32_t atom_type;
            uint32_t region;
            uint64_t global_id;
        };

        std::vector<Vec3> all_s(n_local);
        for (size_t i = 0; i < n_local; ++i) {
            all_s[i] = box.to_fractional(sys.pos[i]);
        }

        for (int d = 0; d < 3; ++d) {
            const double sub_width = s_max_[d] - s_min_[d];
            const int n_hops = std::max(1, static_cast<int>(std::ceil(halo_s[d] / sub_width)));

            // Multi-hop support stored by flattening into the two directional stage lists
            for (int hop = 0; hop < n_hops; ++hop) {
                const size_t current_count = all_s.size();
                std::vector<GhostPack> send_lo, send_hi;
                std::vector<uint32_t> idx_lo, idx_hi;

                const double pbc_lo_shift = (coords_[d] == 0) ? 1.0 : 0.0;
                const double pbc_hi_shift = (coords_[d] == dims_[d] - 1) ? -1.0 : 0.0;

                for (size_t i = 0; i < current_count; ++i) {
                    const double sd = all_s[i][d];
                    if (sd < s_min_[d] + halo_s[d]) {
                        Vec3 s_shifted = all_s[i];
                        s_shifted[d] += pbc_lo_shift;
                        send_lo.push_back({s_shifted, sys.charge[i], sys.atom_type[i],
                                           static_cast<uint32_t>(sys.region[i]), sys.global_id[i]});
                        idx_lo.push_back(static_cast<uint32_t>(i));
                    }
                    if (sd >= s_max_[d] - halo_s[d]) {
                        Vec3 s_shifted = all_s[i];
                        s_shifted[d] += pbc_hi_shift;
                        send_hi.push_back({s_shifted, sys.charge[i], sys.atom_type[i],
                                           static_cast<uint32_t>(sys.region[i]), sys.global_id[i]});
                        idx_hi.push_back(static_cast<uint32_t>(i));
                    }
                }

                auto recv_from_hi = exchange_vector(send_lo, nbr_lo_[d], nbr_hi_[d], 300 + d * 10 + hop);
                auto recv_from_lo = exchange_vector(send_hi, nbr_hi_[d], nbr_lo_[d], 400 + d * 10 + hop);

                // Record stage mapping (only single-hop fast path stored if n_hops == 1)
                if (hop == 0) {
                    stages_[d][0].send_indices = std::move(idx_lo);
                    stages_[d][0].pbc_shift[d] = pbc_lo_shift;
                    stages_[d][0].recv_count = static_cast<int>(recv_from_hi.size());

                    stages_[d][1].send_indices = std::move(idx_hi);
                    stages_[d][1].pbc_shift[d] = pbc_hi_shift;
                    stages_[d][1].recv_count = static_cast<int>(recv_from_lo.size());
                } else {
                    // Append multi-hop indices
                    stages_[d][0].send_indices.insert(stages_[d][0].send_indices.end(), idx_lo.begin(), idx_lo.end());
                    stages_[d][0].recv_count += static_cast<int>(recv_from_hi.size());
                    stages_[d][1].send_indices.insert(stages_[d][1].send_indices.end(), idx_hi.begin(), idx_hi.end());
                    stages_[d][1].recv_count += static_cast<int>(recv_from_lo.size());
                }

                for (const auto& g : recv_from_hi) {
                    all_s.push_back(g.s);
                    sys.push_back(box.to_cartesian(g.s), {0.0, 0.0, 0.0}, g.charge, g.atom_type,
                                  static_cast<Region>(g.region), g.global_id);
                }
                for (const auto& g : recv_from_lo) {
                    all_s.push_back(g.s);
                    sys.push_back(box.to_cartesian(g.s), {0.0, 0.0, 0.0}, g.charge, g.atom_type,
                                  static_cast<Region>(g.region), g.global_id);
                }
            }
            multi_hop_[d] = (n_hops > 1);
        }
        last_r_halo_ = r_halo;
    }

    // Fast cached-map ghost coordinate update on non-rebuild steps
    void forward_ghost_positions(SystemStorage& sys, size_t n_local, const TriclinicBox& box) {
        if (multi_hop_[0] || multi_hop_[1] || multi_hop_[2]) {
            build_ghosts(sys, n_local, last_r_halo_, box);
            return;
        }

        std::vector<Vec3> all_s(sys.size());
        for (size_t i = 0; i < n_local; ++i) {
            all_s[i] = box.to_fractional(sys.pos[i]);
        }

        size_t cursor = n_local;
        for (int d = 0; d < 3; ++d) {
            std::vector<Vec3> send_lo(stages_[d][0].send_indices.size());
            for (size_t k = 0; k < send_lo.size(); ++k) {
                Vec3 s = all_s[stages_[d][0].send_indices[k]];
                s[d] += stages_[d][0].pbc_shift[d];
                send_lo[k] = s;
            }
            std::vector<Vec3> send_hi(stages_[d][1].send_indices.size());
            for (size_t k = 0; k < send_hi.size(); ++k) {
                Vec3 s = all_s[stages_[d][1].send_indices[k]];
                s[d] += stages_[d][1].pbc_shift[d];
                send_hi[k] = s;
            }

            std::vector<Vec3> recv_hi(stages_[d][0].recv_count);
            std::vector<Vec3> recv_lo(stages_[d][1].recv_count);

            MPI_Sendrecv(send_lo.data(), static_cast<int>(send_lo.size() * sizeof(Vec3)), MPI_BYTE, nbr_lo_[d], 500 + d,
                         recv_hi.data(), static_cast<int>(recv_hi.size() * sizeof(Vec3)), MPI_BYTE, nbr_hi_[d], 500 + d,
                         cart_comm_, MPI_STATUS_IGNORE);
            MPI_Sendrecv(send_hi.data(), static_cast<int>(send_hi.size() * sizeof(Vec3)), MPI_BYTE, nbr_hi_[d], 600 + d,
                         recv_lo.data(), static_cast<int>(recv_lo.size() * sizeof(Vec3)), MPI_BYTE, nbr_lo_[d], 600 + d,
                         cart_comm_, MPI_STATUS_IGNORE);

            for (const auto& s : recv_hi) {
                all_s[cursor] = s;
                sys.pos[cursor] = box.to_cartesian(s);
                ++cursor;
            }
            for (const auto& s : recv_lo) {
                all_s[cursor] = s;
                sys.pos[cursor] = box.to_cartesian(s);
                ++cursor;
            }
        }
    }

    // Reverse 6-way sweep summing Newton's 3rd law ghost forces back onto owning local atoms
    void reverse_ghost_forces(SystemStorage& sys, size_t n_local) const {
        if (multi_hop_[0] || multi_hop_[1] || multi_hop_[2]) {
            // General global-ID reduction fallback for multi-hop extreme skew
            reverse_forces_by_id(sys, n_local);
            return;
        }

        size_t cursor = sys.size();
        for (int d = 2; d >= 0; --d) {
            const int n_lo = stages_[d][1].recv_count;
            const int n_hi = stages_[d][0].recv_count;

            std::vector<Vec3> send_to_lo(n_lo);
            cursor -= n_lo;
            for (int k = 0; k < n_lo; ++k) send_to_lo[k] = sys.force[cursor + k];

            std::vector<Vec3> send_to_hi(n_hi);
            cursor -= n_hi;
            for (int k = 0; k < n_hi; ++k) send_to_hi[k] = sys.force[cursor + k];

            std::vector<Vec3> recv_from_hi(stages_[d][1].send_indices.size());
            std::vector<Vec3> recv_from_lo(stages_[d][0].send_indices.size());

            MPI_Sendrecv(send_to_lo.data(), static_cast<int>(send_to_lo.size() * sizeof(Vec3)), MPI_BYTE, nbr_lo_[d], 700 + d,
                         recv_from_hi.data(), static_cast<int>(recv_from_hi.size() * sizeof(Vec3)), MPI_BYTE, nbr_hi_[d], 700 + d,
                         cart_comm_, MPI_STATUS_IGNORE);
            MPI_Sendrecv(send_to_hi.data(), static_cast<int>(send_to_hi.size() * sizeof(Vec3)), MPI_BYTE, nbr_hi_[d], 800 + d,
                         recv_from_lo.data(), static_cast<int>(recv_from_lo.size() * sizeof(Vec3)), MPI_BYTE, nbr_lo_[d], 800 + d,
                         cart_comm_, MPI_STATUS_IGNORE);

            for (size_t k = 0; k < recv_from_hi.size(); ++k) {
                uint32_t idx = stages_[d][1].send_indices[k];
                for (int c = 0; c < 3; ++c) sys.force[idx][c] += recv_from_hi[k][c];
            }
            for (size_t k = 0; k < recv_from_lo.size(); ++k) {
                uint32_t idx = stages_[d][0].send_indices[k];
                for (int c = 0; c < 3; ++c) sys.force[idx][c] += recv_from_lo[k][c];
            }
        }
    }

    // Standard non-polarized collective QM/MM evaluation helper
    double evaluate_qm_region(SystemStorage& sys,
                              size_t n_local,
                              const QMMMNeighborList& nlist,
                              const TriclinicBox& box) const {
        struct QMPack {
            Vec3 pos;
            int32_t type;
            uint64_t global_id;
            int owner_rank;
            uint32_t local_idx;
        };

        std::vector<QMPack> local_qm;
        for (size_t i = 0; i < n_local; ++i) {
            if (sys.region[i] == Region::QM) {
                local_qm.push_back({sys.pos[i], sys.atom_type[i], sys.global_id[i], rank_, static_cast<uint32_t>(i)});
            }
        }

        auto all_qm = allgather_vector(local_qm);
        if (all_qm.empty()) return 0.0;

        std::sort(all_qm.begin(), all_qm.end(),
                  [](const QMPack& a, const QMPack& b) { return a.global_id < b.global_id; });

        // Unwrap QM coordinates around atom 0 using minimum-image fractional convention
        const Vec3 s0 = box.to_fractional(all_qm[0].pos);
        std::vector<Vec3> qm_coords(all_qm.size());
        std::vector<int32_t> qm_types(all_qm.size());
        for (size_t k = 0; k < all_qm.size(); ++k) {
            Vec3 sk = box.to_fractional(all_qm[k].pos);
            Vec3 ds{sk[0] - s0[0], sk[1] - s0[1], sk[2] - s0[2]};
            for (int d = 0; d < 3; ++d) ds[d] -= std::round(ds[d]);
            qm_coords[k] = box.to_cartesian(Vec3{s0[0] + ds[0], s0[1] + ds[1], s0[2] + ds[2]});
            qm_types[k] = all_qm[k].type;
        }

        // Gather local MM embedding charges
        struct MMPack {
            Vec3 pos;
            double charge;
            uint64_t global_id;
            int source_rank;
            uint32_t source_idx;
        };

        const auto& emb_charges = nlist.qm_embedding_charges();
        const auto& emb_indices = nlist.qm_embedding_indices();
        std::vector<MMPack> local_mm(emb_charges.size());
        for (size_t k = 0; k < emb_charges.size(); ++k) {
            uint32_t idx = emb_indices[k];
            local_mm[k] = {{emb_charges[k].x, emb_charges[k].y, emb_charges[k].z},
                           emb_charges[k].q, sys.global_id[idx], rank_, idx};
        }

        auto all_mm = allgather_vector(local_mm);

        // Deduplicate MM point charges by (global_id, wrapped image around s0)
        struct DeduplicatedMM {
            Vec3 pos;
            double charge;
            uint64_t global_id;
            std::array<int, 3> image;
            int source_rank;
            uint32_t source_idx;
        };

        std::vector<DeduplicatedMM> unique_mm;
        unique_mm.reserve(all_mm.size());
        for (const auto& m : all_mm) {
            Vec3 sm = box.to_fractional(m.pos);
            Vec3 ds{sm[0] - s0[0], sm[1] - s0[1], sm[2] - s0[2]};
            std::array<int, 3> img{};
            for (int d = 0; d < 3; ++d) {
                double shift = std::round(ds[d]);
                ds[d] -= shift;
                img[d] = static_cast<int>(shift);
            }
            Vec3 r_unwrapped = box.to_cartesian(Vec3{s0[0] + ds[0], s0[1] + ds[1], s0[2] + ds[2]});
            unique_mm.push_back({r_unwrapped, m.charge, m.global_id, img, m.source_rank, m.source_idx});
        }

        std::sort(unique_mm.begin(), unique_mm.end(), [](const DeduplicatedMM& a, const DeduplicatedMM& b) {
            if (a.global_id != b.global_id) return a.global_id < b.global_id;
            if (a.image != b.image) return a.image < b.image;
            return a.source_rank < b.source_rank;
        });
        unique_mm.erase(std::unique(unique_mm.begin(), unique_mm.end(),
                                    [](const DeduplicatedMM& a, const DeduplicatedMM& b) {
                                        return a.global_id == b.global_id && a.image == b.image;
                                    }),
                        unique_mm.end());

        std::vector<Vec3> mm_coords(unique_mm.size());
        std::vector<double> mm_q(unique_mm.size());
        for (size_t k = 0; k < unique_mm.size(); ++k) {
            mm_coords[k] = unique_mm[k].pos;
            mm_q[k] = unique_mm[k].charge;
        }

        double qm_energy = 0.0;
        std::vector<Vec3> qm_forces(all_qm.size(), {0.0, 0.0, 0.0});
        std::vector<Vec3> mm_forces(unique_mm.size(), {0.0, 0.0, 0.0});

        external_qm_engine_evaluate(
            static_cast<int>(all_qm.size()),
            qm_coords.empty() ? nullptr : qm_coords[0].data(),
            qm_types.data(),
            static_cast<int>(unique_mm.size()),
            mm_coords.empty() ? nullptr : mm_coords[0].data(),
            mm_q.data(),
            &qm_energy,
            qm_forces.empty() ? nullptr : qm_forces[0].data(),
            mm_forces.empty() ? nullptr : mm_forces[0].data());

        for (size_t k = 0; k < all_qm.size(); ++k) {
            if (all_qm[k].owner_rank == rank_) {
                uint32_t idx = all_qm[k].local_idx;
                for (int d = 0; d < 3; ++d) sys.force[idx][d] += qm_forces[k][d];
            }
        }
        for (size_t k = 0; k < unique_mm.size(); ++k) {
            if (unique_mm[k].source_rank == rank_) {
                uint32_t idx = unique_mm[k].source_idx;
                for (int d = 0; d < 3; ++d) sys.force[idx][d] += mm_forces[k][d];
            }
        }

        return qm_energy;
    }

private:
    struct DirStage {
        std::vector<uint32_t> send_indices;
        Vec3 pbc_shift{0.0, 0.0, 0.0};
        int recv_count = 0;
    };

    MPI_Comm cart_comm_ = MPI_COMM_NULL;
    int rank_ = 0;
    std::array<int, 3> dims_{1, 1, 1};
    std::array<int, 3> coords_{0, 0, 0};
    std::array<int, 3> nbr_lo_{0, 0, 0};
    std::array<int, 3> nbr_hi_{0, 0, 0};
    std::array<double, 3> s_min_{0.0, 0.0, 0.0};
    std::array<double, 3> s_max_{1.0, 1.0, 1.0};
    std::array<std::array<DirStage, 2>, 3> stages_{};
    std::array<bool, 3> multi_hop_{false, false, false};
    double last_r_halo_ = 0.0;

    template <typename T>
    std::vector<T> exchange_vector(const std::vector<T>& send_buf, int dst, int src, int tag) const {
        int send_count = static_cast<int>(send_buf.size());
        int recv_count = 0;
        MPI_Sendrecv(&send_count, 1, MPI_INT, dst, tag,
                     &recv_count, 1, MPI_INT, src, tag,
                     cart_comm_, MPI_STATUS_IGNORE);
        std::vector<T> recv_buf(recv_count);
        MPI_Sendrecv(send_buf.data(), static_cast<int>(send_count * sizeof(T)), MPI_BYTE, dst, tag + 1000,
                     recv_buf.data(), static_cast<int>(recv_count * sizeof(T)), MPI_BYTE, src, tag + 1000,
                     cart_comm_, MPI_STATUS_IGNORE);
        return recv_buf;
    }

    template <typename T>
    std::vector<T> allgather_vector(const std::vector<T>& local) const {
        int nprocs = 1;
        MPI_Comm_size(cart_comm_, &nprocs);
        int local_bytes = static_cast<int>(local.size() * sizeof(T));
        std::vector<int> recv_bytes(nprocs, 0);
        MPI_Allgather(&local_bytes, 1, MPI_INT, recv_bytes.data(), 1, MPI_INT, cart_comm_);

        std::vector<int> displs(nprocs, 0);
        int total_bytes = 0;
        for (int r = 0; r < nprocs; ++r) {
            displs[r] = total_bytes;
            total_bytes += recv_bytes[r];
        }

        std::vector<T> gathered(total_bytes / sizeof(T));
        MPI_Allgatherv(local.data(), local_bytes, MPI_BYTE,
                       gathered.data(), recv_bytes.data(), displs.data(), MPI_BYTE,
                       cart_comm_);
        return gathered;
    }

    void reverse_forces_by_id(SystemStorage& sys, size_t n_local) const {
        struct GhostForceEntry {
            uint64_t global_id;
            Vec3 force;
        };
        std::vector<GhostForceEntry> local_ghost_f;
        for (size_t i = n_local; i < sys.size(); ++i) {
            if (sys.force[i][0] != 0.0 || sys.force[i][1] != 0.0 || sys.force[i][2] != 0.0) {
                local_ghost_f.push_back({sys.global_id[i], sys.force[i]});
            }
        }
        auto all_gf = allgather_vector(local_ghost_f);
        std::sort(all_gf.begin(), all_gf.end(),
                  [](const GhostForceEntry& a, const GhostForceEntry& b) { return a.global_id < b.global_id; });

        for (size_t i = 0; i < n_local; ++i) {
            uint64_t gid = sys.global_id[i];
            auto it = std::lower_bound(all_gf.begin(), all_gf.end(), gid,
                                       [](const GhostForceEntry& e, uint64_t v) { return e.global_id < v; });
            while (it != all_gf.end() && it->global_id == gid) {
                for (int d = 0; d < 3; ++d) sys.force[i][d] += it->force[d];
                ++it;
            }
        }
    }
};

} // namespace qmmm
