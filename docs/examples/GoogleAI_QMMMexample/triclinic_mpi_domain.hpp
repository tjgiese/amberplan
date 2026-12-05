#pragma once

#include "triclinic_md_aligned.hpp"

#include <mpi.h>
#include <array>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <vector>

namespace md {

// 3D Fractional Spatial Domain Decomposition with 6-Way Staged MPI Sweeps
class TriclinicMPIDomain {
public:
    TriclinicMPIDomain(MPI_Comm world_comm, const TriclinicBox& box, double r_list)
        : box_(box), r_list_(r_list) {
        int size = 1;
        MPI_Comm_size(world_comm, &size);

        int dims[3] = {0, 0, 0};
        MPI_Dims_create(size, 3, dims);
        proc_grid_ = {dims[0], dims[1], dims[2]};

        int periods[3] = {1, 1, 1};
        MPI_Cart_create(world_comm, 3, dims, periods, 1, &cart_comm_);
        MPI_Comm_rank(cart_comm_, &rank_);

        int coords[3] = {0, 0, 0};
        MPI_Cart_coords(cart_comm_, rank_, 3, coords);
        proc_coords_ = {coords[0], coords[1], coords[2]};

        for (int d = 0; d < 3; ++d) {
            MPI_Cart_shift(cart_comm_, d, 1, &neighbor_minus_[d], &neighbor_plus_[d]);
            s_min_[d] = static_cast<double>(proc_coords_[d]) / proc_grid_[d];
            s_max_[d] = static_cast<double>(proc_coords_[d] + 1) / proc_grid_[d];
        }
    }

    ~TriclinicMPIDomain() {
        if (cart_comm_ != MPI_COMM_NULL) {
            MPI_Comm_free(&cart_comm_);
        }
    }

    TriclinicMPIDomain(const TriclinicMPIDomain&) = delete;
    TriclinicMPIDomain& operator=(const TriclinicMPIDomain&) = delete;

    [[nodiscard]] MPI_Comm comm() const noexcept { return cart_comm_; }
    [[nodiscard]] int rank() const noexcept { return rank_; }
    [[nodiscard]] const std::array<int, 3>& proc_grid() const noexcept { return proc_grid_; }
    [[nodiscard]] const std::array<int, 3>& proc_coords() const noexcept { return proc_coords_; }
    [[nodiscard]] const std::array<double, 3>& s_min() const noexcept { return s_min_; }
    [[nodiscard]] const std::array<double, 3>& s_max() const noexcept { return s_max_; }

    void update_box(const TriclinicBox& box) noexcept { box_ = box; }

    // Migrates local atoms [0, n_local) that crossed subdomain boundaries in fractional space
    void migrate_atoms(AtomStorage& atoms, size_t& n_local) {
        // Strip any existing ghosts
        atoms.resize(n_local);

        // Convert local Cartesian positions to wrapped fractional coordinates [0, 1)
        std::vector<Vec3> frac(n_local);
        for (size_t i = 0; i < n_local; ++i) {
            Vec3 s = box_.to_fractional({atoms.pos[i].x, atoms.pos[i].y, atoms.pos[i].z});
            for (int d = 0; d < 3; ++d) {
                s[d] -= std::floor(s[d]);
                if (s[d] >= 1.0 || s[d] < 0.0) s[d] = 0.0;
            }
            frac[i] = s;
        }

        // 6-way sweep across dimensions d = 0, 1, 2
        for (int d = 0; d < 3; ++d) {
            const double span = s_max_[d] - s_min_[d];
            const int max_hops = std::max(1, proc_grid_[d]);

            for (int hop = 0; hop < max_hops; ++hop) {
                std::vector<PackedAtom> send_minus, send_plus;
                std::vector<PosType> keep_pos;
                std::vector<Vec3> keep_vel;
                std::vector<uint64_t> keep_id;
                std::vector<Vec3> keep_frac;

                keep_pos.reserve(n_local);
                keep_vel.reserve(n_local);
                keep_id.reserve(n_local);
                keep_frac.reserve(n_local);

                for (size_t i = 0; i < n_local; ++i) {
                    double sd = frac[i][d];
                    double dist_lo = sd - s_min_[d];
                    if (dist_lo < -0.5) dist_lo += 1.0;
                    if (dist_lo > 0.5) dist_lo -= 1.0;

                    if (dist_lo < 0.0) {
                        send_minus.push_back({frac[i], atoms.vel[i], atoms.global_id[i], atoms.pos[i].type});
                    } else if (dist_lo >= span) {
                        send_plus.push_back({frac[i], atoms.vel[i], atoms.global_id[i], atoms.pos[i].type});
                    } else {
                        keep_pos.push_back(atoms.pos[i]);
                        keep_vel.push_back(atoms.vel[i]);
                        keep_id.push_back(atoms.global_id[i]);
                        keep_frac.push_back(frac[i]);
                    }
                }

                std::vector<PackedAtom> recv_from_plus, recv_from_minus;
                exchange_buffers(neighbor_minus_[d], send_minus, neighbor_plus_[d], recv_from_plus, 100 + d);
                exchange_buffers(neighbor_plus_[d], send_plus, neighbor_minus_[d], recv_from_minus, 200 + d);

                int local_moved = static_cast<int>(send_minus.size() + send_plus.size());
                int global_moved = 0;
                MPI_Allreduce(&local_moved, &global_moved, 1, MPI_INT, MPI_SUM, cart_comm_);

                for (const auto& p : recv_from_plus) {
                    keep_frac.push_back(p.s);
                    keep_pos.push_back({0.0, 0.0, 0.0, p.type, 0});
                    keep_vel.push_back(p.vel);
                    keep_id.push_back(p.id);
                }
                for (const auto& p : recv_from_minus) {
                    keep_frac.push_back(p.s);
                    keep_pos.push_back({0.0, 0.0, 0.0, p.type, 0});
                    keep_vel.push_back(p.vel);
                    keep_id.push_back(p.id);
                }

                n_local = keep_pos.size();
                atoms.pos = std::move(keep_pos);
                atoms.vel = std::move(keep_vel);
                atoms.global_id = std::move(keep_id);
                atoms.force.assign(n_local, ForceVec{});
                frac = std::move(keep_frac);

                if (global_moved == 0) break;
            }
        }

        // Convert owned fractional positions back to Cartesian
        for (size_t i = 0; i < n_local; ++i) {
            Vec3 r = box_.to_cartesian(frac[i]);
            atoms.pos[i].x = r.x;
            atoms.pos[i].y = r.y;
            atoms.pos[i].z = r.z;
        }
    }

    // Builds ghost atom layers via 6-way staged sweeps with multi-hop support
    void build_ghosts(AtomStorage& atoms, size_t n_local) {
        atoms.resize(n_local);
        ghost_stages_.clear();

        Vec3 halo = box_.fractional_halo(r_list_);

        // Working list of fractional positions for local + accumulated ghosts
        std::vector<Vec3> all_frac(n_local);
        for (size_t i = 0; i < n_local; ++i) {
            all_frac[i] = box_.to_fractional({atoms.pos[i].x, atoms.pos[i].y, atoms.pos[i].z});
        }

        for (int d = 0; d < 3; ++d) {
            const double span = s_max_[d] - s_min_[d];
            const int n_hops = std::max(1, static_cast<int>(std::ceil(halo[d] / span)));

            for (int hop = 0; hop < n_hops; ++hop) {
                GhostStage stage;
                stage.dim = d;

                const size_t current_count = all_frac.size();
                std::vector<GhostPacket> send_minus, send_plus;

                for (size_t idx = 0; idx < current_count; ++idx) {
                    const Vec3& s = all_frac[idx];
                    // Distance from lower subdomain face
                    if (s[d] - s_min_[d] < halo[d]) {
                        stage.send_minus_indices.push_back(static_cast<uint32_t>(idx));
                        Vec3 s_shifted = s;
                        if (proc_coords_[d] == 0) s_shifted[d] += 1.0;
                        stage.send_minus_shift.push_back(s_shifted[d] - s[d]);
                        send_minus.push_back({s_shifted, atoms.global_id[idx], atoms.pos[idx].type});
                    }
                    // Distance from upper subdomain face
                    if (s_max_[d] - s[d] < halo[d]) {
                        stage.send_plus_indices.push_back(static_cast<uint32_t>(idx));
                        Vec3 s_shifted = s;
                        if (proc_coords_[d] == proc_grid_[d] - 1) s_shifted[d] -= 1.0;
                        stage.send_plus_shift.push_back(s_shifted[d] - s[d]);
                        send_plus.push_back({s_shifted, atoms.global_id[idx], atoms.pos[idx].type});
                    }
                }

                std::vector<GhostPacket> recv_from_plus, recv_from_minus;
                exchange_buffers(neighbor_minus_[d], send_minus, neighbor_plus_[d], recv_from_plus, 300 + d * 10 + hop);
                exchange_buffers(neighbor_plus_[d], send_plus, neighbor_minus_[d], recv_from_minus, 400 + d * 10 + hop);

                stage.recv_from_plus_offset = static_cast<uint32_t>(all_frac.size());
                stage.recv_from_plus_count = static_cast<uint32_t>(recv_from_plus.size());
                for (const auto& g : recv_from_plus) {
                    all_frac.push_back(g.s);
                    Vec3 r = box_.to_cartesian(g.s);
                    atoms.pos.push_back({r.x, r.y, r.z, g.type, 0});
                    atoms.force.push_back(ForceVec{});
                    atoms.vel.push_back(Vec3{});
                    atoms.global_id.push_back(g.id);
                }

                stage.recv_from_minus_offset = static_cast<uint32_t>(all_frac.size());
                stage.recv_from_minus_count = static_cast<uint32_t>(recv_from_minus.size());
                for (const auto& g : recv_from_minus) {
                    all_frac.push_back(g.s);
                    Vec3 r = box_.to_cartesian(g.s);
                    atoms.pos.push_back({r.x, r.y, r.z, g.type, 0});
                    atoms.force.push_back(ForceVec{});
                    atoms.vel.push_back(Vec3{});
                    atoms.global_id.push_back(g.id);
                }

                ghost_stages_.push_back(std::move(stage));
            }
        }
    }

    // Fast coordinate-only ghost update on non-rebuild timesteps using cached communication maps
    void forward_ghost_positions(AtomStorage& atoms, size_t n_local) {
        std::vector<Vec3> all_frac(atoms.size());
        for (size_t i = 0; i < n_local; ++i) {
            all_frac[i] = box_.to_fractional({atoms.pos[i].x, atoms.pos[i].y, atoms.pos[i].z});
        }

        for (const auto& stage : ghost_stages_) {
            const int d = stage.dim;
            std::vector<Vec3> send_minus(stage.send_minus_indices.size());
            for (size_t k = 0; k < send_minus.size(); ++k) {
                Vec3 s = all_frac[stage.send_minus_indices[k]];
                s[d] += stage.send_minus_shift[k];
                send_minus[k] = s;
            }

            std::vector<Vec3> send_plus(stage.send_plus_indices.size());
            for (size_t k = 0; k < send_plus.size(); ++k) {
                Vec3 s = all_frac[stage.send_plus_indices[k]];
                s[d] += stage.send_plus_shift[k];
                send_plus[k] = s;
            }

            std::vector<Vec3> recv_from_plus(stage.recv_from_plus_count);
            std::vector<Vec3> recv_from_minus(stage.recv_from_minus_count);

            exchange_fixed(neighbor_minus_[d], send_minus, neighbor_plus_[d], recv_from_plus, 500 + d);
            exchange_fixed(neighbor_plus_[d], send_plus, neighbor_minus_[d], recv_from_minus, 600 + d);

            for (uint32_t k = 0; k < stage.recv_from_plus_count; ++k) {
                size_t dst = stage.recv_from_plus_offset + k;
                all_frac[dst] = recv_from_plus[k];
                Vec3 r = box_.to_cartesian(recv_from_plus[k]);
                atoms.pos[dst].x = r.x;
                atoms.pos[dst].y = r.y;
                atoms.pos[dst].z = r.z;
            }
            for (uint32_t k = 0; k < stage.recv_from_minus_count; ++k) {
                size_t dst = stage.recv_from_minus_offset + k;
                all_frac[dst] = recv_from_minus[k];
                Vec3 r = box_.to_cartesian(recv_from_minus[k]);
                atoms.pos[dst].x = r.x;
                atoms.pos[dst].y = r.y;
                atoms.pos[dst].z = r.z;
            }
        }
    }

    // Reverse 6-way sweep summing Newton's 3rd law ghost forces back onto owning MPI ranks
    void reverse_ghost_forces(AtomStorage& atoms) {
        for (auto it = ghost_stages_.rbegin(); it != ghost_stages_.rend(); ++it) {
            const auto& stage = *it;
            const int d = stage.dim;

            std::vector<Vec3> send_to_minus(stage.recv_from_minus_count);
            for (uint32_t k = 0; k < stage.recv_from_minus_count; ++k) {
                const auto& f = atoms.force[stage.recv_from_minus_offset + k];
                send_to_minus[k] = {f.fx, f.fy, f.fz};
            }

            std::vector<Vec3> send_to_plus(stage.recv_from_plus_count);
            for (uint32_t k = 0; k < stage.recv_from_plus_count; ++k) {
                const auto& f = atoms.force[stage.recv_from_plus_offset + k];
                send_to_plus[k] = {f.fx, f.fy, f.fz};
            }

            std::vector<Vec3> recv_from_plus(stage.send_plus_indices.size());
            std::vector<Vec3> recv_from_minus(stage.send_minus_indices.size());

            exchange_fixed(neighbor_minus_[d], send_to_minus, neighbor_plus_[d], recv_from_plus, 700 + d);
            exchange_fixed(neighbor_plus_[d], send_to_plus, neighbor_minus_[d], recv_from_minus, 800 + d);

            for (size_t k = 0; k < recv_from_plus.size(); ++k) {
                size_t dst = stage.send_plus_indices[k];
                atoms.force[dst].fx += recv_from_plus[k].x;
                atoms.force[dst].fy += recv_from_plus[k].y;
                atoms.force[dst].fz += recv_from_plus[k].z;
            }
            for (size_t k = 0; k < recv_from_minus.size(); ++k) {
                size_t dst = stage.send_minus_indices[k];
                atoms.force[dst].fx += recv_from_minus[k].x;
                atoms.force[dst].fy += recv_from_minus[k].y;
                atoms.force[dst].fz += recv_from_minus[k].z;
            }
        }
    }

private:
    struct PackedAtom {
        Vec3 s;
        Vec3 vel;
        uint64_t id;
        int32_t type;
    };

    struct GhostPacket {
        Vec3 s;
        uint64_t id;
        int32_t type;
    };

    struct GhostStage {
        int dim = 0;
        std::vector<uint32_t> send_minus_indices;
        std::vector<double> send_minus_shift;
        std::vector<uint32_t> send_plus_indices;
        std::vector<double> send_plus_shift;
        uint32_t recv_from_plus_offset = 0;
        uint32_t recv_from_plus_count = 0;
        uint32_t recv_from_minus_offset = 0;
        uint32_t recv_from_minus_count = 0;
    };

    TriclinicBox box_;
    double r_list_;
    MPI_Comm cart_comm_ = MPI_COMM_NULL;
    int rank_ = 0;
    std::array<int, 3> proc_grid_{1, 1, 1};
    std::array<int, 3> proc_coords_{0, 0, 0};
    std::array<int, 3> neighbor_minus_{0, 0, 0};
    std::array<int, 3> neighbor_plus_{0, 0, 0};
    std::array<double, 3> s_min_{0.0, 0.0, 0.0};
    std::array<double, 3> s_max_{1.0, 1.0, 1.0};
    std::vector<GhostStage> ghost_stages_;

    template <typename T>
    void exchange_buffers(int dst_rank, const std::vector<T>& send_buf,
                          int src_rank, std::vector<T>& recv_buf, int tag) {
        int send_count = static_cast<int>(send_buf.size());
        int recv_count = 0;
        MPI_Sendrecv(&send_count, 1, MPI_INT, dst_rank, tag,
                     &recv_count, 1, MPI_INT, src_rank, tag,
                     cart_comm_, MPI_STATUS_IGNORE);

        recv_buf.resize(recv_count);
        MPI_Sendrecv(send_buf.data(), send_count * static_cast<int>(sizeof(T)), MPI_BYTE, dst_rank, tag + 1,
                     recv_buf.data(), recv_count * static_cast<int>(sizeof(T)), MPI_BYTE, src_rank, tag + 1,
                     cart_comm_, MPI_STATUS_IGNORE);
    }

    template <typename T>
    void exchange_fixed(int dst_rank, const std::vector<T>& send_buf,
                        int src_rank, std::vector<T>& recv_buf, int tag) {
        MPI_Sendrecv(send_buf.data(), static_cast<int>(send_buf.size() * sizeof(T)), MPI_BYTE, dst_rank, tag,
                     recv_buf.data(), static_cast<int>(recv_buf.size() * sizeof(T)), MPI_BYTE, src_rank, tag,
                     cart_comm_, MPI_STATUS_IGNORE);
    }
};

} // namespace md
