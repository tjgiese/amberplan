#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iomanip>
#include <iostream>
#include <random>
#include <vector>

#include "triclinic_md_aligned.hpp"
#include "triclinic_mpi_domain.hpp"

// Exact O(N^2) minimum-image periodic reference energy & forces for Step 0 validation
static double compute_exact_lj_reference(const std::vector<md::PosType>& global_pos,
                                         const md::TriclinicBox& box,
                                         double r_cut,
                                         std::vector<md::ForceVec>& ref_forces) {
    const size_t N = global_pos.size();
    const double r_cut_sq = r_cut * r_cut;
    ref_forces.assign(N, md::ForceVec{});
    double total_pe = 0.0;

    // Search periodic image shells [-1, 0, 1]^3 (sufficient when r_cut < 0.5 * min perpendicular cell width)
    for (size_t i = 0; i < N; ++i) {
        for (size_t j = i + 1; j < N; ++j) {
            for (int iz = -1; iz <= 1; ++iz) {
                for (int iy = -1; iy <= 1; ++iy) {
                    for (int ix = -1; ix <= 1; ++ix) {
                        md::Vec3 shift = box.to_cartesian(md::Vec3{static_cast<double>(ix),
                                                                   static_cast<double>(iy),
                                                                   static_cast<double>(iz)});
                        double dx = global_pos[i].x - (global_pos[j].x + shift.x);
                        double dy = global_pos[i].y - (global_pos[j].y + shift.y);
                        double dz = global_pos[i].z - (global_pos[j].z + shift.z);
                        double r2 = dx * dx + dy * dy + dz * dz;

                        if (r2 < r_cut_sq) {
                            double inv_r2 = 1.0 / r2;
                            double inv_r6 = inv_r2 * inv_r2 * inv_r2;
                            double pe = 4.0 * inv_r6 * (inv_r6 - 1.0);
                            double f = 24.0 * inv_r6 * (2.0 * inv_r6 - 1.0) * inv_r2;

                            total_pe += pe;
                            ref_forces[i].fx += f * dx;
                            ref_forces[i].fy += f * dy;
                            ref_forces[i].fz += f * dz;
                            ref_forces[j].fx -= f * dx;
                            ref_forces[j].fy -= f * dy;
                            ref_forces[j].fz -= f * dz;
                        }
                    }
                }
            }
        }
    }
    return total_pe;
}

static double compute_local_lj_energy(const md::AtomStorage& atoms,
                                      const md::TriclinicNeighborList& nlist,
                                      size_t n_local,
                                      double r_cut) {
    const double r_cut_sq = r_cut * r_cut;
    const auto& offsets = nlist.offsets();
    const auto& neighbors = nlist.neighbors();
    double pe = 0.0;

    for (size_t i = 0; i < n_local; ++i) {
        const auto& pi = atoms.pos[i];
        for (uint32_t idx = offsets[i]; idx < offsets[i + 1]; ++idx) {
            const uint32_t j = neighbors[idx];
            const auto& pj = atoms.pos[j];
            double dx = pi.x - pj.x;
            double dy = pi.y - pj.y;
            double dz = pi.z - pj.z;
            double r2 = dx * dx + dy * dy + dz * dz;
            if (r2 < r_cut_sq) {
                double inv_r2 = 1.0 / r2;
                double inv_r6 = inv_r2 * inv_r2 * inv_r2;
                pe += 4.0 * inv_r6 * (inv_r6 - 1.0);
            }
        }
    }
    return pe;
}

int main(int argc, char** argv) {
    MPI_Init(&argc, &argv);

    int world_rank = 0, world_size = 1;
    MPI_Comm_rank(MPI_COMM_WORLD, &world_rank);
    MPI_Comm_size(MPI_COMM_WORLD, &world_size);

    // Non-orthogonal triclinic cell vectors H = [a, b, c] (reduced LJ units)
    const int n_cells = 6; // 6x6x6 FCC lattice = 864 atoms
    const double lat = 1.65;
    const double L = n_cells * lat;
    md::TriclinicBox box(
        md::Vec3{L, 0.0, 0.0},
        md::Vec3{0.28 * L, 0.96 * L, 0.0},
        md::Vec3{0.22 * L, 0.19 * L, 0.95 * L}
    );

    const double r_cut = 2.5;
    const double r_skin = 0.45;
    const double dt = 0.002;
    const int n_steps = 100;

    md::TriclinicMPIDomain domain(MPI_COMM_WORLD, box, r_cut + r_skin);
    md::TriclinicNeighborList nlist(r_cut, r_skin);
    md::AtomStorage atoms;

    // Generate FCC crystal with thermal jitter on rank 0, then migrate to owning MPI subdomains
    std::vector<md::PosType> global_init_pos;
    if (world_rank == 0) {
        std::mt19937_64 rng(42);
        std::uniform_real_distribution<double> jitter(-0.04, 0.04);
        std::normal_distribution<double> vel_dist(0.0, 0.8);

        const std::array<md::Vec3, 4> fcc_basis{{
            {0.0, 0.0, 0.0},
            {0.5, 0.5, 0.0},
            {0.5, 0.0, 0.5},
            {0.0, 0.5, 0.5}
        }};

        uint64_t gid = 0;
        md::Vec3 v_cm{0.0, 0.0, 0.0};
        for (int iz = 0; iz < n_cells; ++iz) {
            for (int iy = 0; iy < n_cells; ++iy) {
                for (int ix = 0; ix < n_cells; ++ix) {
                    for (const auto& b : fcc_basis) {
                        md::Vec3 s{
                            (ix + b.x) / n_cells,
                            (iy + b.y) / n_cells,
                            (iz + b.z) / n_cells
                        };
                        md::Vec3 r = box.to_cartesian(s);
                        r.x += jitter(rng);
                        r.y += jitter(rng);
                        r.z += jitter(rng);

                        // Wrap back into primary fractional cell [0, 1)^3
                        md::Vec3 sw = box.to_fractional(r);
                        sw.x -= std::floor(sw.x);
                        sw.y -= std::floor(sw.y);
                        sw.z -= std::floor(sw.z);
                        r = box.to_cartesian(sw);

                        md::PosType p{r.x, r.y, r.z, 0, 0};
                        md::Vec3 v{vel_dist(rng), vel_dist(rng), vel_dist(rng)};
                        v_cm = v_cm + v;

                        atoms.pos.push_back(p);
                        atoms.force.push_back(md::ForceVec{});
                        atoms.vel.push_back(v);
                        atoms.global_id.push_back(gid++);
                        global_init_pos.push_back(p);
                    }
                }
            }
        }

        // Remove center-of-mass drift
        const double inv_n = 1.0 / static_cast<double>(atoms.size());
        v_cm = v_cm * inv_n;
        for (auto& v : atoms.vel) v = v - v_cm;
    }

    size_t n_local = atoms.size();
    domain.migrate_atoms(atoms, n_local);
    domain.build_ghosts(atoms, n_local);
    nlist.sort_and_build(atoms, n_local);

    // Cache positions at last rebuild for skin displacement check
    std::vector<md::PosType> pos_at_rebuild(atoms.pos.begin(), atoms.pos.begin() + n_local);

    // Step 0 force evaluation
    atoms.zero_forces();
    std::array<double, 6> local_virial{};
    md::compute_lj_forces_unrolled4(atoms, nlist, n_local, r_cut, local_virial);
    domain.reverse_ghost_forces(atoms, n_local);

    double local_pe = compute_local_lj_energy(atoms, nlist, n_local, r_cut);
    double global_pe = 0.0;
    MPI_Allreduce(&local_pe, &global_pe, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    // Validate Step 0 energy & per-atom forces against exact O(N^2) reference on rank 0
    {
        int local_cnt = static_cast<int>(n_local);
        std::vector<int> counts(world_size, 0), displs(world_size, 0);
        MPI_Gather(&local_cnt, 1, MPI_INT, counts.data(), 1, MPI_INT, 0, MPI_COMM_WORLD);

        int total_gathered = 0;
        if (world_rank == 0) {
            for (int r = 0; r < world_size; ++r) {
                displs[r] = total_gathered;
                total_gathered += counts[r];
            }
        }

        std::vector<uint64_t> gathered_ids(total_gathered);
        std::vector<double> local_f_flat(3 * n_local), gathered_f_flat(3 * total_gathered);
        std::vector<int> f_counts(world_size, 0), f_displs(world_size, 0);

        for (size_t i = 0; i < n_local; ++i) {
            local_f_flat[3 * i + 0] = atoms.force[i].fx;
            local_f_flat[3 * i + 1] = atoms.force[i].fy;
            local_f_flat[3 * i + 2] = atoms.force[i].fz;
        }
        if (world_rank == 0) {
            for (int r = 0; r < world_size; ++r) {
                f_counts[r] = 3 * counts[r];
                f_displs[r] = 3 * displs[r];
            }
        }

        MPI_Gatherv(atoms.global_id.data(), local_cnt, MPI_UINT64_T,
                    gathered_ids.data(), counts.data(), displs.data(), MPI_UINT64_T,
                    0, MPI_COMM_WORLD);
        MPI_Gatherv(local_f_flat.data(), 3 * local_cnt, MPI_DOUBLE,
                    gathered_f_flat.data(), f_counts.data(), f_displs.data(), MPI_DOUBLE,
                    0, MPI_COMM_WORLD);

        if (world_rank == 0) {
            std::vector<md::ForceVec> ref_forces;
            double ref_pe = compute_exact_lj_reference(global_init_pos, box, r_cut, ref_forces);
            double max_f_err = 0.0;
            for (int k = 0; k < total_gathered; ++k) {
                uint64_t gid = gathered_ids[k];
                double ex = std::abs(gathered_f_flat[3 * k + 0] - ref_forces[gid].fx);
                double ey = std::abs(gathered_f_flat[3 * k + 1] - ref_forces[gid].fy);
                double ez = std::abs(gathered_f_flat[3 * k + 2] - ref_forces[gid].fz);
                max_f_err = std::max({max_f_err, ex, ey, ez});
            }
            std::cout << std::scientific << std::setprecision(6)
                      << "[Step 0 Validation] PE_mpi = " << global_pe
                      << " | PE_exact = " << ref_pe
                      << " | |dPE| = " << std::abs(global_pe - ref_pe)
                      << " | max|dF| = " << max_f_err << "\n";
        }
    }

    // Velocity-Verlet NVE integration loop with skin-triggered neighbor list rebuilds
    int rebuild_count = 1;
    double e0 = 0.0;

    for (int step = 1; step <= n_steps; ++step) {
        // Half-step velocity & full-step position update
        double max_disp_sq = 0.0;
        for (size_t i = 0; i < n_local; ++i) {
            atoms.vel[i].x += 0.5 * dt * atoms.force[i].fx;
            atoms.vel[i].y += 0.5 * dt * atoms.force[i].fy;
            atoms.vel[i].z += 0.5 * dt * atoms.force[i].fz;

            atoms.pos[i].x += dt * atoms.vel[i].x;
            atoms.pos[i].y += dt * atoms.vel[i].y;
            atoms.pos[i].z += dt * atoms.vel[i].z;

            double dx = atoms.pos[i].x - pos_at_rebuild[i].x;
            double dy = atoms.pos[i].y - pos_at_rebuild[i].y;
            double dz = atoms.pos[i].z - pos_at_rebuild[i].z;
            max_disp_sq = std::max(max_disp_sq, dx * dx + dy * dy + dz * dz);
        }

        // Skin criterion check across all MPI ranks
        double global_max_disp_sq = 0.0;
        MPI_Allreduce(&max_disp_sq, &global_max_disp_sq, 1, MPI_DOUBLE, MPI_MAX, MPI_COMM_WORLD);

        if (std::sqrt(global_max_disp_sq) > 0.5 * r_skin) {
            domain.migrate_atoms(atoms, n_local);
            domain.build_ghosts(atoms, n_local);
            nlist.sort_and_build(atoms, n_local);
            pos_at_rebuild.assign(atoms.pos.begin(), atoms.pos.begin() + n_local);
            ++rebuild_count;
        } else {
            domain.forward_ghost_positions(atoms, n_local);
        }

        // Compute short-range LJ forces & reverse-sum ghost forces
        atoms.zero_forces();
        md::compute_lj_forces_unrolled4(atoms, nlist, n_local, r_cut, local_virial);
        domain.reverse_ghost_forces(atoms, n_local);

        // Second half-step velocity update & kinetic energy
        double local_ke = 0.0;
        for (size_t i = 0; i < n_local; ++i) {
            atoms.vel[i].x += 0.5 * dt * atoms.force[i].fx;
            atoms.vel[i].y += 0.5 * dt * atoms.force[i].fy;
            atoms.vel[i].z += 0.5 * dt * atoms.force[i].fz;
            local_ke += 0.5 * (atoms.vel[i].x * atoms.vel[i].x +
                               atoms.vel[i].y * atoms.vel[i].y +
                               atoms.vel[i].z * atoms.vel[i].z);
        }

        if (step == 1 || step % 25 == 0) {
            local_pe = compute_local_lj_energy(atoms, nlist, n_local, r_cut);
            double global_ke = 0.0;
            MPI_Allreduce(&local_pe, &global_pe, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            MPI_Allreduce(&local_ke, &global_ke, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
            double total_e = global_pe + global_ke;
            if (step == 1) e0 = total_e;

            if (world_rank == 0) {
                std::cout << std::fixed << std::setprecision(6)
                          << "Step " << std::setw(3) << step
                          << " | PE = " << std::setw(12) << global_pe
                          << " | KE = " << std::setw(10) << global_ke
                          << " | Etot = " << std::setw(12) << total_e
                          << " | dE = " << std::scientific << std::setprecision(2) << (total_e - e0)
                          << " | Rebuilds = " << rebuild_count << "\n";
            }
        }
    }

    MPI_Finalize();
    return 0;
}
