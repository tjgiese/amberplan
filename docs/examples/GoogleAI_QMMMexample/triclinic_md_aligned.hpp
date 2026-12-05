#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <numeric>
#include <stdexcept>
#include <vector>

namespace md {

struct Vec3 {
    double x = 0.0, y = 0.0, z = 0.0;

    constexpr Vec3 operator+(const Vec3& o) const noexcept { return {x + o.x, y + o.y, z + o.z}; }
    constexpr Vec3 operator-(const Vec3& o) const noexcept { return {x - o.x, y - o.y, z - o.z}; }
    constexpr Vec3 operator*(double s) const noexcept { return {x * s, y * s, z * s}; }
    constexpr double dot(const Vec3& o) const noexcept { return x * o.x + y * o.y + z * o.z; }
    constexpr double norm_sq() const noexcept { return dot(*this); }
    double norm() const noexcept { return std::sqrt(norm_sq()); }
    constexpr double& operator[](int i) noexcept { return i == 0 ? x : (i == 1 ? y : z); }
    constexpr double operator[](int i) const noexcept { return i == 0 ? x : (i == 1 ? y : z); }
};

// Hot read-only struct during force loop: 32 bytes (2 atoms per 64B cache line)
struct alignas(32) PosType {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    int32_t type = 0;
    int32_t pad = 0;
};
static_assert(sizeof(PosType) == 32);

// Hot read-write struct during force loop: 32 bytes (single cache-line write for Newton's 3rd law)
struct alignas(32) ForceVec {
    double fx = 0.0;
    double fy = 0.0;
    double fz = 0.0;
    double pad = 0.0;
};
static_assert(sizeof(ForceVec) == 32);

// Arbitrary 3x3 Triclinic Cell Matrix H = [a, b, c] (columns are lattice vectors)
struct TriclinicBox {
    std::array<Vec3, 3> H{};
    std::array<Vec3, 3> H_inv{};

    explicit TriclinicBox(const Vec3& a, const Vec3& b, const Vec3& c) { set_vectors(a, b, c); }

    void set_vectors(const Vec3& a, const Vec3& b, const Vec3& c) {
        H = {a, b, c};
        Vec3 bxc{b.y * c.z - b.z * c.y, b.z * c.x - b.x * c.z, b.x * c.y - b.y * c.x};
        double det = a.dot(bxc);
        if (std::abs(det) < 1e-12) throw std::invalid_argument("Singular cell matrix H.");
        double inv_det = 1.0 / det;

        Vec3 cxa{c.y * a.z - c.z * a.y, c.z * a.x - c.x * a.z, c.x * a.y - c.y * a.x};
        Vec3 axb{a.y * b.z - a.z * b.y, a.z * b.x - a.x * b.z, a.x * b.y - a.y * b.x};

        H_inv[0] = Vec3{bxc.x, cxa.x, axb.x} * inv_det;
        H_inv[1] = Vec3{bxc.y, cxa.y, axb.y} * inv_det;
        H_inv[2] = Vec3{bxc.z, cxa.z, axb.z} * inv_det;
    }

    [[nodiscard]] constexpr Vec3 to_fractional(const Vec3& r) const noexcept {
        return H_inv[0] * r.x + H_inv[1] * r.y + H_inv[2] * r.z;
    }

    [[nodiscard]] constexpr Vec3 to_cartesian(const Vec3& s) const noexcept {
        return H[0] * s.x + H[1] * s.y + H[2] * s.z;
    }

    [[nodiscard]] Vec3 fractional_halo(double r_cut) const noexcept {
        Vec3 row0{H_inv[0].x, H_inv[1].x, H_inv[2].x};
        Vec3 row1{H_inv[0].y, H_inv[1].y, H_inv[2].y};
        Vec3 row2{H_inv[0].z, H_inv[1].z, H_inv[2].z};
        return {r_cut * row0.norm(), r_cut * row1.norm(), r_cut * row2.norm()};
    }

    [[nodiscard]] double volume() const noexcept {
        Vec3 bxc{H[1].y * H[2].z - H[1].z * H[2].y,
                 H[1].z * H[2].x - H[1].x * H[2].z,
                 H[1].x * H[2].y - H[1].y * H[2].x};
        return std::abs(H[0].dot(bxc));
    }
};

// Hybrid Container: Hot aligned structs separated from cold metadata
struct AtomStorage {
    std::vector<PosType> pos;         // Hot in force & nlist loops
    std::vector<ForceVec> force;      // Hot in force loop
    std::vector<Vec3> vel;            // Touched only during integration
    std::vector<uint64_t> global_id;  // Cold: touched only during nlist rebuild / MPI

    [[nodiscard]] size_t size() const noexcept { return pos.size(); }

    void resize(size_t n) {
        pos.resize(n);
        force.assign(n, ForceVec{});
        vel.resize(n);
        global_id.resize(n);
    }

    void zero_forces() noexcept {
        std::fill(force.begin(), force.end(), ForceVec{});
    }
};

class TriclinicNeighborList {
public:
    TriclinicNeighborList(double r_cut, double r_skin)
        : r_cut_(r_cut), r_skin_(r_skin), r_list_(r_cut + r_skin), r_list_sq_(r_list_ * r_list_) {
        build_half_shell_stencil();
    }

    // Reorders local atoms [0, n_local) into spatial bins for L1 cache locality,
    // then builds the half-shell Verlet list over [0, n_local) vs [0, n_total).
    void sort_and_build(AtomStorage& atoms, size_t n_local) {
        const size_t n_total = atoms.size();
        offsets_.assign(n_local + 1, 0);
        neighbors_.clear();
        if (n_local == 0) return;

        // 1. Compute Cartesian AABB over all local + ghost atoms
        Vec3 bmin{std::numeric_limits<double>::max(), std::numeric_limits<double>::max(), std::numeric_limits<double>::max()};
        Vec3 bmax{std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest()};

        for (size_t i = 0; i < n_total; ++i) {
            const auto& p = atoms.pos[i];
            bmin.x = std::min(bmin.x, p.x); bmax.x = std::max(bmax.x, p.x);
            bmin.y = std::min(bmin.y, p.y); bmax.y = std::max(bmax.y, p.y);
            bmin.z = std::min(bmin.z, p.z); bmax.z = std::max(bmax.z, p.z);
        }

        constexpr double eps = 1e-6;
        bmin = bmin - Vec3{eps, eps, eps};
        bmax = bmax + Vec3{eps, eps, eps};

        const double target_bin = 0.5 * r_list_;
        const int nx = std::max(1, static_cast<int>(std::ceil((bmax.x - bmin.x) / target_bin)));
        const int ny = std::max(1, static_cast<int>(std::ceil((bmax.y - bmin.y) / target_bin)));
        const int nz = std::max(1, static_cast<int>(std::ceil((bmax.z - bmin.z) / target_bin)));

        const double inv_dx = nx / (bmax.x - bmin.x);
        const double inv_dy = ny / (bmax.y - bmin.y);
        const double inv_dz = nz / (bmax.z - bmin.z);

        auto flat_bin = [&](const PosType& p) -> int {
            int ix = std::clamp(static_cast<int>((p.x - bmin.x) * inv_dx), 0, nx - 1);
            int iy = std::clamp(static_cast<int>((p.y - bmin.y) * inv_dy), 0, ny - 1);
            int iz = std::clamp(static_cast<int>((p.z - bmin.z) * inv_dz), 0, nz - 1);
            return (iz * ny + iy) * nx + ix;
        };

        // 2. Spatially sort local atoms [0, n_local) by cell index
        perm_.resize(n_local);
        std::iota(perm_.begin(), perm_.end(), 0);
        local_bins_.resize(n_local);
        for (size_t i = 0; i < n_local; ++i) local_bins_[i] = flat_bin(atoms.pos[i]);

        std::sort(perm_.begin(), perm_.end(), [&](size_t a, size_t b) {
            return local_bins_[a] < local_bins_[b];
        });
        apply_local_permutation(atoms, n_local);

        // 3. Bin all atoms (local + ghost) into linked-list cells
        const size_t n_bins = static_cast<size_t>(nx) * ny * nz;
        bin_head_.assign(n_bins, -1);
        bin_next_.assign(n_total, -1);
        atom_bin_.resize(n_total);

        for (size_t i = n_total; i-- > 0;) {
            const auto& p = atoms.pos[i];
            int ix = std::clamp(static_cast<int>((p.x - bmin.x) * inv_dx), 0, nx - 1);
            int iy = std::clamp(static_cast<int>((p.y - bmin.y) * inv_dy), 0, ny - 1);
            int iz = std::clamp(static_cast<int>((p.z - bmin.z) * inv_dz), 0, nz - 1);
            int b = (iz * ny + iy) * nx + ix;
            atom_bin_[i] = {ix, iy, iz};
            bin_next_[i] = bin_head_[b];
            bin_head_[b] = static_cast<int>(i);
        }

        // 4. Build Half-Shell Verlet Neighbor List
        neighbors_.reserve(n_local * 64);

        for (size_t i = 0; i < n_local; ++i) {
            offsets_[i] = static_cast<uint32_t>(neighbors_.size());
            const PosType pi = atoms.pos[i];
            const auto [bx, by, bz] = atom_bin_[i];

            for (const auto& [dx, dy, dz] : stencil_) {
                const int jx = bx + dx;
                const int jy = by + dy;
                const int jz = bz + dz;
                if (jx < 0 || jx >= nx || jy < 0 || jy >= ny || jz < 0 || jz >= nz) continue;

                const int b = (jz * ny + jy) * nx + jx;
                for (int j = bin_head_[b]; j != -1; j = bin_next_[j]) {
                    const size_t uj = static_cast<size_t>(j);
                    if (uj == i) continue;
                    if (dx == 0 && dy == 0 && dz == 0 && uj <= i) continue;

                    const PosType pj = atoms.pos[uj];
                    if (uj >= n_local && !strict_coordinate_less(pi, atoms.global_id[i], pj, atoms.global_id[uj])) {
                        continue;
                    }

                    const double rx = pj.x - pi.x;
                    const double ry = pj.y - pi.y;
                    const double rz = pj.z - pi.z;
                    if (rx * rx + ry * ry + rz * rz < r_list_sq_) {
                        neighbors_.push_back(static_cast<uint32_t>(uj));
                    }
                }
            }
        }
        offsets_[n_local] = static_cast<uint32_t>(neighbors_.size());
    }

    [[nodiscard]] const std::vector<uint32_t>& offsets() const noexcept { return offsets_; }
    [[nodiscard]] const std::vector<uint32_t>& neighbors() const noexcept { return neighbors_; }
    [[nodiscard]] double r_cut() const noexcept { return r_cut_; }
    [[nodiscard]] double r_skin() const noexcept { return r_skin_; }

private:
    double r_cut_, r_skin_, r_list_, r_list_sq_;
    std::vector<std::array<int, 3>> stencil_;
    std::vector<int> bin_head_, bin_next_;
    std::vector<std::array<int, 3>> atom_bin_;
    std::vector<uint32_t> offsets_, neighbors_;

    std::vector<size_t> perm_;
    std::vector<int> local_bins_;
    std::vector<PosType> pos_tmp_;
    std::vector<Vec3> vel_tmp_;
    std::vector<uint64_t> id_tmp_;

    void apply_local_permutation(AtomStorage& atoms, size_t n_local) {
        pos_tmp_.resize(n_local);
        vel_tmp_.resize(n_local);
        id_tmp_.resize(n_local);

        for (size_t new_i = 0; new_i < n_local; ++new_i) {
            size_t old_i = perm_[new_i];
            pos_tmp_[new_i] = atoms.pos[old_i];
            vel_tmp_[new_i] = atoms.vel[old_i];
            id_tmp_[new_i] = atoms.global_id[old_i];
        }
        std::copy(pos_tmp_.begin(), pos_tmp_.end(), atoms.pos.begin());
        std::copy(vel_tmp_.begin(), vel_tmp_.end(), atoms.vel.begin());
        std::copy(id_tmp_.begin(), id_tmp_.end(), atoms.global_id.begin());
    }

    void build_half_shell_stencil() {
        stencil_.clear();
        for (int dz = -2; dz <= 2; ++dz) {
            for (int dy = -2; dy <= 2; ++dy) {
                for (int dx = -2; dx <= 2; ++dx) {
                    if (dz > 0 || (dz == 0 && dy > 0) || (dz == 0 && dy == 0 && dx >= 0)) {
                        double min_dx = std::max(0, std::abs(dx) - 1) * 0.5 * r_list_;
                        double min_dy = std::max(0, std::abs(dy) - 1) * 0.5 * r_list_;
                        double min_dz = std::max(0, std::abs(dz) - 1) * 0.5 * r_list_;
                        if (min_dx * min_dx + min_dy * min_dy + min_dz * min_dz < r_list_sq_) {
                            stencil_.push_back({dx, dy, dz});
                        }
                    }
                }
            }
        }
    }

    static constexpr bool strict_coordinate_less(const PosType& a, uint64_t id_a,
                                                 const PosType& b, uint64_t id_b) noexcept {
        constexpr double tol = 1e-12;
        if (std::abs(a.z - b.z) > tol) return a.z < b.z;
        if (std::abs(a.y - b.y) > tol) return a.y < b.y;
        if (std::abs(a.x - b.x) > tol) return a.x < b.x;
        return id_a < id_b;
    }
};

inline double compute_lj_forces_unrolled4(AtomStorage& atoms,
                                          const TriclinicNeighborList& nlist,
                                          size_t n_local,
                                          double r_cut,
                                          std::array<double, 6>& virial_out) noexcept {
    const double r_cut_sq = r_cut * r_cut;
    const auto* __restrict pos = atoms.pos.data();
    auto* __restrict force = atoms.force.data();

    const auto& offsets = nlist.offsets();
    const auto& neighbors = nlist.neighbors();
    const uint32_t* __restrict nlist_ptr = neighbors.data();

    double u_lj = 0.0;
    double wxx = 0.0, wyy = 0.0, wzz = 0.0;
    double wxy = 0.0, wxz = 0.0, wyz = 0.0;

    for (size_t i = 0; i < n_local; ++i) {
        const PosType pi = pos[i];

        double fxi0 = 0.0, fyi0 = 0.0, fzi0 = 0.0;
        double fxi1 = 0.0, fyi1 = 0.0, fzi1 = 0.0;
        double fxi2 = 0.0, fyi2 = 0.0, fzi2 = 0.0;
        double fxi3 = 0.0, fyi3 = 0.0, fzi3 = 0.0;

        const uint32_t begin = offsets[i];
        const uint32_t end = offsets[i + 1];
        uint32_t idx = begin;

        for (; idx + 4 <= end; idx += 4) {
            const uint32_t j0 = nlist_ptr[idx + 0];
            const uint32_t j1 = nlist_ptr[idx + 1];
            const uint32_t j2 = nlist_ptr[idx + 2];
            const uint32_t j3 = nlist_ptr[idx + 3];

            const PosType p0 = pos[j0];
            const PosType p1 = pos[j1];
            const PosType p2 = pos[j2];
            const PosType p3 = pos[j3];

            const double dx0 = pi.x - p0.x, dy0 = pi.y - p0.y, dz0 = pi.z - p0.z;
            const double dx1 = pi.x - p1.x, dy1 = pi.y - p1.y, dz1 = pi.z - p1.z;
            const double dx2 = pi.x - p2.x, dy2 = pi.y - p2.y, dz2 = pi.z - p2.z;
            const double dx3 = pi.x - p3.x, dy3 = pi.y - p3.y, dz3 = pi.z - p3.z;

            const double r2_0 = dx0 * dx0 + dy0 * dy0 + dz0 * dz0;
            const double r2_1 = dx1 * dx1 + dy1 * dy1 + dz1 * dz1;
            const double r2_2 = dx2 * dx2 + dy2 * dy2 + dz2 * dz2;
            const double r2_3 = dx3 * dx3 + dy3 * dy3 + dz3 * dz3;

            const double m0 = (r2_0 < r_cut_sq) ? 1.0 : 0.0;
            const double m1 = (r2_1 < r_cut_sq) ? 1.0 : 0.0;
            const double m2 = (r2_2 < r_cut_sq) ? 1.0 : 0.0;
            const double m3 = (r2_3 < r_cut_sq) ? 1.0 : 0.0;

            const double inv_r2_0 = m0 / r2_0;
            const double inv_r2_1 = m1 / r2_1;
            const double inv_r2_2 = m2 / r2_2;
            const double inv_r2_3 = m3 / r2_3;

            const double inv_r6_0 = inv_r2_0 * inv_r2_0 * inv_r2_0;
            const double inv_r6_1 = inv_r2_1 * inv_r2_1 * inv_r2_1;
            const double inv_r6_2 = inv_r2_2 * inv_r2_2 * inv_r2_2;
            const double inv_r6_3 = inv_r2_3 * inv_r2_3 * inv_r2_3;

            u_lj += 4.0 * (inv_r6_0 * (inv_r6_0 - 1.0) +
                           inv_r6_1 * (inv_r6_1 - 1.0) +
                           inv_r6_2 * (inv_r6_2 - 1.0) +
                           inv_r6_3 * (inv_r6_3 - 1.0));

            const double f0 = 24.0 * inv_r6_0 * (2.0 * inv_r6_0 - 1.0) * inv_r2_0;
            const double f1 = 24.0 * inv_r6_1 * (2.0 * inv_r6_1 - 1.0) * inv_r2_1;
            const double f2 = 24.0 * inv_r6_2 * (2.0 * inv_r6_2 - 1.0) * inv_r2_2;
            const double f3 = 24.0 * inv_r6_3 * (2.0 * inv_r6_3 - 1.0) * inv_r2_3;

            const double fx0 = f0 * dx0, fy0 = f0 * dy0, fz0 = f0 * dz0;
            const double fx1 = f1 * dx1, fy1 = f1 * dy1, fz1 = f1 * dz1;
            const double fx2 = f2 * dx2, fy2 = f2 * dy2, fz2 = f2 * dz2;
            const double fx3 = f3 * dx3, fy3 = f3 * dy3, fz3 = f3 * dz3;

            fxi0 += fx0; fyi0 += fy0; fzi0 += fz0;
            fxi1 += fx1; fyi1 += fy1; fzi1 += fz1;
            fxi2 += fx2; fyi2 += fy2; fzi2 += fz2;
            fxi3 += fx3; fyi3 += fy3; fzi3 += fz3;

            force[j0].fx -= fx0; force[j0].fy -= fy0; force[j0].fz -= fz0;
            force[j1].fx -= fx1; force[j1].fy -= fy1; force[j1].fz -= fz1;
            force[j2].fx -= fx2; force[j2].fy -= fy2; force[j2].fz -= fz2;
            force[j3].fx -= fx3; force[j3].fy -= fy3; force[j3].fz -= fz3;

            wxx += dx0 * fx0 + dx1 * fx1 + dx2 * fx2 + dx3 * fx3;
            wyy += dy0 * fy0 + dy1 * fy1 + dy2 * fy2 + dy3 * fy3;
            wzz += dz0 * fz0 + dz1 * fz1 + dz2 * fz2 + dz3 * fz3;
            wxy += dx0 * fy0 + dx1 * fy1 + dx2 * fy2 + dx3 * fy3;
            wxz += dx0 * fz0 + dx1 * fz1 + dx2 * fz2 + dx3 * fz3;
            wyz += dy0 * fz0 + dy1 * fz1 + dy2 * fz2 + dy3 * fz3;
        }

        for (; idx < end; ++idx) {
            const uint32_t j = nlist_ptr[idx];
            const PosType pj = pos[j];

            const double dx = pi.x - pj.x;
            const double dy = pi.y - pj.y;
            const double dz = pi.z - pj.z;
            const double r2 = dx * dx + dy * dy + dz * dz;

            if (r2 < r_cut_sq) {
                const double inv_r2 = 1.0 / r2;
                const double inv_r6 = inv_r2 * inv_r2 * inv_r2;
                u_lj += 4.0 * inv_r6 * (inv_r6 - 1.0);
                const double f = 24.0 * inv_r6 * (2.0 * inv_r6 - 1.0) * inv_r2;

                const double fx = f * dx, fy = f * dy, fz = f * dz;
                fxi0 += fx; fyi0 += fy; fzi0 += fz;
                force[j].fx -= fx; force[j].fy -= fy; force[j].fz -= fz;

                wxx += dx * fx; wyy += dy * fy; wzz += dz * fz;
                wxy += dx * fy; wxz += dx * fz; wyz += dy * fz;
            }
        }

        force[i].fx += (fxi0 + fxi1) + (fxi2 + fxi3);
        force[i].fy += (fyi0 + fyi1) + (fyi2 + fyi3);
        force[i].fz += (fzi0 + fzi1) + (fzi2 + fzi3);
    }

    virial_out = {wxx, wyy, wzz, wxy, wxz, wyz};
    return u_lj;
}

} // namespace md
