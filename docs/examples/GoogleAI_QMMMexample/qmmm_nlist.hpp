#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace qmmm {

using Vec3 = std::array<double, 3>;

enum class Region : uint8_t {
    MM = 0,
    QM = 1
};

struct PointCharge {
    double x = 0.0;
    double y = 0.0;
    double z = 0.0;
    double q = 0.0;
};

struct TriclinicBox {
    std::array<Vec3, 3> H{};
    std::array<Vec3, 3> H_inv{};

    TriclinicBox() {
        set_vectors({1.0, 0.0, 0.0}, {0.0, 1.0, 0.0}, {0.0, 0.0, 1.0});
    }

    TriclinicBox(const Vec3& a, const Vec3& b, const Vec3& c) {
        set_vectors(a, b, c);
    }

    void set_vectors(const Vec3& a, const Vec3& b, const Vec3& c) {
        H = {a, b, c};
        Vec3 bxc{
            b[1] * c[2] - b[2] * c[1],
            b[2] * c[0] - b[0] * c[2],
            b[0] * c[1] - b[1] * c[0]
        };
        const double det = a[0] * bxc[0] + a[1] * bxc[1] + a[2] * bxc[2];
        if (std::abs(det) < 1e-12) {
            throw std::invalid_argument("TriclinicBox: cell matrix H is singular.");
        }
        const double inv_det = 1.0 / det;

        Vec3 cxa{
            c[1] * a[2] - c[2] * a[1],
            c[2] * a[0] - c[0] * a[2],
            c[0] * a[1] - c[1] * a[0]
        };
        Vec3 axb{
            a[1] * b[2] - a[2] * b[1],
            a[2] * b[0] - a[0] * b[2],
            a[0] * b[1] - a[1] * b[0]
        };

        H_inv[0] = {bxc[0] * inv_det, cxa[0] * inv_det, axb[0] * inv_det};
        H_inv[1] = {bxc[1] * inv_det, cxa[1] * inv_det, axb[1] * inv_det};
        H_inv[2] = {bxc[2] * inv_det, cxa[2] * inv_det, axb[2] * inv_det};
    }

    [[nodiscard]] constexpr Vec3 to_fractional(const Vec3& r) const noexcept {
        return {
            H_inv[0][0] * r[0] + H_inv[1][0] * r[1] + H_inv[2][0] * r[2],
            H_inv[0][1] * r[0] + H_inv[1][1] * r[1] + H_inv[2][1] * r[2],
            H_inv[0][2] * r[0] + H_inv[1][2] * r[1] + H_inv[2][2] * r[2]
        };
    }

    [[nodiscard]] constexpr Vec3 to_cartesian(const Vec3& s) const noexcept {
        return {
            H[0][0] * s[0] + H[1][0] * s[1] + H[2][0] * s[2],
            H[0][1] * s[0] + H[1][1] * s[1] + H[2][1] * s[2],
            H[0][2] * s[0] + H[1][2] * s[1] + H[2][2] * s[2]
        };
    }

    [[nodiscard]] constexpr Vec3 apply_H_transpose_inv(const Vec3& v) const noexcept {
        return {
            H_inv[0][0] * v[0] + H_inv[0][1] * v[1] + H_inv[0][2] * v[2],
            H_inv[1][0] * v[0] + H_inv[1][1] * v[1] + H_inv[1][2] * v[2],
            H_inv[2][0] * v[0] + H_inv[2][1] * v[1] + H_inv[2][2] * v[2]
        };
    }

    [[nodiscard]] Vec3 fractional_halo(double r_cut) const noexcept {
        const double n0 = std::hypot(H_inv[0][0], H_inv[1][0], H_inv[2][0]);
        const double n1 = std::hypot(H_inv[0][1], H_inv[1][1], H_inv[2][1]);
        const double n2 = std::hypot(H_inv[0][2], H_inv[1][2], H_inv[2][2]);
        return {r_cut * n0, r_cut * n1, r_cut * n2};
    }

    [[nodiscard]] double volume() const noexcept {
        const double bxc_x = H[1][1] * H[2][2] - H[1][2] * H[2][1];
        const double bxc_y = H[1][2] * H[2][0] - H[1][0] * H[2][2];
        const double bxc_z = H[1][0] * H[2][1] - H[1][1] * H[2][0];
        return std::abs(H[0][0] * bxc_x + H[0][1] * bxc_y + H[0][2] * bxc_z);
    }
};

struct SystemStorage {
    std::vector<Vec3> pos;
    std::vector<Vec3> force;
    std::vector<Vec3> vel;
    std::vector<double> mass;
    std::vector<double> charge;
    std::vector<int32_t> atom_type;
    std::vector<Region> region;
    std::vector<uint64_t> global_id;

    [[nodiscard]] size_t size() const noexcept { return pos.size(); }

    void resize(size_t n) {
        pos.resize(n);
        force.assign(n, Vec3{0.0, 0.0, 0.0});
        vel.resize(n);
        mass.resize(n, 1.0);
        charge.resize(n, 0.0);
        atom_type.resize(n, 0);
        region.resize(n, Region::MM);
        global_id.resize(n, 0);
    }

    void clear() { resize(0); }

    void zero_forces() noexcept {
        std::fill(force.begin(), force.end(), Vec3{0.0, 0.0, 0.0});
    }

    [[nodiscard]] const double* raw_coords() const noexcept {
        return pos.empty() ? nullptr : pos[0].data();
    }

    [[nodiscard]] double* raw_coords() noexcept {
        return pos.empty() ? nullptr : pos[0].data();
    }
};

class QMMMNeighborList {
public:
    QMMMNeighborList(double r_vdw, double r_elec, double r_skin)
        : r_vdw_(r_vdw),
          r_elec_(r_elec),
          r_skin_(r_skin),
          r_vdw_list_sq_((r_vdw + r_skin) * (r_vdw + r_skin)),
          r_elec_list_sq_((r_elec + r_skin) * (r_elec + r_skin)),
          r_max_list_(std::max(r_vdw + r_skin, r_elec + r_skin)) {
        build_full_stencil();
    }

    void build(const SystemStorage& sys, size_t n_local) {
        const size_t n_total = sys.size();
        vdw_offsets_.assign(n_local + 1, 0);
        vdw_neighbors_.clear();
        qm_mm_charges_.clear();
        qm_mm_source_idx_.clear();
        if (n_local == 0) return;

        Vec3 bmin{std::numeric_limits<double>::max(), std::numeric_limits<double>::max(), std::numeric_limits<double>::max()};
        Vec3 bmax{std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest(), std::numeric_limits<double>::lowest()};

        for (size_t i = 0; i < n_total; ++i) {
            for (int d = 0; d < 3; ++d) {
                bmin[d] = std::min(bmin[d], sys.pos[i][d]);
                bmax[d] = std::max(bmax[d], sys.pos[i][d]);
            }
        }

        constexpr double eps = 1e-6;
        for (int d = 0; d < 3; ++d) {
            bmin[d] -= eps;
            bmax[d] += eps;
        }

        const double target_bin = 0.5 * r_max_list_;
        const int nx = std::max(1, static_cast<int>(std::ceil((bmax[0] - bmin[0]) / target_bin)));
        const int ny = std::max(1, static_cast<int>(std::ceil((bmax[1] - bmin[1]) / target_bin)));
        const int nz = std::max(1, static_cast<int>(std::ceil((bmax[2] - bmin[2]) / target_bin)));

        const double inv_dx = nx / (bmax[0] - bmin[0]);
        const double inv_dy = ny / (bmax[1] - bmin[1]);
        const double inv_dz = nz / (bmax[2] - bmin[2]);

        const size_t n_bins = static_cast<size_t>(nx) * ny * nz;
        bin_head_.assign(n_bins, -1);
        bin_next_.assign(n_total, -1);
        atom_bin_.resize(n_total);

        for (size_t i = n_total; i-- > 0;) {
            const int ix = std::clamp(static_cast<int>((sys.pos[i][0] - bmin[0]) * inv_dx), 0, nx - 1);
            const int iy = std::clamp(static_cast<int>((sys.pos[i][1] - bmin[1]) * inv_dy), 0, ny - 1);
            const int iz = std::clamp(static_cast<int>((sys.pos[i][2] - bmin[2]) * inv_dz), 0, nz - 1);
            const int b = (iz * ny + iy) * nx + ix;
            atom_bin_[i] = {ix, iy, iz};
            bin_next_[i] = bin_head_[b];
            bin_head_[b] = static_cast<int>(i);
        }

        mm_embedded_flag_.assign(n_total, 0);
        vdw_neighbors_.reserve(n_local * 48);

        for (size_t i = 0; i < n_local; ++i) {
            vdw_offsets_[i] = static_cast<uint32_t>(vdw_neighbors_.size());
            const Vec3 pi = sys.pos[i];
            const bool i_is_qm = (sys.region[i] == Region::QM);
            const auto [bx, by, bz] = atom_bin_[i];

            for (const auto& [dx, dy, dz] : full_stencil_) {
                const int jx = bx + dx;
                const int jy = by + dy;
                const int jz = bz + dz;
                if (jx < 0 || jx >= nx || jy < 0 || jy >= ny || jz < 0 || jz >= nz) continue;

                const bool is_forward_cell =
                    (dz > 0) || (dz == 0 && dy > 0) || (dz == 0 && dy == 0 && dx >= 0);

                const int b = (jz * ny + jy) * nx + jx;
                for (int j = bin_head_[b]; j != -1; j = bin_next_[j]) {
                    const size_t uj = static_cast<size_t>(j);
                    if (uj == i) continue;

                    const bool j_is_qm = (sys.region[uj] == Region::QM);
                    if (i_is_qm && j_is_qm) continue;

                    const Vec3 pj = sys.pos[uj];
                    const double rx = pj[0] - pi[0];
                    const double ry = pj[1] - pi[1];
                    const double rz = pj[2] - pi[2];
                    const double r2 = rx * rx + ry * ry + rz * rz;

                    if (is_forward_cell && r2 < r_vdw_list_sq_) {
                        bool accept = true;
                        if (dx == 0 && dy == 0 && dz == 0 && uj <= i) accept = false;
                        if (accept && uj >= n_local &&
                            !strict_coordinate_less(pi, sys.global_id[i], pj, sys.global_id[uj])) {
                            accept = false;
                        }
                        if (accept) {
                            vdw_neighbors_.push_back(static_cast<uint32_t>(uj));
                        }
                    }

                    if (i_is_qm && !j_is_qm && r2 < r_elec_list_sq_) {
                        if (!mm_embedded_flag_[uj]) {
                            mm_embedded_flag_[uj] = 1;
                            qm_mm_charges_.push_back(PointCharge{pj[0], pj[1], pj[2], sys.charge[uj]});
                            qm_mm_source_idx_.push_back(static_cast<uint32_t>(uj));
                        }
                    }
                }
            }
        }
        vdw_offsets_[n_local] = static_cast<uint32_t>(vdw_neighbors_.size());
    }

    void update_embedding_coords(const SystemStorage& sys) noexcept {
        for (size_t k = 0; k < qm_mm_charges_.size(); ++k) {
            const uint32_t uj = qm_mm_source_idx_[k];
            qm_mm_charges_[k].x = sys.pos[uj][0];
            qm_mm_charges_[k].y = sys.pos[uj][1];
            qm_mm_charges_[k].z = sys.pos[uj][2];
            qm_mm_charges_[k].q = sys.charge[uj];
        }
    }

    [[nodiscard]] const std::vector<uint32_t>& vdw_offsets() const noexcept { return vdw_offsets_; }
    [[nodiscard]] const std::vector<uint32_t>& vdw_neighbors() const noexcept { return vdw_neighbors_; }
    [[nodiscard]] const std::vector<PointCharge>& qm_embedding_charges() const noexcept { return qm_mm_charges_; }
    [[nodiscard]] const std::vector<uint32_t>& qm_embedding_indices() const noexcept { return qm_mm_source_idx_; }
    [[nodiscard]] double r_vdw() const noexcept { return r_vdw_; }
    [[nodiscard]] double r_elec() const noexcept { return r_elec_; }
    [[nodiscard]] double r_skin() const noexcept { return r_skin_; }

private:
    double r_vdw_, r_elec_, r_skin_;
    double r_vdw_list_sq_, r_elec_list_sq_, r_max_list_;

    std::vector<std::array<int, 3>> full_stencil_;
    std::vector<int> bin_head_, bin_next_;
    std::vector<std::array<int, 3>> atom_bin_;

    std::vector<uint32_t> vdw_offsets_, vdw_neighbors_;
    std::vector<uint8_t> mm_embedded_flag_;
    std::vector<PointCharge> qm_mm_charges_;
    std::vector<uint32_t> qm_mm_source_idx_;

    void build_full_stencil() {
        full_stencil_.clear();
        const double r_max_sq = r_max_list_ * r_max_list_;
        for (int dz = -2; dz <= 2; ++dz) {
            for (int dy = -2; dy <= 2; ++dy) {
                for (int dx = -2; dx <= 2; ++dx) {
                    const double min_dx = std::max(0, std::abs(dx) - 1) * 0.5 * r_max_list_;
                    const double min_dy = std::max(0, std::abs(dy) - 1) * 0.5 * r_max_list_;
                    const double min_dz = std::max(0, std::abs(dz) - 1) * 0.5 * r_max_list_;
                    if (min_dx * min_dx + min_dy * min_dy + min_dz * min_dz < r_max_sq) {
                        full_stencil_.push_back({dx, dy, dz});
                    }
                }
            }
        }
    }

    static constexpr bool strict_coordinate_less(const Vec3& a, uint64_t id_a,
                                                 const Vec3& b, uint64_t id_b) noexcept {
        constexpr double tol = 1e-12;
        if (std::abs(a[2] - b[2]) > tol) return a[2] < b[2];
        if (std::abs(a[1] - b[1]) > tol) return a[1] < b[1];
        if (std::abs(a[0] - b[0]) > tol) return a[0] < b[0];
        return id_a < id_b;
    }
};

inline double compute_qmmm_vdw_forces_unrolled4(SystemStorage& sys,
                                                const QMMMNeighborList& nlist,
                                                size_t n_local,
                                                double r_vdw,
                                                double epsilon,
                                                double sigma,
                                                std::array<double, 6>& virial_out) noexcept {
    const double r_cut_sq = r_vdw * r_vdw;
    const double sig2 = sigma * sigma;
    const double sig6 = sig2 * sig2 * sig2;
    const double four_eps_sig6 = 4.0 * epsilon * sig6;
    const double twentyfour_eps_sig6 = 24.0 * epsilon * sig6;

    const Vec3* __restrict pos = sys.pos.data();
    Vec3* __restrict force = sys.force.data();

    const auto& offsets = nlist.vdw_offsets();
    const auto& neighbors = nlist.vdw_neighbors();
    const uint32_t* __restrict nlist_ptr = neighbors.data();

    double u_vdw = 0.0;
    double wxx = 0.0, wyy = 0.0, wzz = 0.0;
    double wxy = 0.0, wxz = 0.0, wyz = 0.0;

    for (size_t i = 0; i < n_local; ++i) {
        const Vec3 pi = pos[i];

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

            const Vec3 p0 = pos[j0];
            const Vec3 p1 = pos[j1];
            const Vec3 p2 = pos[j2];
            const Vec3 p3 = pos[j3];

            const double dx0 = pi[0] - p0[0], dy0 = pi[1] - p0[1], dz0 = pi[2] - p0[2];
            const double dx1 = pi[0] - p1[0], dy1 = pi[1] - p1[1], dz1 = pi[2] - p1[2];
            const double dx2 = pi[0] - p2[0], dy2 = pi[1] - p2[1], dz2 = pi[2] - p2[2];
            const double dx3 = pi[0] - p3[0], dy3 = pi[1] - p3[1], dz3 = pi[2] - p3[2];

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

            u_vdw += four_eps_sig6 * (
                inv_r6_0 * (sig6 * inv_r6_0 - 1.0) +
                inv_r6_1 * (sig6 * inv_r6_1 - 1.0) +
                inv_r6_2 * (sig6 * inv_r6_2 - 1.0) +
                inv_r6_3 * (sig6 * inv_r6_3 - 1.0)
            );

            const double f0 = twentyfour_eps_sig6 * inv_r6_0 * (2.0 * sig6 * inv_r6_0 - 1.0) * inv_r2_0;
            const double f1 = twentyfour_eps_sig6 * inv_r6_1 * (2.0 * sig6 * inv_r6_1 - 1.0) * inv_r2_1;
            const double f2 = twentyfour_eps_sig6 * inv_r6_2 * (2.0 * sig6 * inv_r6_2 - 1.0) * inv_r2_2;
            const double f3 = twentyfour_eps_sig6 * inv_r6_3 * (2.0 * sig6 * inv_r6_3 - 1.0) * inv_r2_3;

            const double fx0 = f0 * dx0, fy0 = f0 * dy0, fz0 = f0 * dz0;
            const double fx1 = f1 * dx1, fy1 = f1 * dy1, fz1 = f1 * dz1;
            const double fx2 = f2 * dx2, fy2 = f2 * dy2, fz2 = f2 * dz2;
            const double fx3 = f3 * dx3, fy3 = f3 * dy3, fz3 = f3 * dz3;

            fxi0 += fx0; fyi0 += fy0; fzi0 += fz0;
            fxi1 += fx1; fyi1 += fy1; fzi1 += fz1;
            fxi2 += fx2; fyi2 += fy2; fzi2 += fz2;
            fxi3 += fx3; fyi3 += fy3; fzi3 += fz3;

            force[j0][0] -= fx0; force[j0][1] -= fy0; force[j0][2] -= fz0;
            force[j1][0] -= fx1; force[j1][1] -= fy1; force[j1][2] -= fz1;
            force[j2][0] -= fx2; force[j2][1] -= fy2; force[j2][2] -= fz2;
            force[j3][0] -= fx3; force[j3][1] -= fy3; force[j3][2] -= fz3;

            wxx += dx0 * fx0 + dx1 * fx1 + dx2 * fx2 + dx3 * fx3;
            wyy += dy0 * fy0 + dy1 * fy1 + dy2 * fy2 + dy3 * fy3;
            wzz += dz0 * fz0 + dz1 * fz1 + dz2 * fz2 + dz3 * fz3;
            wxy += dx0 * fy0 + dx1 * fy1 + dx2 * fy2 + dx3 * fy3;
            wxz += dx0 * fz0 + dx1 * fz1 + dx2 * fz2 + dx3 * fz3;
            wyz += dy0 * fz0 + dy1 * fz1 + dy2 * fz2 + dy3 * fz3;
        }

        for (; idx < end; ++idx) {
            const uint32_t j = nlist_ptr[idx];
            const Vec3 pj = pos[j];

            const double dx = pi[0] - pj[0];
            const double dy = pi[1] - pj[1];
            const double dz = pi[2] - pj[2];
            const double r2 = dx * dx + dy * dy + dz * dz;

            if (r2 < r_cut_sq) {
                const double inv_r2 = 1.0 / r2;
                const double inv_r6 = inv_r2 * inv_r2 * inv_r2;
                u_vdw += four_eps_sig6 * inv_r6 * (sig6 * inv_r6 - 1.0);

                const double f = twentyfour_eps_sig6 * inv_r6 * (2.0 * sig6 * inv_r6 - 1.0) * inv_r2;
                const double fx = f * dx, fy = f * dy, fz = f * dz;

                fxi0 += fx; fyi0 += fy; fzi0 += fz;
                force[j][0] -= fx; force[j][1] -= fy; force[j][2] -= fz;

                wxx += dx * fx; wyy += dy * fy; wzz += dz * fz;
                wxy += dx * fy; wxz += dx * fz; wyz += dy * fz;
            }
        }

        force[i][0] += (fxi0 + fxi1) + (fxi2 + fxi3);
        force[i][1] += (fyi0 + fyi1) + (fyi2 + fyi3);
        force[i][2] += (fzi0 + fzi1) + (fzi2 + fzi3);
    }

    virial_out = {wxx, wyy, wzz, wxy, wxz, wyz};
    return u_vdw;
}

} // namespace qmmm
