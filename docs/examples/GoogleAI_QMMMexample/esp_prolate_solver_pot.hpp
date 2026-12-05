#pragma once

#include "qmmm_nlist.hpp"
#include "qmmm_mpi_driver.hpp"

#include <fftw3.h>
#include <mpi.h>

#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstdint>
#include <stdexcept>
#include <vector>

namespace qmmm {

// -----------------------------------------------------------------------------
// Zero-th Order Prolate Spheroidal Wave Function (PSWF) Kernel (ESP Method)
// -----------------------------------------------------------------------------
class ProlateKernel {
public:
    ProlateKernel(double r_cut, int support_P, double bandlimit_c, int n_table = 2048)
        : r_cut_(r_cut), P_(support_P), c_(bandlimit_c), n_table_(n_table) {
        if (P_ < 2 || (P_ % 2) != 0) {
            throw std::invalid_argument("ESP Prolate support P must be an even integer >= 2.");
        }
        compute_pswf_coefficients();
        tabulate_short_range();
    }

    // Window W(u) on u in [-1, 1] and derivative dW/du
    void eval_window(double u, double& w, double& dw_du) const noexcept {
        if (u <= -1.0 || u >= 1.0) {
            w = 0.0;
            dw_du = 0.0;
            return;
        }
        const int K = static_cast<int>(even_coeffs_.size());
        double p_prev = 1.0;
        double p_curr = u;
        double dp_prev = 0.0;
        double dp_curr = 1.0;

        w = even_coeffs_[0] * p_prev;
        dw_du = 0.0;

        for (int m = 1; m < K; ++m) {
            int n1 = 2 * m - 1;
            double p_next = ((2.0 * n1 + 1.0) * u * p_curr - n1 * p_prev) / (n1 + 1.0);
            double dp_next = ((2.0 * n1 + 1.0) * (p_curr + u * dp_curr) - n1 * dp_prev) / (n1 + 1.0);
            p_prev = p_curr; p_curr = p_next;
            dp_prev = dp_curr; dp_curr = dp_next;

            int n2 = 2 * m;
            double p_even = ((2.0 * n2 + 1.0) * u * p_curr - n2 * p_prev) / (n2 + 1.0);
            double dp_even = ((2.0 * n2 + 1.0) * (p_curr + u * dp_curr) - n2 * dp_prev) / (n2 + 1.0);
            p_prev = p_curr; p_curr = p_even;
            dp_prev = dp_curr; dp_curr = dp_even;

            w += even_coeffs_[m] * p_even;
            dw_du += even_coeffs_[m] * dp_even;
        }
        w *= inv_psi0_;
        dw_du *= inv_psi0_;
    }

    // Analytical 1D Fourier transform \hat{W}(\omega) = \int_{-1}^{1} W(u) e^{-i \omega u} du
    [[nodiscard]] double eval_window_fourier(double omega) const noexcept {
        if (std::abs(omega) < 1e-12) {
            return 2.0 * even_coeffs_[0] * inv_psi0_;
        }
        const int K = static_cast<int>(even_coeffs_.size());
        const int max_n = 2 * K;
        std::vector<double> jn(max_n + 2, 0.0);

        const double x = std::abs(omega);
        jn[0] = std::sin(x) / x;
        jn[1] = (jn[0] - std::cos(x)) / x;
        for (int n = 1; n < max_n; ++n) {
            jn[n + 1] = ((2.0 * n + 1.0) / x) * jn[n] - jn[n - 1];
        }

        double sum = 0.0;
        double sign = 1.0;
        for (int m = 0; m < K; ++m) {
            sum += sign * even_coeffs_[m] * jn[2 * m];
            sign = -sign;
        }
        return 2.0 * sum * inv_psi0_;
    }

    // Short-range screening f_sr(r) and df_sr/dr on [0, r_cut]
    void eval_sr(double r, double& f_sr, double& df_sr_dr) const noexcept {
        if (r >= r_cut_) {
            f_sr = 0.0;
            df_sr_dr = 0.0;
            return;
        }
        const double s = (r / r_cut_) * (n_table_ - 1);
        const int idx = std::min(static_cast<int>(s), n_table_ - 2);
        const double t = s - idx;

        const double f0 = sr_f_[idx], f1 = sr_f_[idx + 1];
        const double d0 = sr_df_[idx] * dr_, d1 = sr_df_[idx + 1] * dr_;

        const double t2 = t * t, t3 = t2 * t;
        const double h00 = 2.0 * t3 - 3.0 * t2 + 1.0;
        const double h10 = t3 - 2.0 * t2 + t;
        const double h01 = -2.0 * t3 + 3.0 * t2;
        const double h11 = t3 - t2;

        f_sr = h00 * f0 + h10 * d0 + h01 * f1 + h11 * d1;
        df_sr_dr = ((6.0 * t2 - 6.0 * t) * f0 + (3.0 * t2 - 4.0 * t + 1.0) * d0 +
                    (-6.0 * t2 + 6.0 * t) * f1 + (3.0 * t2 - 2.0 * t) * d1) / dr_;
    }

    [[nodiscard]] int support() const noexcept { return P_; }
    [[nodiscard]] double r_cut() const noexcept { return r_cut_; }
    [[nodiscard]] double self_energy_coeff() const noexcept { return self_coeff_; }

private:
    double r_cut_;
    int P_;
    double c_;
    int n_table_;
    double dr_ = 0.0;
    double inv_psi0_ = 1.0;
    double self_coeff_ = 0.0;

    std::vector<double> even_coeffs_;
    std::vector<double> sr_f_, sr_df_;

    void compute_pswf_coefficients() {
        const int K = std::max(16, static_cast<int>(c_ * 1.5) + 12);
        std::vector<double> diag(K, 0.0), off(K - 1, 0.0);
        const double c2 = c_ * c_;

        for (int m = 0; m < K; ++m) {
            int n = 2 * m;
            double denom = (2.0 * n - 1.0) * (2.0 * n + 3.0);
            diag[m] = n * (n + 1.0) + c2 * (2.0 * n * (n + 1.0) - 1.0) / denom;
            if (m + 1 < K) {
                double num = (n + 1.0) * (n + 2.0);
                double d_off = (2.0 * n + 3.0) * std::sqrt((2.0 * n + 1.0) * (2.0 * n + 5.0));
                off[m] = c2 * num / d_off;
            }
        }

        even_coeffs_.assign(K, 0.0);
        even_coeffs_[0] = 1.0;
        double shift = diag[0] - std::abs(off[0]);

        for (int iter = 0; iter < 40; ++iter) {
            std::vector<double> d = diag, u(K - 1, 0.0), y = even_coeffs_;
            d[0] -= shift;
            for (int i = 0; i < K - 1; ++i) {
                u[i] = off[i] / d[i];
                d[i + 1] = (diag[i + 1] - shift) - off[i] * u[i];
            }
            y[0] /= d[0];
            for (int i = 1; i < K; ++i) y[i] = (y[i] - off[i - 1] * y[i - 1]) / d[i];
            for (int i = K - 2; i >= 0; --i) y[i] -= u[i] * y[i + 1];

            double norm = 0.0;
            for (double v : y) norm += v * v;
            norm = std::sqrt(norm);
            for (int i = 0; i < K; ++i) even_coeffs_[i] = y[i] / norm;
        }

        for (int m = 0; m < K; ++m) {
            even_coeffs_[m] *= std::sqrt(2.0 * (2 * m) + 1.0);
        }

        inv_psi0_ = 1.0;
        double psi0 = 0.0, dpsi0 = 0.0;
        eval_window(0.0, psi0, dpsi0);
        inv_psi0_ = 1.0 / psi0;
    }

    void tabulate_short_range() {
        sr_f_.resize(n_table_);
        sr_df_.resize(n_table_);
        dr_ = r_cut_ / (n_table_ - 1);

        const int n_quad = 256;
        std::vector<double> u_q(n_quad), w_q(n_quad), psi_q(n_quad);
        double norm_psi = 0.0;
        for (int q = 0; q < n_quad; ++q) {
            double u = -1.0 + (2.0 * q + 1.0) / n_quad;
            u_q[q] = u;
            w_q[q] = 2.0 / n_quad;
            double w_val = 0.0, dw_val = 0.0;
            eval_window(u, w_val, dw_val);
            psi_q[q] = w_val;
            norm_psi += w_q[q] * w_val * w_val;
        }
        const double inv_norm = 1.0 / norm_psi;

        self_coeff_ = 0.0;
        for (int q = 0; q < n_quad; ++q) {
            if (u_q[q] > 0.0) {
                self_coeff_ += w_q[q] * psi_q[q] * psi_q[q] * inv_norm;
            }
        }
        self_coeff_ /= r_cut_;

        for (int i = 0; i < n_table_; ++i) {
            double r = i * dr_;
            double s_min = r / r_cut_;
            double integral = 0.0;
            for (int q = 0; q < n_quad; ++q) {
                if (u_q[q] >= s_min) {
                    integral += w_q[q] * psi_q[q] * psi_q[q] * inv_norm;
                }
            }
            sr_f_[i] = integral;
            double psi_s = 0.0, dpsi_s = 0.0;
            eval_window(s_min, psi_s, dpsi_s);
            sr_df_[i] = -(psi_s * psi_s * inv_norm) / r_cut_;
        }
        sr_f_[0] = 1.0;
        sr_f_[n_table_ - 1] = 0.0;
        sr_df_[n_table_ - 1] = 0.0;
    }
};

// -----------------------------------------------------------------------------
// RAII FFTW3 Batched 1D Complex Transform Wrapper
// -----------------------------------------------------------------------------
class FFTWBatch1D {
public:
    FFTWBatch1D() = default;
    ~FFTWBatch1D() { destroy(); }

    FFTWBatch1D(const FFTWBatch1D&) = delete;
    FFTWBatch1D& operator=(const FFTWBatch1D&) = delete;

    void configure(int n_fft, int howmany) {
        if (n_fft == n_fft_ && howmany == howmany_ && plan_fwd_ != nullptr) return;
        destroy();
        n_fft_ = n_fft;
        howmany_ = howmany;
        if (n_fft <= 0 || howmany <= 0) return;

        std::vector<fftw_complex> scratch(static_cast<size_t>(n_fft) * howmany);
        int n_arr[1] = {n_fft};
        plan_fwd_ = fftw_plan_many_dft(1, n_arr, howmany,
                                       scratch.data(), nullptr, 1, n_fft,
                                       scratch.data(), nullptr, 1, n_fft,
                                       FFTW_FORWARD, FFTW_ESTIMATE);
        plan_bwd_ = fftw_plan_many_dft(1, n_arr, howmany,
                                       scratch.data(), nullptr, 1, n_fft,
                                       scratch.data(), nullptr, 1, n_fft,
                                       FFTW_BACKWARD, FFTW_ESTIMATE);
    }

    void execute_forward(std::complex<double>* data) const noexcept {
        if (plan_fwd_ && howmany_ > 0) {
            fftw_execute_dft(plan_fwd_,
                             reinterpret_cast<fftw_complex*>(data),
                             reinterpret_cast<fftw_complex*>(data));
        }
    }

    void execute_backward(std::complex<double>* data) const noexcept {
        if (plan_bwd_ && howmany_ > 0) {
            fftw_execute_dft(plan_bwd_,
                             reinterpret_cast<fftw_complex*>(data),
                             reinterpret_cast<fftw_complex*>(data));
        }
    }

private:
    int n_fft_ = 0;
    int howmany_ = 0;
    fftw_plan plan_fwd_ = nullptr;
    fftw_plan plan_bwd_ = nullptr;

    void destroy() noexcept {
        if (plan_fwd_) { fftw_destroy_plan(plan_fwd_); plan_fwd_ = nullptr; }
        if (plan_bwd_) { fftw_destroy_plan(plan_bwd_); plan_bwd_ = nullptr; }
    }
};

// -----------------------------------------------------------------------------
// Distributed MPI ESP Prolate Electrostatics Solver (with Inline Mesh Potential)
// -----------------------------------------------------------------------------
class ESPProlateSolver {
public:
    ESPProlateSolver(MPI_Comm cart_comm,
                     std::array<int, 3> mesh_dims,
                     double r_cut,
                     int support_P = 6,
                     double bandlimit_c = 7.5,
                     double coulomb_const = 1.0)
        : comm_(cart_comm),
          M_(mesh_dims),
          kernel_(r_cut, support_P, bandlimit_c),
          coulomb_const_(coulomb_const) {
        MPI_Comm_rank(comm_, &rank_);
        MPI_Comm_size(comm_, &nprocs_);
        MPI_Cart_get(comm_, 3, dims_.data(), periods_.data(), coords_.data());
        for (int d = 0; d < 3; ++d) {
            MPI_Cart_shift(comm_, d, 1, &nbr_lo_[d], &nbr_hi_[d]);
        }
        precompute_influence_factors();
    }

    // 1. Short-Range Real-Space PSWF Coulomb Forces & Energy (skips QM-QM pairs)
    double compute_real_space(SystemStorage& sys,
                              const QMMMNeighborList& nlist,
                              size_t n_local,
                              std::array<double, 6>& virial_out) const noexcept {
        const double r_cut = kernel_.r_cut();
        const double r_cut_sq = r_cut * r_cut;
        const auto& offsets = nlist.vdw_offsets();
        const auto& neighbors = nlist.vdw_neighbors();

        double e_sr = 0.0;
        double wxx = 0.0, wyy = 0.0, wzz = 0.0;
        double wxy = 0.0, wxz = 0.0, wyz = 0.0;

        for (size_t i = 0; i < n_local; ++i) {
            const double qi = sys.charge[i];
            if (qi == 0.0) continue;
            const bool i_qm = (sys.region[i] == Region::QM);
            const Vec3 pi = sys.pos[i];

            for (uint32_t idx = offsets[i]; idx < offsets[i + 1]; ++idx) {
                const uint32_t j = neighbors[idx];
                if (i_qm && sys.region[j] == Region::QM) continue;

                const double qj = sys.charge[j];
                if (qj == 0.0) continue;

                const double dx = pi[0] - sys.pos[j][0];
                const double dy = pi[1] - sys.pos[j][1];
                const double dz = pi[2] - sys.pos[j][2];
                const double r2 = dx * dx + dy * dy + dz * dz;

                if (r2 < r_cut_sq && r2 > 1e-18) {
                    const double r = std::sqrt(r2);
                    const double inv_r = 1.0 / r;
                    double f_sr = 0.0, df_sr_dr = 0.0;
                    kernel_.eval_sr(r, f_sr, df_sr_dr);

                    const double qiqj = coulomb_const_ * qi * qj;
                    e_sr += qiqj * f_sr * inv_r;

                    const double f_over_r = qiqj * (f_sr * inv_r - df_sr_dr) * (inv_r * inv_r);
                    const double fx = f_over_r * dx;
                    const double fy = f_over_r * dy;
                    const double fz = f_over_r * dz;

                    sys.force[i][0] += fx; sys.force[i][1] += fy; sys.force[i][2] += fz;
                    sys.force[j][0] -= fx; sys.force[j][1] -= fy; sys.force[j][2] -= fz;

                    wxx += dx * fx; wyy += dy * fy; wzz += dz * fz;
                    wxy += dx * fy; wxz += dx * fz; wyz += dy * fz;
                }
            }
        }

        virial_out = {wxx, wyy, wzz, wxy, wxz, wyz};
        return e_sr;
    }

    // 2. Reciprocal-Space PSWF Mesh via FFTW3 + Inline Mesh Potential Readout
    double compute_reciprocal_space_with_potential(SystemStorage& sys,
                                                   size_t n_local,
                                                   const TriclinicBox& box,
                                                   std::array<double, 6>& virial_rec_out,
                                                   std::vector<double>& phi_mesh_local_out) {
        const int P = kernel_.support();
        const int halo = P / 2;

        std::array<int, 3> g_lo{}, g_hi{}, g_len{};
        for (int d = 0; d < 3; ++d) {
            g_lo[d] = (coords_[d] * M_[d]) / dims_[d];
            g_hi[d] = ((coords_[d] + 1) * M_[d]) / dims_[d];
            g_len[d] = g_hi[d] - g_lo[d];
        }

        const int nx_h = g_len[0] + 2 * halo;
        const int ny_h = g_len[1] + 2 * halo;
        const int nz_h = g_len[2] + 2 * halo;
        std::vector<double> rho_halo(static_cast<size_t>(nx_h) * ny_h * nz_h, 0.0);

        auto idx_halo = [&](int ix, int iy, int iz) -> size_t {
            return (static_cast<size_t>(iz) * ny_h + iy) * nx_h + ix;
        };

        // Step A: Spread local charges onto halo-padded fractional grid
        for (size_t i = 0; i < n_local; ++i) {
            const double q = sys.charge[i];
            if (q == 0.0) continue;

            Vec3 s = box.to_fractional(sys.pos[i]);
            for (int d = 0; d < 3; ++d) {
                s[d] -= std::floor(s[d]);
                if (s[d] >= 1.0) s[d] -= 1.0;
            }

            std::array<double, 3> u_grid{};
            std::array<int, 3> base{};
            for (int d = 0; d < 3; ++d) {
                u_grid[d] = s[d] * M_[d];
                base[d] = static_cast<int>(std::floor(u_grid[d])) - (halo - 1);
            }

            std::vector<double> wx(P), wy(P), wz(P);
            double dw_dummy = 0.0;
            for (int p = 0; p < P; ++p) {
                kernel_.eval_window((u_grid[0] - (base[0] + p)) / halo, wx[p], dw_dummy);
                kernel_.eval_window((u_grid[1] - (base[1] + p)) / halo, wy[p], dw_dummy);
                kernel_.eval_window((u_grid[2] - (base[2] + p)) / halo, wz[p], dw_dummy);
            }

            for (int pz = 0; pz < P; ++pz) {
                int iz = (base[2] + pz) - g_lo[2] + halo;
                for (int py = 0; py < P; ++py) {
                    int iy = (base[1] + py) - g_lo[1] + halo;
                    const double q_wyz = q * wy[py] * wz[pz];
                    for (int px = 0; px < P; ++px) {
                        int ix = (base[0] + px) - g_lo[0] + halo;
                        rho_halo[idx_halo(ix, iy, iz)] += q_wyz * wx[px];
                    }
                }
            }
        }

        // Step B: Reverse 6-way grid halo reduction
        fold_grid_halos(rho_halo, g_len, halo);

        std::vector<double> rho_owned(static_cast<size_t>(g_len[0]) * g_len[1] * g_len[2], 0.0);
        for (int iz = 0; iz < g_len[2]; ++iz) {
            for (int iy = 0; iy < g_len[1]; ++iy) {
                for (int ix = 0; ix < g_len[0]; ++ix) {
                    rho_owned[(iz * g_len[1] + iy) * g_len[0] + ix] =
                        rho_halo[idx_halo(ix + halo, iy + halo, iz + halo)];
                }
            }
        }

        // Step C: Distributed 3D FFT via FFTW3 + MPI_Alltoallv Slab Transposes
        int z_lo = (rank_ * M_[2]) / nprocs_;
        int z_hi = ((rank_ + 1) * M_[2]) / nprocs_;
        int nz_slab = z_hi - z_lo;

        std::vector<std::complex<double>> slab(static_cast<size_t>(nz_slab) * M_[1] * M_[0], {0.0, 0.0});
        redistribute_bricks_to_zslabs(rho_owned, g_lo, g_hi, slab, z_lo, z_hi);

        fftw_x_.configure(M_[0], nz_slab * M_[1]);
        fftw_x_.execute_forward(slab.data());

        // Transpose (nz_slab, M_y, M_x) -> (nz_slab, M_x, M_y) for batched Y FFTs
        std::vector<std::complex<double>> slab_yx(static_cast<size_t>(nz_slab) * M_[0] * M_[1]);
        for (int iz = 0; iz < nz_slab; ++iz) {
            for (int iy = 0; iy < M_[1]; ++iy) {
                for (int ix = 0; ix < M_[0]; ++ix) {
                    slab_yx[(iz * M_[0] + ix) * M_[1] + iy] = slab[(iz * M_[1] + iy) * M_[0] + ix];
                }
            }
        }
        fftw_y_.configure(M_[1], nz_slab * M_[0]);
        fftw_y_.execute_forward(slab_yx.data());

        for (int iz = 0; iz < nz_slab; ++iz) {
            for (int iy = 0; iy < M_[1]; ++iy) {
                for (int ix = 0; ix < M_[0]; ++ix) {
                    slab[(iz * M_[1] + iy) * M_[0] + ix] = slab_yx[(iz * M_[0] + ix) * M_[1] + iy];
                }
            }
        }

        // All-to-all transpose to X-slabs for batched Z FFTs
        int x_lo = (rank_ * M_[0]) / nprocs_;
        int x_hi = ((rank_ + 1) * M_[0]) / nprocs_;
        int nx_slab = x_hi - x_lo;

        std::vector<std::complex<double>> xslab(static_cast<size_t>(nx_slab) * M_[1] * M_[2]);
        transpose_zslab_to_xslab(slab, z_lo, z_hi, xslab, x_lo, x_hi);

        fftw_z_.configure(M_[2], nx_slab * M_[1]);
        fftw_z_.execute_forward(xslab.data());

        // Step D: Triclinic Green's Function + PSWF Deconvolution + 6-Component Virial
        const double vol = box.volume();
        const double inv_vol = 1.0 / vol;
        const double four_pi = 4.0 * M_PI;
        const double inv_M_total = 1.0 / (static_cast<double>(M_[0]) * M_[1] * M_[2]);

        Vec3 b0{box.H_inv[0][0], box.H_inv[1][0], box.H_inv[2][0]};
        Vec3 b1{box.H_inv[0][1], box.H_inv[1][1], box.H_inv[2][1]};
        Vec3 b2{box.H_inv[0][2], box.H_inv[1][2], box.H_inv[2][2]};

        double e_rec_local = 0.0;
        double wxx = 0.0, wyy = 0.0, wzz = 0.0;
        double wxy = 0.0, wxz = 0.0, wyz = 0.0;

        for (int ix_loc = 0; ix_loc < nx_slab; ++ix_loc) {
            int mx = x_lo + ix_loc;
            int kx_i = (mx <= M_[0] / 2) ? mx : mx - M_[0];
            double wx_hat = infl_x_[mx];

            for (int my = 0; my < M_[1]; ++my) {
                int ky_i = (my <= M_[1] / 2) ? my : my - M_[1];
                double wy_hat = infl_y_[my];

                for (int mz = 0; mz < M_[2]; ++mz) {
                    int kz_i = (mz <= M_[2] / 2) ? mz : mz - M_[2];
                    size_t idx = (static_cast<size_t>(ix_loc) * M_[1] + my) * M_[2] + mz;

                    if (kx_i == 0 && ky_i == 0 && kz_i == 0) {
                        xslab[idx] = {0.0, 0.0};
                        continue;
                    }

                    double kx = 2.0 * M_PI * (kx_i * b0[0] + ky_i * b1[0] + kz_i * b2[0]);
                    double ky = 2.0 * M_PI * (kx_i * b0[1] + ky_i * b1[1] + kz_i * b2[1]);
                    double kz = 2.0 * M_PI * (kx_i * b0[2] + ky_i * b1[2] + kz_i * b2[2]);
                    double k2 = kx * kx + ky * ky + kz * kz;

                    double deconv = wx_hat * wy_hat * infl_z_[mz];
                    double G_k = (four_pi * inv_vol) * deconv / k2;

                    std::complex<double> rho_k = xslab[idx];
                    double rho_sq = std::norm(rho_k);
                    double e_mode = 0.5 * coulomb_const_ * G_k * rho_sq;
                    e_rec_local += e_mode;

                    double vir_factor = 2.0 * e_mode / k2;
                    wxx += vir_factor * (k2 - kx * kx);
                    wyy += vir_factor * (k2 - ky * ky);
                    wzz += vir_factor * (k2 - kz * kz);
                    wxy -= vir_factor * (kx * ky);
                    wxz -= vir_factor * (kx * kz);
                    wyz -= vir_factor * (ky * kz);

                    xslab[idx] = rho_k * (coulomb_const_ * G_k);
                }
            }
        }

        // Step E: Inverse 3D FFT via FFTW3
        fftw_z_.execute_backward(xslab.data());
        transpose_xslab_to_zslab(xslab, x_lo, x_hi, slab, z_lo, z_hi);

        for (int iz = 0; iz < nz_slab; ++iz) {
            for (int iy = 0; iy < M_[1]; ++iy) {
                for (int ix = 0; ix < M_[0]; ++ix) {
                    slab_yx[(iz * M_[0] + ix) * M_[1] + iy] = slab[(iz * M_[1] + iy) * M_[0] + ix];
                }
            }
        }
        fftw_y_.execute_backward(slab_yx.data());
        for (int iz = 0; iz < nz_slab; ++iz) {
            for (int iy = 0; iy < M_[1]; ++iy) {
                for (int ix = 0; ix < M_[0]; ++ix) {
                    slab[(iz * M_[1] + iy) * M_[0] + ix] = slab_yx[(iz * M_[0] + ix) * M_[1] + iy];
                }
            }
        }
        fftw_x_.execute_backward(slab.data());

        for (auto& v : slab) v *= inv_M_total;

        // Step F: Redistribute potential grid to 3D bricks + forward halo exchange
        std::vector<double> phi_owned(static_cast<size_t>(g_len[0]) * g_len[1] * g_len[2], 0.0);
        redistribute_zslabs_to_bricks(slab, z_lo, z_hi, phi_owned, g_lo, g_hi);

        std::vector<double> phi_halo(static_cast<size_t>(nx_h) * ny_h * nz_h, 0.0);
        for (int iz = 0; iz < g_len[2]; ++iz) {
            for (int iy = 0; iy < g_len[1]; ++iy) {
                for (int ix = 0; ix < g_len[0]; ++ix) {
                    phi_halo[idx_halo(ix + halo, iy + halo, iz + halo)] =
                        phi_owned[(iz * g_len[1] + iy) * g_len[0] + ix];
                }
            }
        }
        fill_grid_halos(phi_halo, g_len, halo);

        // Step G: Single-Pass Gather of Forces AND Inline Mesh Potential phi_i^mesh
        phi_mesh_local_out.assign(n_local, 0.0);
        const double inv_halo = 1.0 / halo;

        for (size_t i = 0; i < n_local; ++i) {
            const double q = sys.charge[i];
            if (q == 0.0) continue;

            Vec3 s = box.to_fractional(sys.pos[i]);
            for (int d = 0; d < 3; ++d) {
                s[d] -= std::floor(s[d]);
                if (s[d] >= 1.0) s[d] -= 1.0;
            }

            std::array<double, 3> u_grid{};
            std::array<int, 3> base{};
            for (int d = 0; d < 3; ++d) {
                u_grid[d] = s[d] * M_[d];
                base[d] = static_cast<int>(std::floor(u_grid[d])) - (halo - 1);
            }

            std::vector<double> wx(P), wy(P), wz(P);
            std::vector<double> dwx(P), dwy(P), dwz(P);
            for (int p = 0; p < P; ++p) {
                kernel_.eval_window((u_grid[0] - (base[0] + p)) * inv_halo, wx[p], dwx[p]);
                kernel_.eval_window((u_grid[1] - (base[1] + p)) * inv_halo, wy[p], dwy[p]);
                kernel_.eval_window((u_grid[2] - (base[2] + p)) * inv_halo, wz[p], dwz[p]);
                dwx[p] *= M_[0] * inv_halo;
                dwy[p] *= M_[1] * inv_halo;
                dwz[p] *= M_[2] * inv_halo;
            }

            double fs_x = 0.0, fs_y = 0.0, fs_z = 0.0;
            double phi_i = 0.0;

            for (int pz = 0; pz < P; ++pz) {
                int iz = (base[2] + pz) - g_lo[2] + halo;
                for (int py = 0; py < P; ++py) {
                    int iy = (base[1] + py) - g_lo[1] + halo;
                    for (int px = 0; px < P; ++px) {
                        int ix = (base[0] + px) - g_lo[0] + halo;
                        double phi_g = phi_halo[idx_halo(ix, iy, iz)];

                        phi_i += phi_g * (wx[px] * wy[py] * wz[pz]);
                        fs_x -= q * phi_g * dwx[px] * wy[py] * wz[pz];
                        fs_y -= q * phi_g * wx[px] * dwy[py] * wz[pz];
                        fs_z -= q * phi_g * wx[px] * wy[py] * dwz[pz];
                    }
                }
            }

            phi_mesh_local_out[i] = phi_i;
            sys.force[i][0] += b0[0] * fs_x + b1[0] * fs_y + b2[0] * fs_z;
            sys.force[i][1] += b0[1] * fs_x + b1[1] * fs_y + b2[1] * fs_z;
            sys.force[i][2] += b0[2] * fs_x + b1[2] * fs_y + b2[2] * fs_z;
        }

        virial_rec_out = {wxx, wyy, wzz, wxy, wxz, wyz};
        return e_rec_local;
    }

    double compute_self_energy(const SystemStorage& sys, size_t n_local) const noexcept {
        double q2_sum = 0.0;
        for (size_t i = 0; i < n_local; ++i) {
            q2_sum += sys.charge[i] * sys.charge[i];
        }
        return -coulomb_const_ * kernel_.self_energy_coeff() * q2_sum;
    }

    [[nodiscard]] const ProlateKernel& kernel() const noexcept { return kernel_; }
    [[nodiscard]] double coulomb_const() const noexcept { return coulomb_const_; }

private:
    MPI_Comm comm_;
    int rank_ = 0, nprocs_ = 1;
    std::array<int, 3> dims_{}, periods_{}, coords_{};
    std::array<int, 3> nbr_lo_{}, nbr_hi_{};
    std::array<int, 3> M_{};
    ProlateKernel kernel_;
    double coulomb_const_;

    std::vector<double> infl_x_, infl_y_, infl_z_;
    FFTWBatch1D fftw_x_, fftw_y_, fftw_z_;

    void precompute_influence_factors() {
        const double h_half = kernel_.support() * 0.5;
        auto build_1d = [&](int M, std::vector<double>& out) {
            out.resize(M);
            for (int m = 0; m < M; ++m) {
                int k = (m <= M / 2) ? m : m - M;
                double omega = (2.0 * M_PI * k * h_half) / M;
                double w_hat = kernel_.eval_window_fourier(omega) * h_half;
                out[m] = (std::abs(w_hat) > 1e-14) ? 1.0 / (w_hat * w_hat) : 0.0;
            }
        };
        build_1d(M_[0], infl_x_);
        build_1d(M_[1], infl_y_);
        build_1d(M_[2], infl_z_);
    }

    void fold_grid_halos(std::vector<double>& grid, std::array<int, 3> len, int halo) const {
        int nx = len[0] + 2 * halo, ny = len[1] + 2 * halo, nz = len[2] + 2 * halo;
        auto at = [&](int x, int y, int z) -> double& {
            return grid[(static_cast<size_t>(z) * ny + y) * nx + x];
        };

        for (int d = 0; d < 3; ++d) {
            int s0 = (d == 0) ? halo : nx;
            int s1 = (d == 1) ? halo : ny;
            int s2 = (d == 2) ? halo : nz;
            size_t count = static_cast<size_t>(s0) * s1 * s2;
            std::vector<double> send_lo(count), recv_hi(count), send_hi(count), recv_lo(count);

            size_t p = 0;
            for (int z = 0; z < s2; ++z)
                for (int y = 0; y < s1; ++y)
                    for (int x = 0; x < s0; ++x)
                        send_lo[p++] = at(x, y, z);

            MPI_Sendrecv(send_lo.data(), static_cast<int>(count), MPI_DOUBLE, nbr_lo_[d], 10 + d,
                         recv_hi.data(), static_cast<int>(count), MPI_DOUBLE, nbr_hi_[d], 10 + d,
                         comm_, MPI_STATUS_IGNORE);

            p = 0;
            for (int z = 0; z < s2; ++z)
                for (int y = 0; y < s1; ++y)
                    for (int x = 0; x < s0; ++x)
                        at(x + (d == 0 ? len[0] : 0),
                           y + (d == 1 ? len[1] : 0),
                           z + (d == 2 ? len[2] : 0)) += recv_hi[p++];

            p = 0;
            for (int z = 0; z < s2; ++z)
                for (int y = 0; y < s1; ++y)
                    for (int x = 0; x < s0; ++x)
                        send_hi[p++] = at(x + (d == 0 ? len[0] + halo : 0),
                                          y + (d == 1 ? len[1] + halo : 0),
                                          z + (d == 2 ? len[2] + halo : 0));

            MPI_Sendrecv(send_hi.data(), static_cast<int>(count), MPI_DOUBLE, nbr_hi_[d], 20 + d,
                         recv_lo.data(), static_cast<int>(count), MPI_DOUBLE, nbr_lo_[d], 20 + d,
                         comm_, MPI_STATUS_IGNORE);

            p = 0;
            for (int z = 0; z < s2; ++z)
                for (int y = 0; y < s1; ++y)
                    for (int x = 0; x < s0; ++x)
                        at(x + (d == 0 ? halo : 0),
                           y + (d == 1 ? halo : 0),
                           z + (d == 2 ? halo : 0)) += recv_lo[p++];
        }
    }

    void fill_grid_halos(std::vector<double>& grid, std::array<int, 3> len, int halo) const {
        int nx = len[0] + 2 * halo, ny = len[1] + 2 * halo, nz = len[2] + 2 * halo;
        auto at = [&](int x, int y, int z) -> double& {
            return grid[(static_cast<size_t>(z) * ny + y) * nx + x];
        };

        for (int d = 0; d < 3; ++d) {
            int s0 = (d == 0) ? halo : nx;
            int s1 = (d == 1) ? halo : ny;
            int s2 = (d == 2) ? halo : nz;
            size_t count = static_cast<size_t>(s0) * s1 * s2;
            std::vector<double> send_lo(count), recv_hi(count), send_hi(count), recv_lo(count);

            size_t p = 0;
            for (int z = 0; z < s2; ++z)
                for (int y = 0; y < s1; ++y)
                    for (int x = 0; x < s0; ++x)
                        send_lo[p++] = at(x + (d == 0 ? halo : 0),
                                          y + (d == 1 ? halo : 0),
                                          z + (d == 2 ? halo : 0));

            MPI_Sendrecv(send_lo.data(), static_cast<int>(count), MPI_DOUBLE, nbr_lo_[d], 30 + d,
                         recv_hi.data(), static_cast<int>(count), MPI_DOUBLE, nbr_hi_[d], 30 + d,
                         comm_, MPI_STATUS_IGNORE);

            p = 0;
            for (int z = 0; z < s2; ++z)
                for (int y = 0; y < s1; ++y)
                    for (int x = 0; x < s0; ++x)
                        at(x + (d == 0 ? len[0] + halo : 0),
                           y + (d == 1 ? len[1] + halo : 0),
                           z + (d == 2 ? len[2] + halo : 0)) = recv_hi[p++];

            p = 0;
            for (int z = 0; z < s2; ++z)
                for (int y = 0; y < s1; ++y)
                    for (int x = 0; x < s0; ++x)
                        send_hi[p++] = at(x + (d == 0 ? len[0] : 0),
                                          y + (d == 1 ? len[1] : 0),
                                          z + (d == 2 ? len[2] : 0));

            MPI_Sendrecv(send_hi.data(), static_cast<int>(count), MPI_DOUBLE, nbr_hi_[d], 40 + d,
                         recv_lo.data(), static_cast<int>(count), MPI_DOUBLE, nbr_lo_[d], 40 + d,
                         comm_, MPI_STATUS_IGNORE);

            p = 0;
            for (int z = 0; z < s2; ++z)
                for (int y = 0; y < s1; ++y)
                    for (int x = 0; x < s0; ++x)
                        at(x, y, z) = recv_lo[p++];
        }
    }

    void redistribute_bricks_to_zslabs(const std::vector<double>& brick,
                                       std::array<int, 3> g_lo, std::array<int, 3> g_hi,
                                       std::vector<std::complex<double>>& slab,
                                       int z_lo, int z_hi) const {
        std::vector<std::vector<double>> send_bufs(nprocs_);
        for (int iz = g_lo[2]; iz < g_hi[2]; ++iz) {
            int dst = std::min(nprocs_ - 1, (iz * nprocs_) / M_[2]);
            for (int iy = g_lo[1]; iy < g_hi[1]; ++iy) {
                for (int ix = g_lo[0]; ix < g_hi[0]; ++ix) {
                    double v = brick[((iz - g_lo[2]) * (g_hi[1] - g_lo[1]) + (iy - g_lo[1])) * (g_hi[0] - g_lo[0]) + (ix - g_lo[0])];
                    send_bufs[dst].push_back(static_cast<double>(ix));
                    send_bufs[dst].push_back(static_cast<double>(iy));
                    send_bufs[dst].push_back(static_cast<double>(iz));
                    send_bufs[dst].push_back(v);
                }
            }
        }
        alltoall_scatter_grid(send_bufs, [&](int ix, int iy, int iz, double v) {
            slab[((iz - z_lo) * M_[1] + iy) * M_[0] + ix] = {v, 0.0};
        });
    }

    void redistribute_zslabs_to_bricks(const std::vector<std::complex<double>>& slab,
                                       int z_lo, int z_hi,
                                       std::vector<double>& brick,
                                       std::array<int, 3> g_lo, std::array<int, 3> g_hi) const {
        std::vector<std::vector<double>> send_bufs(nprocs_);
        for (int iz = z_lo; iz < z_hi; ++iz) {
            int cz = std::min(dims_[2] - 1, (iz * dims_[2]) / M_[2]);
            for (int iy = 0; iy < M_[1]; ++iy) {
                int cy = std::min(dims_[1] - 1, (iy * dims_[1]) / M_[1]);
                for (int ix = 0; ix < M_[0]; ++ix) {
                    int cx = std::min(dims_[0] - 1, (ix * dims_[0]) / M_[0]);
                    int dst = 0;
                    std::array<int, 3> c{cx, cy, cz};
                    MPI_Cart_rank(comm_, c.data(), &dst);
                    double v = slab[((iz - z_lo) * M_[1] + iy) * M_[0] + ix].real();
                    send_bufs[dst].push_back(static_cast<double>(ix));
                    send_bufs[dst].push_back(static_cast<double>(iy));
                    send_bufs[dst].push_back(static_cast<double>(iz));
                    send_bufs[dst].push_back(v);
                }
            }
        }
        alltoall_scatter_grid(send_bufs, [&](int ix, int iy, int iz, double v) {
            brick[((iz - g_lo[2]) * (g_hi[1] - g_lo[1]) + (iy - g_lo[1])) * (g_hi[0] - g_lo[0]) + (ix - g_lo[0])] = v;
        });
    }

    template <typename Fn>
    void alltoall_scatter_grid(const std::vector<std::vector<double>>& send_bufs, Fn&& fn) const {
        std::vector<int> scounts(nprocs_), sdispls(nprocs_, 0);
        for (int r = 0; r < nprocs_; ++r) scounts[r] = static_cast<int>(send_bufs[r].size());
        std::vector<int> rcounts(nprocs_), rdispls(nprocs_, 0);
        MPI_Alltoall(scounts.data(), 1, MPI_INT, rcounts.data(), 1, MPI_INT, comm_);

        int tot_s = 0, tot_r = 0;
        for (int r = 0; r < nprocs_; ++r) {
            sdispls[r] = tot_s; tot_s += scounts[r];
            rdispls[r] = tot_r; tot_r += rcounts[r];
        }
        std::vector<double> sbuf(tot_s), rbuf(tot_r);
        for (int r = 0; r < nprocs_; ++r) {
            std::copy(send_bufs[r].begin(), send_bufs[r].end(), sbuf.begin() + sdispls[r]);
        }
        MPI_Alltoallv(sbuf.data(), scounts.data(), sdispls.data(), MPI_DOUBLE,
                      rbuf.data(), rcounts.data(), rdispls.data(), MPI_DOUBLE, comm_);

        for (int k = 0; k < tot_r; k += 4) {
            fn(static_cast<int>(rbuf[k]), static_cast<int>(rbuf[k + 1]),
               static_cast<int>(rbuf[k + 2]), rbuf[k + 3]);
        }
    }

    void transpose_zslab_to_xslab(const std::vector<std::complex<double>>& zslab, int z_lo, int z_hi,
                                  std::vector<std::complex<double>>& xslab, int x_lo, int x_hi) const {
        std::vector<std::vector<double>> sbufs(nprocs_);
        for (int iz = z_lo; iz < z_hi; ++iz) {
            for (int iy = 0; iy < M_[1]; ++iy) {
                for (int ix = 0; ix < M_[0]; ++ix) {
                    int dst = std::min(nprocs_ - 1, (ix * nprocs_) / M_[0]);
                    auto val = zslab[((iz - z_lo) * M_[1] + iy) * M_[0] + ix];
                    sbufs[dst].push_back(static_cast<double>(ix));
                    sbufs[dst].push_back(static_cast<double>(iy));
                    sbufs[dst].push_back(static_cast<double>(iz));
                    sbufs[dst].push_back(val.real());
                    sbufs[dst].push_back(val.imag());
                }
            }
        }
        alltoall_complex_grid(sbufs, [&](int ix, int iy, int iz, std::complex<double> v) {
            xslab[((ix - x_lo) * M_[1] + iy) * M_[2] + iz] = v;
        });
    }

    void transpose_xslab_to_zslab(const std::vector<std::complex<double>>& xslab, int x_lo, int x_hi,
                                  std::vector<std::complex<double>>& zslab, int z_lo, int z_hi) const {
        std::vector<std::vector<double>> sbufs(nprocs_);
        for (int ix = x_lo; ix < x_hi; ++ix) {
            for (int iy = 0; iy < M_[1]; ++iy) {
                for (int iz = 0; iz < M_[2]; ++iz) {
                    int dst = std::min(nprocs_ - 1, (iz * nprocs_) / M_[2]);
                    auto val = xslab[((ix - x_lo) * M_[1] + iy) * M_[2] + iz];
                    sbufs[dst].push_back(static_cast<double>(ix));
                    sbufs[dst].push_back(static_cast<double>(iy));
                    sbufs[dst].push_back(static_cast<double>(iz));
                    sbufs[dst].push_back(val.real());
                    sbufs[dst].push_back(val.imag());
                }
            }
        }
        alltoall_complex_grid(sbufs, [&](int ix, int iy, int iz, std::complex<double> v) {
            zslab[((iz - z_lo) * M_[1] + iy) * M_[0] + ix] = v;
        });
    }

    template <typename Fn>
    void alltoall_complex_grid(const std::vector<std::vector<double>>& send_bufs, Fn&& fn) const {
        std::vector<int> scounts(nprocs_), sdispls(nprocs_, 0);
        for (int r = 0; r < nprocs_; ++r) scounts[r] = static_cast<int>(send_bufs[r].size());
        std::vector<int> rcounts(nprocs_), rdispls(nprocs_, 0);
        MPI_Alltoall(scounts.data(), 1, MPI_INT, rcounts.data(), 1, MPI_INT, comm_);

        int tot_s = 0, tot_r = 0;
        for (int r = 0; r < nprocs_; ++r) {
            sdispls[r] = tot_s; tot_s += scounts[r];
            rdispls[r] = tot_r; tot_r += rcounts[r];
        }
        std::vector<double> sbuf(tot_s), rbuf(tot_r);
        for (int r = 0; r < nprocs_; ++r) {
            std::copy(send_bufs[r].begin(), send_bufs[r].end(), sbuf.begin() + sdispls[r]);
        }
        MPI_Alltoallv(sbuf.data(), scounts.data(), sdispls.data(), MPI_DOUBLE,
                      rbuf.data(), rcounts.data(), rdispls.data(), MPI_DOUBLE, comm_);

        for (int k = 0; k < tot_r; k += 5) {
            fn(static_cast<int>(rbuf[k]), static_cast<int>(rbuf[k + 1]),
               static_cast<int>(rbuf[k + 2]), {rbuf[k + 3], rbuf[k + 4]});
        }
    }
};

} // namespace qmmm
