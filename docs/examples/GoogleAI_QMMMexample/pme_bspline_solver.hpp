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

// ============================================================================
// 1. Cardinal B-Spline & Gaussian Ewald Screening Kernel (Standard Smooth PME)
//    API-compatible with ProlateKernel for direct solver substitution.
// ============================================================================
class BSplinePMEKernel {
public:
    BSplinePMEKernel(int order, double alpha, double r_cut)
        : P_(order), alpha_(alpha), r_cut_(r_cut) {
        if (P_ < 4 || P_ > 10 || (P_ % 2 != 0)) {
            throw std::invalid_argument("Smooth PME B-spline order P must be an even integer in [4, 10].");
        }
        if (alpha_ <= 0.0 || r_cut_ <= 0.0) {
            throw std::invalid_argument("Gaussian Ewald alpha and r_cut must be positive.");
        }
        precompute_moduli_nodes();
    }

    [[nodiscard]] int stencil_width() const noexcept { return P_; }
    [[nodiscard]] double alpha() const noexcept { return alpha_; }
    [[nodiscard]] double r_cut() const noexcept { return r_cut_; }

    // Evaluate Cardinal B-spline M_P(u) and derivative M'_P(u) for u in [0, P]
    // Using Cox-de Boor recurrence relation
    void eval_window_and_deriv(double u, double& w, double& dw_du) const noexcept {
        if (u <= 0.0 || u >= static_cast<double>(P_)) {
            w = 0.0;
            dw_du = 0.0;
            return;
        }
        // Stack buffer for up to P=10
        double M[12] = {0.0};
        int k = static_cast<int>(std::floor(u));
        if (k >= P_) k = P_ - 1;
        if (k < 0) k = 0;
        M[k] = 1.0;

        // Build up to order P - 1 first to get both M_P and M'_P
        for (int m = 2; m <= P_ - 1; ++m) {
            for (int j = std::min(k, P_ - 1); j >= std::max(0, k - m + 1); --j) {
                double d1 = (u - j) / static_cast<double>(m - 1);
                double d2 = (j + m - u) / static_cast<double>(m - 1);
                M[j] = d1 * M[j] + d2 * M[j + 1];
            }
        }

        // Derivative identity: M'_P(u) = M_{P-1}(u) - M_{P-1}(u - 1)
        // Value identity:      M_P(u)  = (u / (P-1)) M_{P-1}(u) + ((P - u) / (P-1)) M_{P-1}(u - 1)
        const double inv_Pm1 = 1.0 / static_cast<double>(P_ - 1);
        const double m_curr = M[0];
        const double m_prev = M[1];
        w = (u * m_curr + (static_cast<double>(P_) - u) * m_prev) * inv_Pm1;
        dw_du = m_curr - m_prev;
    }

    // Evaluate all P B-spline weights and derivatives simultaneously for fractional offset delta in [0, 1)
    // Grid indices are base + 0, base + 1, ..., base + P - 1
    void eval_bspline_array(double delta, double* w, double* dw_du) const noexcept {
        // Standard Essmann et al. (J. Chem. Phys. 103, 8577, 1995) recurrence
        w[0] = 1.0 - delta;
        w[1] = delta;

        for (int k = 3; k <= P_ - 1; ++k) {
            double div = 1.0 / static_cast<double>(k - 1);
            w[k - 1] = div * delta * w[k - 2];
            for (int j = 1; j <= k - 2; ++j) {
                w[k - 1 - j] = div * ((delta + j) * w[k - 2 - j] + (k - j - delta) * w[k - 1 - j]);
            }
            w[0] = div * (1.0 - delta) * w[0];
        }

        // Derivatives at order P from order P - 1
        dw_du[0] = -w[0];
        for (int j = 1; j <= P_ - 2; ++j) {
            dw_du[j] = w[j - 1] - w[j];
        }
        dw_du[P_ - 1] = w[P_ - 2];

        // Final step to order P
        double div = 1.0 / static_cast<double>(P_ - 1);
        w[P_ - 1] = div * delta * w[P_ - 2];
        for (int j = 1; j <= P_ - 2; ++j) {
            w[P_ - 1 - j] = div * ((delta + j) * w[P_ - 2 - j] + (P_ - j - delta) * w[P_ - 1 - j]);
        }
        w[0] = div * (1.0 - delta) * w[0];
    }

    // Cardinal B-spline Fourier modulus |b(m)|^2 for integer grid mode m and grid dimension N
    [[nodiscard]] double bspline_modulus_sq(int m, int N) const noexcept {
        if (m == 0) return 1.0;
        const double two_pi_m_over_N = (2.0 * M_PI * static_cast<double>(m)) / static_cast<double>(N);
        double re = 0.0, im = 0.0;
        for (int k = 0; k <= P_ - 2; ++k) {
            double angle = two_pi_m_over_N * static_cast<double>(k);
            re += M_nodes_[k] * std::cos(angle);
            im += M_nodes_[k] * std::sin(angle);
        }
        return re * re + im * im;
    }

    // Real-space Gaussian screening function f_sr(r) = erfc(alpha * r) and df_sr / dr
    void eval_sr(double r, double& f_sr, double& df_sr_dr) const noexcept {
        const double ar = alpha_ * r;
        f_sr = std::erfc(ar);
        // d/dr erfc(alpha * r) = -(2 * alpha / sqrt(pi)) * exp(-(alpha * r)^2)
        constexpr double two_over_sqrt_pi = 1.12837916709551257390;
        df_sr_dr = -two_over_sqrt_pi * alpha_ * std::exp(-ar * ar);
    }

    // Self-energy coefficient: V_mesh(0) = lim_{r->0} (1 - erfc(alpha * r))/r = 2 * alpha / sqrt(pi)
    [[nodiscard]] double self_energy_coeff() const noexcept {
        constexpr double two_over_sqrt_pi = 1.12837916709551257390;
        return two_over_sqrt_pi * alpha_;
    }

private:
    int P_;
    double alpha_;
    double r_cut_;
    std::vector<double> M_nodes_;

    void precompute_moduli_nodes() {
        // Compute M_P(k + 1) for k = 0 .. P - 2 using exact recurrence
        std::vector<double> w(P_, 0.0);
        w[0] = 1.0;
        for (int m = 2; m <= P_; ++m) {
            double inv_mm1 = 1.0 / static_cast<double>(m - 1);
            for (int j = m - 1; j >= 1; --j) {
                w[j] = inv_mm1 * (static_cast<double>(j) * w[j] + static_cast<double>(m - j) * w[j - 1]);
            }
            w[0] = 0.0;
        }
        M_nodes_.resize(P_ - 1);
        for (int k = 0; k <= P_ - 2; ++k) {
            M_nodes_[k] = w[k + 1];
        }
    }
};

// ============================================================================
// 2. RAII FFTW3 Batched 1D Complex Transform Wrapper
// ============================================================================
class PMEFFTWBatch1D {
public:
    using Complex = std::complex<double>;

    PMEFFTWBatch1D() = default;
    ~PMEFFTWBatch1D() { destroy(); }

    PMEFFTWBatch1D(const PMEFFTWBatch1D&) = delete;
    PMEFFTWBatch1D& operator=(const PMEFFTWBatch1D&) = delete;

    void configure(int n, int howmany) {
        if (n == n_ && howmany == howmany_ && fwd_plan_ != nullptr) return;
        destroy();
        n_ = n;
        howmany_ = howmany;
        if (n_ <= 0 || howmany_ <= 0) return;

        std::vector<Complex> scratch(static_cast<size_t>(n_) * howmany_);
        auto* ptr = reinterpret_cast<fftw_complex*>(scratch.data());

        fwd_plan_ = fftw_plan_many_dft(
            1, &n_, howmany_,
            ptr, nullptr, 1, n_,
            ptr, nullptr, 1, n_,
            FFTW_FORWARD, FFTW_ESTIMATE);

        bwd_plan_ = fftw_plan_many_dft(
            1, &n_, howmany_,
            ptr, nullptr, 1, n_,
            ptr, nullptr, 1, n_,
            FFTW_BACKWARD, FFTW_ESTIMATE);

        if (!fwd_plan_ || !bwd_plan_) {
            throw std::runtime_error("Failed to create FFTW3 batch plan for Smooth PME.");
        }
    }

    void execute_forward(Complex* data) const noexcept {
        if (fwd_plan_) {
            fftw_execute_dft(fwd_plan_,
                             reinterpret_cast<fftw_complex*>(data),
                             reinterpret_cast<fftw_complex*>(data));
        }
    }

    void execute_backward(Complex* data) const noexcept {
        if (bwd_plan_) {
            fftw_execute_dft(bwd_plan_,
                             reinterpret_cast<fftw_complex*>(data),
                             reinterpret_cast<fftw_complex*>(data));
        }
    }

private:
    int n_ = 0;
    int howmany_ = 0;
    fftw_plan fwd_plan_ = nullptr;
    fftw_plan bwd_plan_ = nullptr;

    void destroy() noexcept {
        if (fwd_plan_) { fftw_destroy_plan(fwd_plan_); fwd_plan_ = nullptr; }
        if (bwd_plan_) { fftw_destroy_plan(bwd_plan_); bwd_plan_ = nullptr; }
    }
};

// ============================================================================
// 3. Distributed MPI Smooth PME Solver (Gaussian Ewald + Cardinal B-Splines)
//    Drop-in counterpart to ESPProlateSolver for direct accuracy/speed comparison.
// ============================================================================
class PMEBSplineSolver {
public:
    using Complex = std::complex<double>;

    // Coulomb constant in kcal/(mol * A * e^2)
    static constexpr double COULOMB_CONST = 332.06371329919216;

    PMEBSplineSolver(MPI_Comm comm,
                     const std::array<int, 3>& grid_dims,
                     int order,
                     double alpha,
                     double r_cut)
        : comm_(comm),
          N_(grid_dims),
          P_(order),
          alpha_(alpha),
          r_cut_(r_cut),
          kernel_(order, alpha, r_cut) {
        MPI_Comm_rank(comm_, &rank_);
        MPI_Comm_size(comm_, &nprocs_);
        setup_slab_decomposition();
    }

    [[nodiscard]] const BSplinePMEKernel& kernel() const noexcept { return kernel_; }
    [[nodiscard]] double alpha() const noexcept { return alpha_; }
    [[nodiscard]] std::array<int, 3> grid_dims() const noexcept { return N_; }

    // ------------------------------------------------------------------------
    // A. Real-Space Short-Range Gaussian Ewald (erfc(alpha * r) / r)
    //    Uses the exact same half-shell Verlet neighbor list & skips QM-QM pairs.
    // ------------------------------------------------------------------------
    double compute_real_space(SystemStorage& sys,
                              const QMMMNeighborList& nlist,
                              size_t n_local,
                              std::array<double, 6>& virial_out) const noexcept {
        const double r_cut_sq = r_cut_ * r_cut_;
        const auto& offsets = nlist.vdw_offsets();
        const auto& neighbors = nlist.vdw_neighbors();

        double e_real = 0.0;
        double wxx = 0.0, wyy = 0.0, wzz = 0.0;
        double wxy = 0.0, wxz = 0.0, wyz = 0.0;

        for (size_t i = 0; i < n_local; ++i) {
            const double qi = sys.charge[i];
            if (std::abs(qi) < 1e-15) continue;

            const bool i_is_qm = (sys.region[i] == Region::QM);
            const Vec3 pi = sys.pos[i];

            const uint32_t begin = offsets[i];
            const uint32_t end = offsets[i + 1];

            for (uint32_t idx = begin; idx < end; ++idx) {
                const uint32_t j = neighbors[idx];
                if (i_is_qm && sys.region[j] == Region::QM) continue;

                const double qj = sys.charge[j];
                if (std::abs(qj) < 1e-15) continue;

                const double dx = pi[0] - sys.pos[j][0];
                const double dy = pi[1] - sys.pos[j][1];
                const double dz = pi[2] - sys.pos[j][2];
                const double r2 = dx * dx + dy * dy + dz * dz;

                if (r2 < r_cut_sq && r2 > 1e-18) {
                    const double r = std::sqrt(r2);
                    const double inv_r = 1.0 / r;
                    const double inv_r2 = inv_r * inv_r;

                    double f_sr = 0.0, df_sr_dr = 0.0;
                    kernel_.eval_sr(r, f_sr, df_sr_dr);

                    const double qiqj = COULOMB_CONST * qi * qj;
                    e_real += qiqj * f_sr * inv_r;

                    const double f_over_r = qiqj * (f_sr * inv_r - df_sr_dr) * inv_r2;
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
        return e_real;
    }

    // ------------------------------------------------------------------------
    // B. Reciprocal-Space Smooth PME (B-spline Spread -> FFTW3 3D -> Gather + Potential)
    //    Single-pass inline readout of per-atom mesh potential phi_mesh_local.
    // ------------------------------------------------------------------------
    double compute_reciprocal_space_with_potential(SystemStorage& sys,
                                                   size_t n_local,
                                                   const TriclinicBox& box,
                                                   std::array<double, 6>& virial_rec_out,
                                                   std::vector<double>& phi_mesh_local) {
        const int Nx = N_[0], Ny = N_[1], Nz = N_[2];
        const size_t total_grid = static_cast<size_t>(Nx) * Ny * Nz;

        // 1. Spread local charges onto fractional grid using Cardinal B-splines
        std::vector<double> local_rho(total_grid, 0.0);
        std::vector<double> wx(P_), dwx(P_), wy(P_), dwy(P_), wz(P_), dwz(P_);

        for (size_t i = 0; i < n_local; ++i) {
            const double qi = sys.charge[i];
            if (std::abs(qi) < 1e-15) continue;

            Vec3 s = box.to_fractional(sys.pos[i]);
            s[0] -= std::floor(s[0]);
            s[1] -= std::floor(s[1]);
            s[2] -= std::floor(s[2]);

            const double gx = s[0] * Nx;
            const double gy = s[1] * Ny;
            const double gz = s[2] * Nz;

            const int ix0 = static_cast<int>(std::floor(gx));
            const int iy0 = static_cast<int>(std::floor(gy));
            const int iz0 = static_cast<int>(std::floor(gz));

            kernel_.eval_bspline_array(gx - ix0, wx.data(), dwx.data());
            kernel_.eval_bspline_array(gy - iy0, wy.data(), dwy.data());
            kernel_.eval_bspline_array(gz - iz0, wz.data(), dwz.data());

            // In Essmann convention, grid indices are (ix0 - P + 1 + a) mod Nx
            // Reversing the weight array maps [0..P-1] directly to (ix0 + a) mod Nx
            for (int a = 0; a < P_; ++a) {
                int ix = wrap_index(ix0 - P_ + 1 + a, Nx);
                double w_xa = qi * wx[P_ - 1 - a];
                for (int b = 0; b < P_; ++b) {
                    int iy = wrap_index(iy0 - P_ + 1 + b, Ny);
                    double w_xab = w_xa * wy[P_ - 1 - b];
                    for (int c = 0; c < P_; ++c) {
                        int iz = wrap_index(iz0 - P_ + 1 + c, Nz);
                        local_rho[(static_cast<size_t>(ix) * Ny + iy) * Nz + iz] += w_xab * wz[P_ - 1 - c];
                    }
                }
            }
        }

        // 2. Reduce fractional charge density onto distributed X-slabs
        std::vector<double> global_rho(total_grid, 0.0);
        MPI_Allreduce(local_rho.data(), global_rho.data(), static_cast<int>(total_grid),
                      MPI_DOUBLE, MPI_SUM, comm_);

        std::vector<Complex> slab_x(static_cast<size_t>(nx_local_) * Ny * Nz);
        for (int lx = 0; lx < nx_local_; ++lx) {
            int gx = x_start_ + lx;
            for (int y = 0; y < Ny; ++y) {
                for (int z = 0; z < Nz; ++z) {
                    slab_x[(static_cast<size_t>(lx) * Ny + y) * Nz + z] =
                        Complex(global_rho[(static_cast<size_t>(gx) * Ny + y) * Nz + z], 0.0);
                }
            }
        }

        // 3. Distributed 3D FFT via FFTW3 + MPI_Alltoallv Slab Transpose
        fft_z_.configure(Nz, nx_local_ * Ny);
        if (nx_local_ * Ny > 0) fft_z_.execute_forward(slab_x.data());

        fft_y_.configure(Ny, nx_local_ * Nz);
        if (nx_local_ > 0) {
            std::vector<Complex> line_y(static_cast<size_t>(nx_local_) * Nz * Ny);
            for (int lx = 0; lx < nx_local_; ++lx) {
                for (int y = 0; y < Ny; ++y) {
                    for (int z = 0; z < Nz; ++z) {
                        line_y[(static_cast<size_t>(lx) * Nz + z) * Ny + y] =
                            slab_x[(static_cast<size_t>(lx) * Ny + y) * Nz + z];
                    }
                }
            }
            fft_y_.execute_forward(line_y.data());
            for (int lx = 0; lx < nx_local_; ++lx) {
                for (int y = 0; y < Ny; ++y) {
                    for (int z = 0; z < Nz; ++z) {
                        slab_x[(static_cast<size_t>(lx) * Ny + y) * Nz + z] =
                            line_y[(static_cast<size_t>(lx) * Nz + z) * Ny + y];
                    }
                }
            }
        }

        std::vector<Complex> slab_y(static_cast<size_t>(ny_local_) * Nx * Nz);
        transpose_x_to_y(slab_x, slab_y);

        fft_x_.configure(Nx, ny_local_ * Nz);
        if (ny_local_ > 0) {
            std::vector<Complex> line_x(static_cast<size_t>(ny_local_) * Nz * Nx);
            for (int ly = 0; ly < ny_local_; ++ly) {
                for (int x = 0; x < Nx; ++x) {
                    for (int z = 0; z < Nz; ++z) {
                        line_x[(static_cast<size_t>(ly) * Nz + z) * Nx + x] =
                            slab_y[(static_cast<size_t>(ly) * Nx + x) * Nz + z];
                    }
                }
            }
            fft_x_.execute_forward(line_x.data());
            for (int ly = 0; ly < ny_local_; ++ly) {
                for (int x = 0; x < Nx; ++x) {
                    for (int z = 0; z < Nz; ++z) {
                        slab_y[(static_cast<size_t>(ly) * Nx + x) * Nz + z] =
                            line_x[(static_cast<size_t>(ly) * Nz + z) * Nx + x];
                    }
                }
            }
        }

        // 4. Triclinic Reciprocal-Space Influence Function (Gaussian + B-Spline Deconvolution)
        const double detH = box.H[0][0] * (box.H[1][1] * box.H[2][2] - box.H[1][2] * box.H[2][1])
                          - box.H[0][1] * (box.H[1][0] * box.H[2][2] - box.H[1][2] * box.H[2][0])
                          + box.H[0][2] * (box.H[1][0] * box.H[2][1] - box.H[1][1] * box.H[2][0]);
        const double vol = std::abs(detH);
        const double inv_vol = 1.0 / vol;
        const double four_alpha_sq = 4.0 * alpha_ * alpha_;

        Vec3 b1{box.H_inv[0][0], box.H_inv[1][0], box.H_inv[2][0]};
        Vec3 b2{box.H_inv[0][1], box.H_inv[1][1], box.H_inv[2][1]};
        Vec3 b3{box.H_inv[0][2], box.H_inv[1][2], box.H_inv[2][2]};

        std::vector<double> mod_x(Nx), mod_y(Ny), mod_z(Nz);
        for (int mx = 0; mx < Nx; ++mx) mod_x[mx] = kernel_.bspline_modulus_sq(mx, Nx);
        for (int my = 0; my < Ny; ++my) mod_y[my] = kernel_.bspline_modulus_sq(my, Ny);
        for (int mz = 0; mz < Nz; ++mz) mod_z[mz] = kernel_.bspline_modulus_sq(mz, Nz);

        double local_e_rec = 0.0;
        double lwxx = 0.0, lwyy = 0.0, lwzz = 0.0;
        double lwxy = 0.0, lwxz = 0.0, lwyz = 0.0;

        for (int ly = 0; ly < ny_local_; ++ly) {
            const int my_raw = y_start_ + ly;
            const int my = (my_raw <= Ny / 2) ? my_raw : (my_raw - Ny);
            const double b_y2 = mod_y[my_raw];

            for (int mx_raw = 0; mx_raw < Nx; ++mx_raw) {
                const int mx = (mx_raw <= Nx / 2) ? mx_raw : (mx_raw - Nx);
                const double b_xy2 = mod_x[mx_raw] * b_y2;

                for (int mz_raw = 0; mz_raw < Nz; ++mz_raw) {
                    const size_t idx = (static_cast<size_t>(ly) * Nx + mx_raw) * Nz + mz_raw;
                    if (mx_raw == 0 && my_raw == 0 && mz_raw == 0) {
                        slab_y[idx] = Complex(0.0, 0.0);
                        continue;
                    }

                    const int mz = (mz_raw <= Nz / 2) ? mz_raw : (mz_raw - Nz);
                    const double kx = 2.0 * M_PI * (mx * b1[0] + my * b2[0] + mz * b3[0]);
                    const double ky = 2.0 * M_PI * (mx * b1[1] + my * b2[1] + mz * b3[1]);
                    const double kz = 2.0 * M_PI * (mx * b1[2] + my * b2[2] + mz * b3[2]);
                    const double k2 = kx * kx + ky * ky + kz * kz;

                    // Standard Smooth PME Green's function:
                    // G(k) = (4*pi / (V * k^2)) * exp(-k^2 / (4 * alpha^2)) / (|b_x|^2 |b_y|^2 |b_z|^2)
                    const double b_xyz2 = std::max(1e-16, b_xy2 * mod_z[mz_raw]);
                    const double exp_fac = std::exp(-k2 / four_alpha_sq);
                    const double G_k = (4.0 * M_PI * inv_vol / k2) * exp_fac / b_xyz2;

                    const Complex rho_k = slab_y[idx];
                    const double rho_sq = std::norm(rho_k);
                    const double e_mode = 0.5 * COULOMB_CONST * G_k * rho_sq;
                    local_e_rec += e_mode;

                    // Reciprocal virial factor: (2 / k^2) * (1 + k^2 / (4 * alpha^2))
                    const double vir_fac = e_mode * (2.0 / k2) * (1.0 + k2 / four_alpha_sq);
                    lwxx += vir_fac * kx * kx;
                    lwyy += vir_fac * ky * ky;
                    lwzz += vir_fac * kz * kz;
                    lwxy += vir_fac * kx * ky;
                    lwxz += vir_fac * kx * kz;
                    lwyz += vir_fac * ky * kz;

                    slab_y[idx] = rho_k * (COULOMB_CONST * G_k);
                }
            }
        }

        // 5. Inverse 3D FFT via FFTW3
        if (ny_local_ > 0) {
            std::vector<Complex> line_x(static_cast<size_t>(ny_local_) * Nz * Nx);
            for (int ly = 0; ly < ny_local_; ++ly) {
                for (int x = 0; x < Nx; ++x) {
                    for (int z = 0; z < Nz; ++z) {
                        line_x[(static_cast<size_t>(ly) * Nz + z) * Nx + x] =
                            slab_y[(static_cast<size_t>(ly) * Nx + x) * Nz + z];
                    }
                }
            }
            fft_x_.execute_backward(line_x.data());
            for (int ly = 0; ly < ny_local_; ++ly) {
                for (int x = 0; x < Nx; ++x) {
                    for (int z = 0; z < Nz; ++z) {
                        slab_y[(static_cast<size_t>(ly) * Nx + x) * Nz + z] =
                            line_x[(static_cast<size_t>(ly) * Nz + z) * Nx + x];
                    }
                }
            }
        }

        transpose_y_to_x(slab_y, slab_x);

        if (nx_local_ > 0) {
            std::vector<Complex> line_y(static_cast<size_t>(nx_local_) * Nz * Ny);
            for (int lx = 0; lx < nx_local_; ++lx) {
                for (int y = 0; y < Ny; ++y) {
                    for (int z = 0; z < Nz; ++z) {
                        line_y[(static_cast<size_t>(lx) * Nz + z) * Ny + y] =
                            slab_x[(static_cast<size_t>(lx) * Ny + y) * Nz + z];
                    }
                }
            }
            fft_y_.execute_backward(line_y.data());
            for (int lx = 0; lx < nx_local_; ++lx) {
                for (int y = 0; y < Ny; ++y) {
                    for (int z = 0; z < Nz; ++z) {
                        slab_x[(static_cast<size_t>(lx) * Ny + y) * Nz + z] =
                            line_y[(static_cast<size_t>(lx) * Nz + z) * Ny + y];
                    }
                }
            }
        }

        if (nx_local_ * Ny > 0) fft_z_.execute_backward(slab_x.data());

        // 6. Gather real-space potential grid Phi(r) and interpolate BOTH forces & phi_mesh_local
        std::vector<double> local_phi_slab(total_grid, 0.0);
        for (int lx = 0; lx < nx_local_; ++lx) {
            int gx = x_start_ + lx;
            for (int y = 0; y < Ny; ++y) {
                for (int z = 0; z < Nz; ++z) {
                    local_phi_slab[(static_cast<size_t>(gx) * Ny + y) * Nz + z] =
                        slab_x[(static_cast<size_t>(lx) * Ny + y) * Nz + z].real();
                }
            }
        }

        std::vector<double> phi_grid(total_grid, 0.0);
        MPI_Allreduce(local_phi_slab.data(), phi_grid.data(), static_cast<int>(total_grid),
                      MPI_DOUBLE, MPI_SUM, comm_);

        phi_mesh_local.assign(n_local, 0.0);

        for (size_t i = 0; i < n_local; ++i) {
            const double qi = sys.charge[i];
            Vec3 s = box.to_fractional(sys.pos[i]);
            s[0] -= std::floor(s[0]);
            s[1] -= std::floor(s[1]);
            s[2] -= std::floor(s[2]);

            const double gx = s[0] * Nx;
            const double gy = s[1] * Ny;
            const double gz = s[2] * Nz;

            const int ix0 = static_cast<int>(std::floor(gx));
            const int iy0 = static_cast<int>(std::floor(gy));
            const int iz0 = static_cast<int>(std::floor(gz));

            kernel_.eval_bspline_array(gx - ix0, wx.data(), dwx.data());
            kernel_.eval_bspline_array(gy - iy0, wy.data(), dwy.data());
            kernel_.eval_bspline_array(gz - iz0, wz.data(), dwz.data());

            double phi_i = 0.0;
            double dphi_dsx = 0.0, dphi_dsy = 0.0, dphi_dsz = 0.0;

            for (int a = 0; a < P_; ++a) {
                int ix = wrap_index(ix0 - P_ + 1 + a, Nx);
                double w_xa = wx[P_ - 1 - a];
                double dw_xa = dwx[P_ - 1 - a] * Nx;
                for (int b = 0; b < P_; ++b) {
                    int iy = wrap_index(iy0 - P_ + 1 + b, Ny);
                    double w_yb = wy[P_ - 1 - b];
                    double dw_yb = dwy[P_ - 1 - b] * Ny;
                    for (int c = 0; c < P_; ++c) {
                        int iz = wrap_index(iz0 - P_ + 1 + c, Nz);
                        double w_zc = wz[P_ - 1 - c];
                        double dw_zc = dwz[P_ - 1 - c] * Nz;

                        double phi_g = phi_grid[(static_cast<size_t>(ix) * Ny + iy) * Nz + iz];
                        phi_i    += phi_g * (w_xa  * w_yb  * w_zc);
                        dphi_dsx += phi_g * (dw_xa * w_yb  * w_zc);
                        dphi_dsy += phi_g * (w_xa  * dw_yb * w_zc);
                        dphi_dsz += phi_g * (w_xa  * w_yb  * dw_zc);
                    }
                }
            }

            phi_mesh_local[i] = phi_i;

            if (std::abs(qi) >= 1e-15) {
                double fs_x = -qi * dphi_dsx;
                double fs_y = -qi * dphi_dsy;
                double fs_z = -qi * dphi_dsz;

                sys.force[i][0] += box.H_inv[0][0] * fs_x + box.H_inv[1][0] * fs_y + box.H_inv[2][0] * fs_z;
                sys.force[i][1] += box.H_inv[0][1] * fs_x + box.H_inv[1][1] * fs_y + box.H_inv[2][1] * fs_z;
                sys.force[i][2] += box.H_inv[0][2] * fs_x + box.H_inv[1][2] * fs_y + box.H_inv[2][2] * fs_z;
            }
        }

        double global_e_rec = 0.0;
        std::array<double, 6> local_vir = {lwxx, lwyy, lwzz, lwxy, lwxz, lwyz};
        MPI_Allreduce(&local_e_rec, &global_e_rec, 1, MPI_DOUBLE, MPI_SUM, comm_);
        MPI_Allreduce(local_vir.data(), virial_rec_out.data(), 6, MPI_DOUBLE, MPI_SUM, comm_);

        return global_e_rec;
    }

    // ------------------------------------------------------------------------
    // C. Self-Energy Subtraction (E_self = -(alpha / sqrt(pi)) * sum_i q_i^2)
    // ------------------------------------------------------------------------
    double compute_self_energy(const SystemStorage& sys, size_t n_local) const noexcept {
        double q2_sum = 0.0;
        for (size_t i = 0; i < n_local; ++i) {
            q2_sum += sys.charge[i] * sys.charge[i];
        }
        return -0.5 * COULOMB_CONST * kernel_.self_energy_coeff() * q2_sum;
    }

private:
    MPI_Comm comm_;
    int rank_ = 0, nprocs_ = 1;
    std::array<int, 3> N_;
    int P_;
    double alpha_, r_cut_;
    BSplinePMEKernel kernel_;

    int x_start_ = 0, nx_local_ = 0;
    int y_start_ = 0, ny_local_ = 0;
    std::vector<int> x_starts_, x_counts_;
    std::vector<int> y_starts_, y_counts_;

    PMEFFTWBatch1D fft_x_, fft_y_, fft_z_;

    static constexpr int wrap_index(int idx, int dim) noexcept {
        int m = idx % dim;
        return m < 0 ? m + dim : m;
    }

    void setup_slab_decomposition() {
        x_starts_.resize(nprocs_);
        x_counts_.resize(nprocs_);
        y_starts_.resize(nprocs_);
        y_counts_.resize(nprocs_);

        for (int r = 0; r < nprocs_; ++r) {
            int base_x = N_[0] / nprocs_, rem_x = N_[0] % nprocs_;
            x_counts_[r] = base_x + (r < rem_x ? 1 : 0);
            x_starts_[r] = r * base_x + std::min(r, rem_x);

            int base_y = N_[1] / nprocs_, rem_y = N_[1] % nprocs_;
            y_counts_[r] = base_y + (r < rem_y ? 1 : 0);
            y_starts_[r] = r * base_y + std::min(r, rem_y);
        }
        x_start_ = x_starts_[rank_];
        nx_local_ = x_counts_[rank_];
        y_start_ = y_starts_[rank_];
        ny_local_ = y_counts_[rank_];
    }

    void transpose_x_to_y(const std::vector<Complex>& slab_x, std::vector<Complex>& slab_y) const {
        const int Nx = N_[0], Ny = N_[1], Nz = N_[2];
        std::vector<int> send_counts(nprocs_), send_displs(nprocs_);
        std::vector<int> recv_counts(nprocs_), recv_displs(nprocs_);

        int s_off = 0, r_off = 0;
        for (int r = 0; r < nprocs_; ++r) {
            send_counts[r] = nx_local_ * y_counts_[r] * Nz;
            send_displs[r] = s_off;
            s_off += send_counts[r];

            recv_counts[r] = x_counts_[r] * ny_local_ * Nz;
            recv_displs[r] = r_off;
            r_off += recv_counts[r];
        }

        std::vector<Complex> send_buf(s_off);
        for (int r = 0; r < nprocs_; ++r) {
            int dst = send_displs[r];
            for (int lx = 0; lx < nx_local_; ++lx) {
                for (int ly = 0; ly < y_counts_[r]; ++ly) {
                    int gy = y_starts_[r] + ly;
                    for (int z = 0; z < Nz; ++z) {
                        send_buf[dst++] = slab_x[(static_cast<size_t>(lx) * Ny + gy) * Nz + z];
                    }
                }
            }
        }

        std::vector<Complex> recv_buf(r_off);
        MPI_Alltoallv(send_buf.data(), send_counts.data(), send_displs.data(), MPI_CXX_DOUBLE_COMPLEX,
                      recv_buf.data(), recv_counts.data(), recv_displs.data(), MPI_CXX_DOUBLE_COMPLEX, comm_);

        for (int r = 0; r < nprocs_; ++r) {
            int src = recv_displs[r];
            for (int lx = 0; lx < x_counts_[r]; ++lx) {
                int gx = x_starts_[r] + lx;
                for (int ly = 0; ly < ny_local_; ++ly) {
                    for (int z = 0; z < Nz; ++z) {
                        slab_y[(static_cast<size_t>(ly) * Nx + gx) * Nz + z] = recv_buf[src++];
                    }
                }
            }
        }
    }

    void transpose_y_to_x(const std::vector<Complex>& slab_y, std::vector<Complex>& slab_x) const {
        const int Nx = N_[0], Ny = N_[1], Nz = N_[2];
        std::vector<int> send_counts(nprocs_), send_displs(nprocs_);
        std::vector<int> recv_counts(nprocs_), recv_displs(nprocs_);

        int s_off = 0, r_off = 0;
        for (int r = 0; r < nprocs_; ++r) {
            send_counts[r] = x_counts_[r] * ny_local_ * Nz;
            send_displs[r] = s_off;
            s_off += send_counts[r];

            recv_counts[r] = nx_local_ * y_counts_[r] * Nz;
            recv_displs[r] = r_off;
            r_off += recv_counts[r];
        }

        std::vector<Complex> send_buf(s_off);
        for (int r = 0; r < nprocs_; ++r) {
            int dst = send_displs[r];
            for (int lx = 0; lx < x_counts_[r]; ++lx) {
                int gx = x_starts_[r] + lx;
                for (int ly = 0; ly < ny_local_; ++ly) {
                    for (int z = 0; z < Nz; ++z) {
                        send_buf[dst++] = slab_y[(static_cast<size_t>(ly) * Nx + gx) * Nz + z];
                    }
                }
            }
        }

        std::vector<Complex> recv_buf(r_off);
        MPI_Alltoallv(send_buf.data(), send_counts.data(), send_displs.data(), MPI_CXX_DOUBLE_COMPLEX,
                      recv_buf.data(), recv_counts.data(), recv_displs.data(), MPI_CXX_DOUBLE_COMPLEX, comm_);

        for (int r = 0; r < nprocs_; ++r) {
            int src = recv_displs[r];
            for (int lx = 0; lx < nx_local_; ++lx) {
                for (int ly = 0; ly < y_counts_[r]; ++ly) {
                    int gy = y_starts_[r] + ly;
                    for (int z = 0; z < Nz; ++z) {
                        slab_x[(static_cast<size_t>(lx) * Ny + gy) * Nz + z] = recv_buf[src++];
                    }
                }
            }
        }
    }
};

} // namespace qmmm
