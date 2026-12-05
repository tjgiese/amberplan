# Electrostatic Formulations: ESP Prolate, Smooth PME, QM/MM Decoupling & Charge-Response Gradients

This document details the exact mathematical formulations implemented in `esp_prolate_solver_pot.hpp`, `pme_bspline_solver.hpp`, `qmmm_esp_decoupling.hpp`, `qmmm_dynamic_charges.hpp`, and `qmmm_charge_response.hpp`.

---

## 1. General Triclinic Lattice & Ewald Splitting

Let $\mathbf{H} = [\mathbf{a}, \mathbf{b}, \mathbf{c}] \in \mathbb{R}^{3\times 3}$ denote the simulation cell matrix whose columns are the primitive lattice vectors, with cell volume $V = \det(\mathbf{H}) = \mathbf{a} \cdot (\mathbf{b} \times \mathbf{c})$.

- **Direct-space mapping:** Cartesian coordinates $\mathbf{r}$ and fractional coordinates $\mathbf{s} \in [0, 1)^3$ satisfy
  $$\mathbf{s} = \mathbf{H}^{-1}\mathbf{r}, \qquad \mathbf{r} = \mathbf{H}\mathbf{s}.$$
- **Reciprocal lattice vectors:** For integer Miller indices $\mathbf{m} = (m_x, m_y, m_z) \in \mathbb{Z}^3$, the reciprocal wavevectors are
  $$\mathbf{k}(\mathbf{m}) = 2\pi \mathbf{H}^{-\mathsf{T}} \mathbf{m}, \qquad \mathbf{k} \cdot \mathbf{r} = 2\pi \mathbf{m} \cdot \mathbf{s}.$$

### Unified Real/Reciprocal Pairwise Decomposition

Both **ESP Prolate** and **Smooth PME** split the bare Coulomb interaction $1/r$ into a short-range screened term $V_{\mathrm{sr}}(r)$ and a smooth long-range mesh term $V_{\mathrm{mesh}}(r)$:

$$\frac{1}{r} = \underbrace{\frac{f_{\mathrm{sr}}(r)}{r}}_{V_{\mathrm{sr}}(r)} + \underbrace{\frac{1 - f_{\mathrm{sr}}(r)}{r}}_{V_{\mathrm{mesh}}(r)}, \qquad \lim_{r \to 0^+} f_{\mathrm{sr}}(r) = 1, \quad \lim_{r \to \infty} f_{\mathrm{sr}}(r) = 0.$$

The total electrostatic energy (in internal units where $C = 1/(4\pi\varepsilon_0)$) decomposes into three terms:

$$E_{\mathrm{elec}} = E_{\mathrm{sr}} + E_{\mathrm{rec}} - E_{\mathrm{self}}$$

1. **Short-range real-space energy & force:**
   $$E_{\mathrm{sr}} = C \sum_{i < j}^* q_i q_j \frac{f_{\mathrm{sr}}(r_{ij})}{r_{ij}}, \qquad \mathbf{F}_{ij}^{\mathrm{sr}} = C q_i q_j \left( \frac{f_{\mathrm{sr}}(r_{ij})}{r_{ij}^3} - \frac{f'_{\mathrm{sr}}(r_{ij})}{r_{ij}^2} \right) \mathbf{r}_{ij},$$
   where $\mathbf{r}_{ij} = \mathbf{r}_i - \mathbf{r}_j$ and $\sum^*$ denotes exclusion of QM–QM pairs (handled directly by the QM Hamiltonian).

2. **Reciprocal-space mesh energy:**
   $$E_{\mathrm{rec}} = \frac{C}{2V} \sum_{\mathbf{m} \neq \mathbf{0}} \hat{G}(\mathbf{k}(\mathbf{m})) \, \bigl|\tilde{\rho}(\mathbf{m})\bigr|^2, \qquad \tilde{\rho}(\mathbf{m}) = \sum_{j=1}^N q_j e^{-i \mathbf{k}(\mathbf{m}) \cdot \mathbf{r}_j}.$$

3. **Self-energy correction:**
   $$E_{\mathrm{self}} = C \, \kappa_{\mathrm{self}} \sum_{i=1}^N q_i^2, \qquad \kappa_{\mathrm{self}} = \frac{1}{2} \lim_{r \to 0^+} \frac{1 - f_{\mathrm{sr}}(r)}{r}.$$

---

## 2. Ewald Summation with Prolates (ESP) (`esp_prolate_solver_pot.hpp`)

### 2.1 Zero-th Order Prolate Spheroidal Wave Function ($\psi_0$)

Standard PME spreads charges with Cardinal B-splines and splits $1/r$ using Gaussians. **ESP** replaces both kernels with the zero-th order Prolate Spheroidal Wave Function (PSWF) $\psi_0(c, x)$ on $x \in [-1, 1]$, which maximizes simultaneous energy concentration in real and Fourier space:

$$\psi_0(c, x) = \sum_{n=0}^{\infty} d_{2n}(c) \, P_{2n}(x),$$

where $P_{2n}(x)$ are even Legendre polynomials and $d_{2n}(c)$ satisfy the symmetric tridiagonal Sturm–Liouville recurrence:

$$\left[ \ell(\ell+1) + \frac{2\ell(\ell+1)-1}{(2\ell-1)(2\ell+3)} c^2 \right] d_\ell + \frac{(\ell+1)(\ell+2)}{(2\ell+3)\sqrt{(2\ell+1)(2\ell+5)}} c^2 d_{\ell+2} + \frac{\ell(\ell-1)}{(2\ell-1)\sqrt{(2\ell-3)(2\ell+1)}} c^2 d_{\ell-2} = \chi_0(c) \, d_\ell.$$

Here $c = \frac{\pi}{2} P \beta$ is the bandwidth parameter for stencil support $P$ and oversampling ratio $\beta \in (0, 1)$.

### 2.2 PSWF Spreading Window & Analytical Fourier Transform

Mapping a grid offset $u \in [-P/2, P/2]$ to $x = 2u/P \in [-1, 1]$, the normalized 1D spreading window and its derivative are:

$$W_{\mathrm{PSWF}}(u) = \frac{\psi_0(c, 2u/P)}{\psi_0(c, 0)}, \qquad W'_{\mathrm{PSWF}}(u) = \frac{2}{P \, \psi_0(c, 0)} \psi'_0(c, 2u/P).$$

By Gegenbauer's expansion of $e^{-i\omega x}$ in spherical Bessel functions $j_{2n}(\omega)$, the exact continuous Fourier transform $\hat{W}_{\mathrm{PSWF}}(\omega) = \int_{-P/2}^{P/2} W_{\mathrm{PSWF}}(u) e^{-i\omega u}\,du$ is evaluated analytically without numerical quadrature:

$$\hat{W}_{\mathrm{PSWF}}(\omega) = \frac{P}{\psi_0(c, 0)} \sum_{n=0}^{N_{\max}} (-1)^n d_{2n}(c) \, j_{2n}\!\left(\frac{P\omega}{2}\right).$$

For a 3D FFT grid of dimensions $(K_x, K_y, K_z)$, the discrete deconvolution factor at frequency index $m_\alpha \in [-K_\alpha/2, K_\alpha/2)$ is

$$\hat{W}_{\mathrm{PSWF},\alpha}(m_\alpha) = \hat{W}_{\mathrm{PSWF}}\!\left(\frac{2\pi m_\alpha}{K_\alpha}\right).$$

### 2.3 PSWF Splitting Kernel & Reciprocal Influence Function

Using a radial prolate screening width $r_s$ (with bandwidth parameter $c_r = \frac{\pi}{2}\beta_r$), the smooth screening density $\gamma_{\mathrm{PSWF}}(k)$ in Fourier space is

$$\hat{\gamma}_{\mathrm{PSWF}}(k) = \begin{cases} \dfrac{\psi_0(c_r, k / k_{\max})}{\psi_0(c_r, 0)}, & k < k_{\max} = \dfrac{c_r}{r_s}, \\[10pt] 0, & k \ge k_{\max}. \end{cases}$$

The reciprocal-space Green's function (with window deconvolution) is therefore

$$\hat{G}_{\mathrm{PSWF}}(\mathbf{k}) = \frac{4\pi}{k^2} \, \frac{\hat{\gamma}_{\mathrm{PSWF}}(k)}{\bigl|\hat{W}_{\mathrm{PSWF},x}(m_x)\,\hat{W}_{\mathrm{PSWF},y}(m_y)\,\hat{W}_{\mathrm{PSWF},z}(m_z)\bigr|^2}.$$

The corresponding real-space screening factor $f_{\mathrm{sr}}^{\mathrm{PSWF}}(r)$ and self-energy coefficient $\kappa_{\mathrm{self}}^{\mathrm{PSWF}}$ are given by the spherical Hankel transforms:

$$f_{\mathrm{sr}}^{\mathrm{PSWF}}(r) = 1 - \frac{2}{\pi} \int_0^{k_{\max}} \hat{\gamma}_{\mathrm{PSWF}}(k) \, \frac{\sin(kr)}{k} \, dk, \qquad \kappa_{\mathrm{self}}^{\mathrm{PSWF}} = \frac{1}{\pi} \int_0^{k_{\max}} \hat{\gamma}_{\mathrm{PSWF}}(k) \, dk.$$

`ProlateKernel` precomputes $f_{\mathrm{sr}}^{\mathrm{PSWF}}(r)$ and $df_{\mathrm{sr}}^{\mathrm{PSWF}}/dr$ onto a uniform radial table and evaluates them in $O(1)$ time using cubic Hermite splines.

---

## 3. Smooth Particle Mesh Ewald (PME) (`pme_bspline_solver.hpp`)

For direct apples-to-apples comparison, `PMEBSplineSolver` implements standard Gaussian + Cardinal B-spline PME (Essmann *et al.*, 1995) with Ewald splitting parameter $\alpha$:

- **Real-space screening & self-energy:**
  $$f_{\mathrm{sr}}^{\mathrm{PME}}(r) = \operatorname{erfc}(\alpha r), \qquad \frac{df_{\mathrm{sr}}^{\mathrm{PME}}}{dr} = -\frac{2\alpha}{\sqrt{\pi}} e^{-\alpha^2 r^2}, \qquad \kappa_{\mathrm{self}}^{\mathrm{PME}} = \frac{\alpha}{\sqrt{\pi}}.$$
- **Cardinal B-spline spreading ($M_P(u)$ of even order $P$):**
  $$M_P(u) = \frac{u}{P-1} M_{P-1}(u) + \frac{P-u}{P-1} M_{P-1}(u-1), \qquad M'_P(u) = M_{P-1}(u) - M_{P-1}(u-1).$$
- **Reciprocal influence function:**
  $$\hat{G}_{\mathrm{PME}}(\mathbf{k}) = \frac{4\pi}{k^2} \, \frac{\exp\!\left(-k^2 / 4\alpha^2\right)}{\bigl|b_x(m_x)\,b_y(m_y)\,b_z(m_z)\bigr|^2}, \qquad b_\alpha(m_\alpha) = \frac{\exp\!\bigl(2\pi i (P-1) m_\alpha / K_\alpha\bigr)}{\sum_{j=0}^{P-2} M_P(j+1) \exp\!\bigl(2\pi i j m_\alpha / K_\alpha\bigr)}.$$

---

## 4. Inline Mesh Potential, Cartesian Forces & Triclinic Virial

Let $Q(g_x, g_y, g_z)$ denote the real-space charge grid accumulated by spreading all local charges:

$$Q(g_x, g_y, g_z) = \sum_{i} q_i \, W_x(u_{i,x} - g_x) \, W_y(u_{i,y} - g_y) \, W_z(u_{i,z} - g_z), \qquad u_{i,\alpha} = K_\alpha s_{i,\alpha}.$$

After forward 3D FFT $\tilde{Q} = \mathcal{F}[Q]$, multiplication by $\frac{C}{V}\hat{G}(\mathbf{k})$, and inverse 3D FFT $\Phi_{\mathrm{grid}} = \mathcal{F}^{-1}\!\left[\frac{C}{V}\hat{G}\tilde{Q}\right]$, a **single-pass gather loop** simultaneously reads both the analytic mesh potential $\phi_i^{\mathrm{mesh}}$ and the Cartesian force $\mathbf{F}_i^{\mathrm{rec}}$:

$$\phi_i^{\mathrm{mesh}} = \sum_{\mathbf{g}} \Phi_{\mathrm{grid}}(\mathbf{g}) \, W_x(\Delta u_{i,x}) \, W_y(\Delta u_{i,y}) \, W_z(\Delta u_{i,z}),$$

$$\mathbf{F}_i^{\mathrm{rec}} = -q_i \, \mathbf{H}^{-\mathsf{T}} \begin{pmatrix} K_x \sum_{\mathbf{g}} \Phi_{\mathrm{grid}}(\mathbf{g}) \, W'_x(\Delta u_{i,x}) \, W_y(\Delta u_{i,y}) \, W_z(\Delta u_{i,z}) \\[4pt] K_y \sum_{\mathbf{g}} \Phi_{\mathrm{grid}}(\mathbf{g}) \, W_x(\Delta u_{i,x}) \, W'_y(\Delta u_{i,y}) \, W_z(\Delta u_{i,z}) \\[4pt] K_z \sum_{\mathbf{g}} \Phi_{\mathrm{grid}}(\mathbf{g}) \, W_x(\Delta u_{i,x}) \, W_y(\Delta u_{i,y}) \, W'_z(\Delta u_{i,z}) \end{pmatrix}.$$

### Full 6-Component Triclinic Reciprocal Virial

In Fourier space, the symmetric $3\times 3$ reciprocal virial tensor $\mathbf{W}_{\mathrm{rec}}$ is accumulated directly over $\mathbf{m} \neq \mathbf{0}$:

$$W_{\alpha\beta}^{\mathrm{rec}} = \frac{C}{2V} \sum_{\mathbf{m} \neq \mathbf{0}} \hat{G}(\mathbf{k}) \bigl|\tilde{\rho}(\mathbf{m})\bigr|^2 \left[ \delta_{\alpha\beta} - \left( \frac{2}{k^2} - \frac{1}{k} \frac{\partial \ln \hat{\gamma}(k)}{\partial k} \right) k_\alpha k_\beta \right],$$

where for Gaussian PME $\frac{1}{k}\frac{\partial \ln \hat{\gamma}}{\partial k} = -\frac{1}{2\alpha^2}$, and for ESP Prolate $\frac{\partial \ln \hat{\gamma}_{\mathrm{PSWF}}}{\partial k} = \frac{\psi'_0(c_r, k/k_{\max})}{k_{\max}\,\psi_0(c_r, k/k_{\max})}$.

---

## 5. Periodic QM/MM Reciprocal Decoupling (`qmmm_esp_decoupling.hpp`)

When all atoms (both MM and QM) are spread onto the periodic mesh so that QM multipoles polarize distant periodic MM images, the mesh also introduces spurious interactions inside the primary cell:
1. **Primary-cell QM–QM mesh interactions** (already included in $E_{\mathrm{QM}}$).
2. **Primary-cell embedded QM–MM mesh interactions** for MM charges $j \in \mathcal{E}_{\mathrm{QM}}$ already included in the QM electrostatic embedding Hamiltonian.

`PeriodicQMMMDecoupler<KernelT>` removes this exact double-counted mesh energy, force, and virial analytically:

$$\Delta E_{\mathrm{decouple}} = -C \sum_{\substack{i < j \\ i, j \in \mathrm{QM}}} q_i q_j \frac{1 - f_{\mathrm{sr}}(r_{ij})}{r_{ij}} \;-\; C \sum_{i \in \mathrm{QM}} \sum_{j \in \mathcal{E}_{\mathrm{QM}}} q_i q_j \frac{1 - f_{\mathrm{sr}}(r_{ij})}{r_{ij}},$$

where $r_{ij} = \|\mathbf{r}_i^{\mathrm{unwrap}} - \mathbf{r}_j^{\mathrm{unwrap}}\|$ is evaluated in the unwrapped primary QM frame. Notice that because $\lim_{r \to 0} (1 - f_{\mathrm{sr}}(r))/r = 2\kappa_{\mathrm{self}}$ is completely smooth and non-singular at $r = 0$, this subtraction is numerically well-conditioned even for short covalent QM bonds.

---

## 6. Dynamic QM Charges & Charge-Response Gradients (`qmmm_dynamic_charges.hpp`, `qmmm_charge_response.hpp`)

When the QM solver updates partial atomic charges $q_i(\mathbf{R})$ self-consistently at each step (e.g., Mulliken, Löwdin, Hirshfeld, or RESP charges), the total energy depends on nuclear positions $\mathbf{R}_\alpha$ both explicitly and implicitly through $q_i(\mathbf{R})$:

$$\mathbf{F}_\alpha^{\mathrm{total}} = -\left.\frac{\partial E}{\partial \mathbf{R}_\alpha}\right|_{\mathbf{q}} - \sum_{i \in \mathrm{QM}} \frac{\partial E_{\mathrm{LR}}}{\partial q_i} \, \frac{\partial q_i}{\partial \mathbf{R}_\alpha}.$$

### Exact Outer Long-Range Potential $\phi_i^{\mathrm{LR}}$

Using the inline mesh potential $\phi_i^{\mathrm{mesh}}$ returned by `compute_reciprocal_space_with_potential`, the net electrostatic potential acting on QM atom $i$ from **only the outer periodic environment** (excluding self-interaction and decoupled primary-cell pairs) is

$$\phi_i^{\mathrm{LR}} = \frac{\partial E_{\mathrm{LR}}}{\partial q_i} = \phi_i^{\mathrm{mesh}} - 2 C \kappa_{\mathrm{self}} q_i - C \sum_{\substack{j \in \mathrm{QM} \\ j \neq i}} q_j \frac{1 - f_{\mathrm{sr}}(r_{ij})}{r_{ij}} - C \sum_{j \in \mathcal{E}_{\mathrm{QM}}} q_j \frac{1 - f_{\mathrm{sr}}(r_{ij})}{r_{ij}}.$$

Contracting $\phi_i^{\mathrm{LR}}$ with the coupled-perturbed SCF charge-response Jacobian $\partial q_i / \partial \mathbf{R}_\alpha$ yields the exact conservative response force:

$$\mathbf{F}_\alpha^{\mathrm{resp}} = -\sum_{i \in \mathrm{QM}} \phi_i^{\mathrm{LR}} \, \frac{\partial q_i}{\partial \mathbf{R}_\alpha},$$

which is accumulated onto both QM nuclei ($\alpha \in \mathrm{QM}$) and embedded MM point-charge sites ($\alpha \in \mathcal{E}_{\mathrm{QM}}$) prior to the reverse ghost force sweep, ensuring strict energy conservation in NVE dynamics.
