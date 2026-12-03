# Thoughts to incorporate

A collecting place for the operator's unstructured thoughts that are not yet
part of a design page. Each entry is dated and kept in the operator's words
(typos and spelling corrected, see [HOW_TO_WRITE.md](HOW_TO_WRITE.md)).

When an entry has been worked into a page, it is removed from this file (git
history keeps it).

## Open

### 2026-12-02 — Parameter-interpolated TI (PITI)

> there is an alchemical free energy method called parameter-interpolated thermodynamic integration (PITI). Instead of having a lambda-dependent mixture of energies, U(r;lambda) = (1-lambda) U(r;p0) + lambda U(r;p1), where p0 and p1 are two sets of MM parameters, the PITI method makes the parameter be functions of lambda: p(lambda) = fcn(lambda,p0,p1) and the energy takes the usual form: U(r,p(lambda)). Oftentimes fcn(lambda,p0,p1) = (1-lambda) p0 + lambda p1, but not always. For example, the Lennard-Jones Aij and Bij parameters are stored in the parameter file and internally within amber, but one would normally scale the epsilon and Req (or sigma) values, so the transformation isn't linear. The electrostatic energy can be expressed as Eelec = 1/2 \sum_{a=1}^{Natom} q_a p_a, where q_a is the lambda-scaled atomic charge and p_a is the electrostatic potential evaluated at atom a (calculated from the q_a's). The dU/dlambda = \sum_a p_a dq_a/dlambda; however, this isn't convenient when doing MBAR analysis because one would formally need to evaluate Nlambda Ewald calculations, so the electrostatic part might be treated with linear energy scaling simply to ease that on-the-fly analysis. How does the PITI strategy fit within the data structure design? This would require the MM method calculations to implement potential energy gradients with respect to the MM parameters, although perhaps only for a small set of atoms. One doesn't want to slow down the "regular" kernels by forcing them to implement these derivatives. Can one somehow use C++ constexpr expressions to create specialized kernels rather than relying on preprocessor statements?

Likely home: [page 2, data structures](02-data-structures.md) (where the
λ-dependent parameter values live) and [page 4](04-input-file-format.md)
(the Hamiltonian, which today has λ only as a weight on providers).

**Notes (Claude), from the session of 2026-12-02:**

- *Where it fits.* The topology stays shared and read-only; perturbed terms get
  their own type entries. The Hamiltonian gains a `ParameterPath`: for each
  perturbed entry, p0 and p1 in natural variables (ε and Rmin, k and r0, q)
  and an interpolation kind; host code computes p(λ) and dp/dλ (for example
  A = ε R¹², so dA/dλ = R¹² dε/dλ + 12 ε R¹¹ dR/dλ). Each state holds a small
  parameter view (pointers to type tables and charges): an unperturbed state
  points at the topology's tables, a PITI state at its own copy, refreshed when
  λ changes. Kernels read the view, so forces need no new kernel code.
- *dU/dλ and MBAR from sums over the perturbed terms.* Every Amber term is
  linear in some function of its parameters: LJ in A and B; a bond
  E = k (r − r0)², k in kcal/mol/Å², is k r² − 2 k r0 r + k r0², linear in
  (k, k r0, k r0²); a torsion V (1 + cos(nφ − γ)), V in kcal/mol, is linear in
  V cos γ and V sin γ. Kernels collect a few sums for the perturbed entries
  only (for each perturbed LJ type pair, Σ r⁻¹² and Σ r⁻⁶; for each perturbed
  bond, Σ r² and Σ r); U(λ_k) at every λ of the schedule and dU/dλ are then dot
  products with p(λ_k), for any interpolation function. Softcore terms are not
  linear in their parameters and stay outside this.
- *Electrostatics without Nλ Ewald sums.* With unperturbed charges c and m
  perturbed atoms, exactly E(λ) = E_cc + Σ_a q_a(λ) φᶜ_a + ½ Σ_ab q_a(λ) q_b(λ) G_ab,
  where φᶜ is the potential of the unperturbed charges at the m atoms (one extra
  output of the regular PME: the reciprocal gather of φ uses the same B-splines
  as the force) and G is the m × m Ewald interaction matrix (images, self term,
  exclusions), small enough to sum directly. φᶜ from PME and G from a direct
  Ewald sum agree only to PME accuracy.
- *Specialized kernels with `if constexpr`.* A bit-flag template parameter
  (`None`, `ParamStats`, `AtomPotential`) adds the extra outputs inside
  `if constexpr` blocks; the `None` instance compiles to the plain kernel, and
  the physics is written once. A table of instances is chosen once per step at
  run time. Combine it with a split pair list (the perturbed atoms' pairs in a
  short list, as pmemd does for its TI region (unverified)), so the long list
  always runs `None` and no per-pair branch is needed. The extras are needed
  only on steps that record dU/dλ or MBAR energies. Each flag doubles the
  instances per precision policy, so keep the flag set small.
