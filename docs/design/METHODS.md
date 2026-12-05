# Methods and algorithms named in the design pages

> **Reference page (2026-12-05).** Short summaries of the simulation methods
> and algorithms the design pages name, so the pages can link here instead of
> explaining them in the text. Each entry says what the method does and what
> it needs from the design.

[PITI](#piti) ·
[REST2](#rest2)

## PITI

**Parameter-interpolated thermodynamic integration.** An alchemical free
energy method. The usual approach mixes the energies of two end states,
U(r; λ) = (1 − λ) U(r; p0) + λ U(r; p1), where p0 and p1 are two sets of MM
parameters. PITI instead makes the parameters functions of λ,
p(λ) = f(λ, p0, p1), and keeps the usual form of the energy, U(r; p(λ)).

- f is often linear, (1 − λ) p0 + λ p1, but not always. Amber stores the
  Lennard-Jones Aᵢⱼ and Bᵢⱼ, while one would normally interpolate ε and Rmin
  (or σ), so the stored parameters change non-linearly with λ.
- dU/dλ is the sum, over the perturbed parameters, of ∂U/∂p · dp/dλ. The MM
  kernels must therefore also produce derivatives of the energy with respect
  to parameters, but only for the few perturbed atoms. For the electrostatics,
  with E = ½ Σₐ qₐ φₐ, this is dU/dλ = Σₐ φₐ dqₐ/dλ, where φₐ is the
  electrostatic potential at atom a.
- MBAR needs the energy at every λ of the schedule. With interpolated charges
  that would mean one Ewald calculation per λ, so the electrostatic part may
  instead use linear energy scaling.

(From the operator's description, 2026-12-02.)

**What it needs from the design:** a parameter path in the Hamiltonian and a
parameter view in each state, and kernel variants that collect the parameter
sums ([page 2](02-data-structures.md), section 8).

## REST2

**Replica exchange with solute tempering, version 2** (Wang, Friesner and
Berne, 2011). A Hamiltonian replica exchange method. Every replica runs at the
same temperature T, but in replica m the energy of a chosen "hot" region
(usually the solute) is scaled by a factor λ_m ≤ 1:
- the dihedrals and the nonbonded interactions inside the region are scaled
  by λ_m;
- the interactions between the region and the rest are scaled by √λ_m;
- the rest is unchanged.

Scaling the region's dihedral force constants and Lennard-Jones well depths by
λ_m, and its charges by √λ_m, gives exactly these factors. The hot region then
behaves as if it were at the temperature T/λ_m and crosses barriers faster,
while the solvent stays at T. Only the energy terms that involve the hot
region enter the exchange acceptance, so far fewer replicas are needed than in
temperature replica exchange.

**What it needs from the design:** a parameter builder that changes the hot
region's parameters, one Hamiltonian per replica, and exchanges between them
([page 2](02-data-structures.md), sections 1, 5 and 6).
