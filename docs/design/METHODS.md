# Methods and algorithms named in the design pages

> **Reference page (2026-12-05).** Short summaries of the simulation methods
> and algorithms the design pages name, so the pages can link here instead of
> explaining them in the text. Each entry says what the method does and what
> it needs from the design.

[Midpoint method](#midpoint-method) ·
[PITI](#piti) ·
[REST2](#rest2) ·
[Staged halo exchange](#staged-halo-exchange)

## Midpoint method

**A rule for domain decomposition** (Bowers, Dror and Shaw, 2006): a pair
interaction, or a bonded term, is computed by the rank whose region contains
the midpoint of its atoms. Each rank then needs copies of the atoms within
half the cutoff beyond its region, rather than a full cutoff, and every term
is computed exactly once, by a rule every rank can apply to the same data.

**What it needs from the design:** atom positions in one frame on every rank
(the same fractional coordinates), so that two ranks never disagree about
where a midpoint lies ([D3.6](03-parallelization.md#d36-domain-decomposition-in-outline)).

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
sums ([D2.8](02-data-structures.md#d28-parameter-interpolated-end-states-piti)).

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

## Staged halo exchange

**The ghost-atom exchange of Plimpton (1995)**, used in spatial domain
decomposition. Each rank needs copies (ghosts) of the atoms near its region
from up to 26 neighboring regions. Instead of 26 messages, the exchange runs
in three stages: both neighbors along x, then along y, then along z. Each
stage forwards the ghosts received in the earlier stages, so the atoms of
edge and corner neighbors arrive without messages of their own: 6 messages in
all. When the halo is wider than a neighboring region (many ranks, or a thin,
skewed box), a stage repeats with the next region along the same direction.

**What it needs from the design:** a list, per stage, of the local atoms to
send, rebuilt whenever the local atoms are re-sorted
([D3.6](03-parallelization.md#d36-domain-decomposition-in-outline)).
