# 7. PME and long-range electrostatics

> **Not yet written (placeholder, 2026-12-05).** This file exists so that the
> page numbers have no gaps. The page is written for development step 5 once
> the pages before it are agreed (see
> [page 1's map](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps)).

## What it will settle

PME; the FFT library; several charge sets in one pass; the long-range routes
when QM regions are present.

## Where its material is now

- [Page 1, section 4](01-scope-and-roadmap.md#4-an-fft-library-for-pme): an
  FFT library for PME.
- [Page 9](09-qm-ml-regions.md#9-long-range-electrostatics-the-supported-routes),
  sections 9 and 12: the long-range routes for QM regions, and which comes
  first.
- [Page 2, section 5](02-data-structures.md#5-where-the-parameters-actually-used-live):
  two charge sets (U₀ and U₁ of an MM → QM/MM change) in one pass.
- [Page 3](03-parallelization.md), sections 5 and 6: the reciprocal part
  divided among the ranks, then a distributed grid and FFT.
- Ideas from the [example code](../examples/GoogleAI_QMMMexample/README.md):
  one screening-kernel interface for PME and for Ewald summation with
  prolates; the potential at each atom from the same gather pass; the
  reciprocal virial in a triclinic cell; QM charges on the mesh, with the
  primary cell decoupled analytically and the charge-response force (which
  needs dq/dR from the QM code).
