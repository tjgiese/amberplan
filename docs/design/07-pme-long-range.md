# 7. PME and long-range electrostatics

> **Incomplete: not ready for discussion.** This page is a draft placeholder
> (marked 2026-12-07). It keeps its material in one place until the page is
> rewritten in the current page form ([how the pages are written](HOW_TO_WRITE.md)).
> Its contents are unfinished and may disagree with pages 1–3.

> **Not yet written (placeholder, 2026-12-05).** This file exists so that the
> page numbers have no gaps. The page is written for development step 5 once
> the pages before it are agreed (see
> [page 1's map](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps)).

## What it will settle

PME; the FFT library; several charge sets in one pass; the long-range routes
when QM regions are present.

## Where its material is now

- [Below](#the-fft-library-for-pme-moved-from-page-1-2026-12-07): an FFT library for PME (moved here from page 1,
  2026-12-07; not yet rewritten in the page form).
- [Page 9](09-qm-ml-regions.md#9-long-range-electrostatics-the-supported-routes),
  sections 9 and 12: the long-range routes for QM regions, and which comes
  first.
- [D2.5](02-data-structures.md#d25-where-the-parameters-actually-used-live):
  two charge sets (U₀ and U₁ of an MM → QM/MM change) in one pass.
- Page 3, [D3.5](03-parallelization.md#d35-dividing-one-systems-mm-work-among-the-ranks-of-its-task) and [D3.6](03-parallelization.md#d36-domain-decomposition-in-outline): the reciprocal part
  divided among the ranks, then a distributed grid and FFT.
- Ideas from the [example code](../examples/GoogleAI_QMMMexample/README.md):
  one screening-kernel interface for PME and for Ewald summation with
  prolates; the potential at each atom from the same gather pass; the
  reciprocal virial in a triclinic cell; QM charges on the mesh, with the
  primary cell decoupled analytically and the charge-response force (which
  needs dq/dR from the QM code).

## The FFT library for PME (moved from page 1, 2026-12-07)

PME needs 3-D FFTs of the charge grid. Step 5 uses an external library for
now; the permanent library must have a non-viral open license, so a GPL
library can only be a temporary stand-in. Multi-node domain decomposition
(the decided scale target) eventually needs a *distributed* 3-D FFT as well.

All options sit behind one small interface (a [base class](CPP_WORDS.md#base-class),
`Fft3d`), so the library can be swapped
without touching PME:

```cpp
// The PME code sees only this; each library is one implementation.
class Fft3d {
public:
    virtual ~Fft3d() = default;
    virtual void forward(std::span<const double> real_grid,
                         std::span<std::complex<double>> k_grid) = 0;
    virtual void backward(std::span<const std::complex<double>> k_grid,
                          std::span<double> real_grid) = 0;
};

std::unique_ptr<Fft3d> make_fft(std::array<int, 3> grid, const FftOptions& opt);
```

### Option A: FFTW now, replaced later

**Benefits**
- The best-known CPU FFT; fast, well tested, and what many MD codes have used.

**Limitations**
- GPL: it cannot stay in a permissively licensed code, so it must be
  replaced, and every build that links it is GPL in the meantime.

**Performance**
- Among the fastest serial and threaded CPU FFTs.

### Option B: a permissive library from the start (for example pocketfft or KissFFT, both BSD)

**Benefits**
- No replacement step: the temporary library can become the permanent one.
- pocketfft is a header-only C++ library (the FFT behind NumPy and SciPy);
  KissFFT is small C.

**Limitations**
- Serial (or simply threaded) only: the distributed FFT for domain
  decomposition still has to come from elsewhere (option C or own code).

**Performance**
- Usually slower than FFTW, by a margin that matters little next to the
  rest of a PME step at the grid sizes MD uses; to be measured.

### Option C: a distributed FFT library (for example heFFTe, BSD)

**Benefits**
- Solves the multi-node case: it splits the 3-D FFT across MPI ranks and
  calls a node-level backend (FFTW, MKL, cuFFT, rocFFT) underneath.

**Limitations**
- A large dependency for step 5, which only needs one node.
- Its node-level backend brings its own license question back.

**Performance**
- Built for many nodes; overkill for a single node.

### Option D: our own FFT

**Benefits**
- Full control: license, data layout, and the PME-specific shortcuts (real
  input, the grid sizes PME chooses).

**Limitations**
- Writing and validating a fast FFT is a project of its own; not something
  for step 5.

**Performance**
- Matching a mature library takes considerable tuning.

### Suggested choice: option B behind the interface, then decide C or D for multi-node

**Why:** a permissive library avoids a GPL interlude and may already be the
permanent single-node answer. The interface keeps FFTW available as an
optional speed reference if anyone wants it. The distributed FFT is only
needed when domain decomposition arrives, and that is when to choose between
a library (C) and own code (D). The license facts above should be confirmed
before the choice is made.
