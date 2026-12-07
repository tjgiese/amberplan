# 10. Thermostats, barostats and ensembles

> **Incomplete: not ready for discussion.** This page is a draft placeholder
> (marked 2026-12-07). It keeps its material in one place until the page is
> rewritten in the current page form ([how the pages are written](HOW_TO_WRITE.md)).
> Its contents are unfinished and may disagree with pages 1–3.

> **Not yet written (placeholder, 2026-12-05).** This file exists so that the
> page numbers have no gaps. The page is written for development step 9 once
> the pages before it are agreed (see
> [page 1's map](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps)).

## What it will settle

Thermostats; barostats; replica exchange; protocols, which set the control
values (λ) of a state over time.

## Where its material is now

- [Below](#barostats-monte-carlo-only-or-also-the-virial-based-ones-moved-from-page-1-2026-12-07): Monte Carlo barostat only, or also the
  virial-based ones (moved here from page 1, 2026-12-07; not yet rewritten in
  the page form).
- [Old page 4](earlier/old-04-input-file-format.md): protocols (section 1,
  control variables) and what replica exchange and free-energy methods
  require (section 4).
- [D2.4](02-data-structures.md#d24-control-variables-what-λ-is):
  control variables; a protocol sets the state's control values.
- [Page 3, section 9](03-parallelization.md#d39-exchanges-between-groups): what
  travels in an exchange between groups (the labels), and the leaders'
  communicator.

## Barostats: Monte Carlo only, or also the virial-based ones (moved from page 1, 2026-12-07)

Barostats differ in what they need from the force providers:
- A **Monte Carlo barostat** proposes a volume change, rescales the
  coordinates, evaluates the **energy** again, and accepts or rejects the
  move. It needs no virial.
- **Virial-based barostats** (Berendsen, and extended-system barostats)
  need the **virial** (pressure tensor) every step, so every force provider must
  report its contribution, including QM and ML plugins under periodic
  boundary conditions.

### Option A: the Monte Carlo barostat only

**Benefits**
- Force providers need only energies and forces; plugins that cannot report a
  virial still work under constant pressure.
- Simple, and correct for the NPT ensemble.

**Limitations**
- Each volume move needs an extra energy evaluation of every force provider; with
  a QM plugin that is an extra QM calculation per attempt.
- No continuous pressure control; volume changes come in accepted jumps.

**Performance**
- Cheap for MM (attempts every few steps); expensive with QM, unless
  attempts are rare.

### Option B: the virial-based barostats too

**Benefits**
- Smooth pressure control; the standard choice in many codes.

**Limitations**
- Every force provider must compute its virial: the MM kernels, PME, and each
  plugin. Many QM codes do not provide a periodic stress tensor, so those
  plugins could not run at constant pressure.
- The virial must be accumulated (and reduced across ranks) every step.

**Performance**
- The virial costs extra work in every kernel, every step.

### Suggested choice: option A first; the virial as an optional force provider capability

**Why:** the Monte Carlo barostat works with every force provider from the first
day. Plugins already report what they support
([page 5](05-plugins-mpi-and-library-versions.md)); "can report a virial"
can be one more capability, and a virial-based barostat added later only for
runs whose force providers all have it.
