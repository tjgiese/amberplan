# 10. Thermostats, barostats and ensembles

> **Not yet written (placeholder, 2026-12-05).** This file exists so that the
> page numbers have no gaps. The page is written for development step 9 once
> the pages before it are agreed (see
> [page 1's map](01-scope-and-roadmap.md#how-the-design-pages-follow-these-steps)).

## What it will settle

Thermostats; barostats; replica exchange; protocols, which set the control
values (λ) of a state over time.

## Where its material is now

- [Page 1, section 5](01-scope-and-roadmap.md#5-barostats-monte-carlo-only-or-also-the-virial-based-ones):
  Monte Carlo barostat only, or also the virial-based ones.
- [Old page 4](earlier/old-04-input-file-format.md): protocols (section 1,
  control variables) and what replica exchange and free-energy methods
  require (section 4).
- [Page 2, section 4](02-data-structures.md#4-control-variables-what-λ-is):
  control variables; a protocol sets the state's control values.
- [Page 3, section 9](03-parallelization.md#9-exchanges-between-groups): what
  travels in an exchange between groups (the labels), and the leaders'
  communicator.
