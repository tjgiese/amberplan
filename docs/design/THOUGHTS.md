# Thoughts to incorporate

A collecting place for the operator's unstructured thoughts that are not yet
part of a design page. Each entry is dated and kept in the operator's words
(typos and spelling corrected, see [HOW_TO_WRITE.md](HOW_TO_WRITE.md)).

When an entry has been worked into a page, mark it **Incorporated** with the
page and date. Do not delete it.

## Open

### 2026-12-02 — Development order

> Development order:
> 1. Decide on programming language, data structures, and parallelization
> 2. Write code to parse CLI options, read parm7, rst7, and input files
> 3. Implement basic energy and force evaluation for a small system.
> 4. Add periodicity.
> 5. Temporarily interface with an external FFT library so we can perform PME
>    (eventually we need to write our own or find one with a non-viral open
>    license).
> 6. Implement time integrators.
> 7. Implement SHAKE and extra particle placements.
> 8. Implement a DFTB2 plugin as proof-of-concept.
> 9. Thermostats and barostats (do we want to just use a Monte Carlo barostat,
>    which doesn't need virials?) or do we actually want to implement the
>    other barostats?
> 10. Decide if the code should be refactored before continuing.

Likely home: [page 1, scope, scale and the roadmap](01-scope-and-roadmap.md).
Open questions inside the list: item 5 (which FFT library, and the license
of a permanent one) and item 9 (Monte Carlo barostat only, or also the
virial-based barostats).

### 2026-12-02 — Small systems and the "box too small" limit

> (Separate thought outside of this list: do we want to support explicit
> imaging/replication to get around the "box too small" when simulating small
> systems — because of the assumptions made by the cutoff radius vs the size
> of the unit cell?)

Likely home: [page 6, neighbor lists](06-neighbor-lists.md) (the cutoff vs.
cell-size assumption), with a note on [page 2, data structures](02-data-structures.md)
if replicated images change how the state is stored.

## Incorporated

(none yet)
