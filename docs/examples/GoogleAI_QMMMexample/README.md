# Example code from a Google AI (Gemini) session (ideas, not a template)

Supplied by the operator on 2026-12-05. The files in this directory are kept as
supplied. The operator's note (verbatim in
`docs/sources/operator-session-2026-12-04.md`): the code came from working
with Google's AI "to help me understand the way that mm kernels design their
data structures for performance in a MPI parallel context"; it "is not
intended to be the desired approach for the design; it is merely a concrete
collection of ideas for us to consider", and it has never been compiled or
run.

## What it is

Two small programs and five notes:
- `mm_mpi`: Lennard-Jones atoms (reduced units, one ε and σ, no topology)
  in a triclinic box, with domain decomposition over MPI;
- `qmmm_mpi`: the same plus a mock QM engine behind a C function, with
  either smooth PME or Ewald summation with prolates (ESP), QM charges that
  change every step, and charge-response forces;
- the notes `ARCHITECTURE.md`, `MM_KERNELS.md`, `PARALLELIZATION.md` and
  `ELECTROSTATICS.md`, and the one-paragraph `.txt` summaries;
- `gemini-code-1795998951849.md`: the coding guidelines of 2026-11-29, which
  are already reflected in `docs/ARCHITECTURE.md`.

It has no bonded terms, exclusions, atom-type tables, alchemical changes,
several systems per run, or plugin loading.

## Problems found by reading (2026-12-05, not compiled or run)

- `main_mm_mpi.cpp` calls `reverse_ghost_forces(atoms, n_local)`, but
  `triclinic_mpi_domain.hpp` defines it with one argument, so `mm_mpi` would
  not compile as written.
- The halo send lists hold local atom indices and are built before
  `sort_and_build` re-sorts the local atoms, so after a rebuild the cached
  lists send the positions of, and add ghost forces to, the wrong atoms.
- The neighbor lists combine a half-shell stencil with the coordinate
  tie-breaker for local–ghost pairs. Each rank bins atoms in its own frame,
  and the two tests can disagree, so some cross-rank pairs are probably
  counted on neither rank.
- `PARALLELIZATION.md` describes local grid patches with halo exchanges for
  PME, but `pme_bspline_solver.hpp` sums the whole global grid on every rank
  with `MPI_Allreduce`, twice per step, which does not scale across nodes. It
  also uses complex FFTs for real data.
- The two programs carry two copies of the box and atom-storage code with
  different layouts (32-byte padded records, and 24-byte `std::array`).

What the code suggests for the design is discussed in the design pages, not
here.
