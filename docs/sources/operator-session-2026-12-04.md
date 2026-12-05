# Operator comments, session of 2026-12-04 (verbatim)

The operator's own words from the Claude session of 2026-12-04, kept so the
design pages can paraphrase them faithfully. Typos are left as written.

## On QM/MM, the shared topology, and MM -> QM/MM free energy (page 4)

> I like your idea of describing the system in terms of topology, hamiltonian, and state. We need a new section in "Multiple systems, QM/MM, and the input file" that discusses how that strategy would be used in a QM/MM context. The reason why I ask is because in today's sander program, the QM/MM systems manipulate the topology to remove the MM charges, bonds, and other terms that are modeled with the electrostatically embedded QM region. When performing a MM->QM/MM alchemical simulation with multisander, one of the rank groups (sandercomm) is responsible for the MM energy using the MM topology file, whereas a separate rank group is responsible for the QM/MM energy in which the topology is manipulated by removing force field terms and parameter values from the topology. This violates the underlying premise of your suggested topology/hamiltonian/state strategy, which requires the topology to be the same. How would your data structure idea be designed for MM->QM/MM alchemical free energy simulations? Does this involve a provider in the hamiltonian to effectively mask the topology? At what point does it make sense to store a modified copy of the topology? What are some suggestions? Their benefits? Limitations? Performance considerations? What do you suggest?

## Comments on the first draft of that section (page 4, "The MM terms the QM region replaces")

> Comment on option A: I disagree, it doesn't rule out computing the shared terms once. It just means that a decision is made how the two systems distribute the shared terms between each other. Comment on Performance: The Hamiltonian-changing perturbations typically use a linear lambda schedule, so all we need is the U0 and U1 energies computed by the 2 systems to calculate any lambda value for free. A parallel build of a neighborlist using spatial decomposition could be used to build the lists for both systems in tandom. I don't know how views work but I would imagine that masking the topology has got to ruin SIMD parallelization and loop unrolling. Can you explain your suggestion while addressing these points in your explanation.
