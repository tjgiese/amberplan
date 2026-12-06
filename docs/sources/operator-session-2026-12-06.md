# Operator comments, session of 2026-12-06 (verbatim)

The operator's own words from the Claude session of 2026-12-06, kept so the
design pages can paraphrase them faithfully. Typos are left as written. The
pages explain these points in their own words and do not quote them
(operator, same session).

## On LocalAtoms and the hybrid layout (page 2, section 13)

> amberplan: 02-data-structures.md proposed data structure include "LocalAtoms"; to me this implies that each rank does not have all of the coordinates. Does that make sense in a QM/MM context? I would have thought that every rank has all the coordinates, but the MM kernels and neighborlist construction might benefit from copying the global coordinate arrays into local-ownership arrays before running the series of MM kernels/Neighborlist kernels -- although I've never compared the performance. The simd and parallelization benefit would need to outweigh the copying of the global coordinates to the local ownership arrays. If one followed the idea I'm suggesting, the local-ownership arrays would try to improve simd performance like the googleai exmaple

> The QM task doesn't run on its "own ranks" -- the ranks can overlap. One can run both the MM and QM parts of the calculation on a single communicator

> amberplan: Change the variable name so it doesn't say "LocalAtoms", and explain that it could be the global set of atoms or just the locally owned atoms depending on if spatial decomposition is preferred. I think most MM applications will use the MM kernels which will do their own spatial decomposition, whereas the CPU code will involve QM/MM or machine learning models where the large cost of the potentials may make spatial decomposition less relevant. The htbrid approach should appear in section 13 as an option D. You should not quote me: you should explain things in your own words. The discussion should include the separation between the types of problems that one performs on the gpu versus cpu and what makes sense for one application may only complicate other applications with limited performance improvement. Let me know if you disagree with anything I said. Also let me know if you have additional input to provide or other things the designers should consider.

## On the packed layouts (page 2, sections 2 and 13)

> Correction: Do you *not* like the googleai's packed data structures for simd? Do you think that's not worthwhile to consider? Or at least discuss?

> You say that the cpu mm kernels should plan on a packed, spatially sorted layout from the start. Does your recommendation state this in the presentation? Does your proposed code include that data structure someplace in it?

> amberplan: update the pages to include a proposed PackedAtom, PackedForce, etc. We want to see and understand what the proposal is. We need to see this to make the design choices. We need to include enough information so that an informed choice can be made. We don't want to hide the possibilities because the choice has not been made yet. That's the opposite of what we're trying to accomplish

> We also want to include your suggestions of having the cpu mm kernels should plan on a packed, spatially sorted layout from the start.

## On comparing with other MD packages, and on approvals

> does the page literally name it as " GROMACS-style clusters:"? It should. My boss acutally wants the discussion of each point to compare and conrast the decisions against other popular MD packages like lammps and gromacs

> " as approved on 12-02" Nothing is approved. You think that we're going to take this discussion to prepare writing software. We're merely trying to generate discussion with the other planners. We need to know what questions we need to decide to make the general architecture decision and then we can go back and refine small design choices based on that global design view. In order to make that large-scale decision, it helps to see how the different choices would impact things like the data layout and communication patterns. We're nowhere near the point where anyone can "approve" a design choice.

## On the blocks at the top of the pages (2026-12-06, ~17:15 EST)

> The blocks at the top are not necessary. The design suggestions at the end should clearly indicate which option was selected for each question, and the suggested design would be effected by the combination of selected options. I like your idea of calling them "starting assumptions (for discussion)", but I feel like it might make more sense if they were included AFTER the questions/optoins were presented. It's not going to make sense if they appeared at the top of the page because nobody has seen the options yet.
