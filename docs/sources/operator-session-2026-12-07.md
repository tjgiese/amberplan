# Operator comments, session of 2026-12-07 (verbatim)

The operator's own words from the Claude session of 2026-12-07, kept so the
design pages can paraphrase them faithfully. Typos are left as written.

## Review of pages 1-3 and the page status

> page 1 (scope). The FFT library needs to move to 07-pme-long-range. The Barostats needs to move to 10-thermostats-barostats. Does page 1 still conform to the instructions on how to write the pages? We changed ir recently. page 2. We don't need the amber pdf manual. We literally have the pmdmd and sander source codes in ~/devel/git/Programs/Amber18Local/ (this is a recent developer version of amber, the directory name doesn't reflect the true version). So we can update the comparisons to include how sander and pmemd do things. Globally: Instead of having itemized questions referred to by number, can they instead be DX.Y, where "D" means decision, X refers to the page number and Y refers to the itemized question number. page 3. Can we rewrite page 3 to conform to the new page layout standard? All other pages 4-10 should have a notice at the top that these pages are incomplete and not ready for discussion. They exist only as draft placeholders.

## On the DX.Y labels

The assistant asked (its words): Option A, every numbered section gets its
label in its heading (for example "D2.5"), in the section list, the
tentative-design table and every cross-reference, checklist sections
included so that Y always equals the section number; or option B, only real
decisions get a label. The operator answered:

> amberplan: Option A is good

## On the packed 32-byte records (page 2, D2.2 variant C1)

> amberplan: one idea for the packed 32 byte structure is x,y,z,q where q is the charge, and the force arrays are fx,fy,fz,p where p is the electrostatic potential. Then the total electrostatic energy is sum_a qa*pa/2.

## On rebuilding a self-contained local subsystem (page 2, D2.2 and D2.13)

> amberplan: the datastructure pace (page) says that one of the existing programs will effectively compile the the parameters and other details for each rank. That makes me wonder: is there any design strategy where, at each nonbond list rebuild, the spatial decomposition rebuilds both the owned coordinates and the owned parameters that it needs? To make it, like, a self-contained subsystem? I'm not sure if the same data structure would be used for that if there's some way to "compile" an optimized data structure. Do you have any thoughts about that? Maybe that's a silly idea. I'm sure there's overhead associated with it.

Then, naming the passage meant:

> I guess I was referring to "GROMACS joins everything before the run: gmx grompp reads the topology (.top), the coordinates (.gro or .pdb) and the run parameters (.mdp) and writes one binary run input file (.tpr), "the sole input file for the MD program". The topology, the parameters and the state are separated inside the program, not in the files."

Then, on what the compiled subsystem is for:

> amberplan: I would have thought that the compiled local subsystem would only be used for the MM and nonbondlist kernels, whereas the QM/MM, ML, and other plugins would likely need some other data structure to pass through the plugin interface, because the external calculations likely can't be separated by the domain decomposition "ownership" rules. I don't know what the proper way to do that is, but that's part of what page 3 is supposed to be discussing (the parallelization and how that affects the design).

## On D3.7, work shared by an MM → QM/MM pair (page 3)

> amberplan: D3.7 This section is weird. I would have a 3rd option: compute the MM energy with the MM communicator. That gives us U0. Then subtract the terms that the QM expects to be removed, then that gives us the MM self-energy that the QM/MM is expecting, then the QM calculation needs to calculate the QM self-energy and the interaction with the MM environment. How does this fit into the plan? This might conflict with your previous design layout of topology, hamiltonian, and state.
