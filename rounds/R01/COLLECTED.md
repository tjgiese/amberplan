# Collected responses: R01

1 contributors (1 submissions; the latest per person counts).

## Q1. Users and use cases

**Who are the first users, and which three or four kinds of simulation must the first release run? Examples: plain biomolecular MD at pmemd.cuda speed; QM/MM free-energy calculations; ML/MM simulations with an ML potential for part of the system.**

| id | answer |
|----|--------|
| tjgiese | amber developers. pure mm, qm/mm, ml/mm, and pure-ml simulations. |

## Q2. Scale target

**Which scale should the design target?**

Options:
- **Q2-A** Single GPU: maximize the speed of one simulation on one GPU (like pmemd.cuda).
- **Q2-B** Several GPUs in one node, sharing one simulation.
- **Q2-C** Multi-node domain decomposition (MPI across nodes).
- **Q2-D** Single GPU first, with data structures designed so that several GPUs or nodes can be added later.

Choices (not votes): Q2-C ×1

| id | choice | comments |
|----|--------|----------|
| tjgiese | Q2-C: Multi-node domain decomposition (MPI across nodes). | CPU implementation initially. data structures designed so that several GPUs or nodes can be added later. |

## Q3. Coupling schemes between regions

**Which coupling schemes must the first releases support, and which can come later?**

| id | answer |
|----|--------|
| tjgiese | electrostatic embedding.  additive, but allow the flexibility to implement oniom |

## Q4. Who prevents double counting at region boundaries

**Where should the boundary corrections live?**

Options:
- **Q4-A** In the coupling object between the two regions.
- **Q4-B** In each region's model: each model removes the terms it shares with its neighbours.
- **Q4-C** In a separate boundary component, shared by all couplings, that owns all boundary corrections.

Choices (not votes): I do not understand the context of the question, or it is outside my field of expertise ×1

| id | choice | comments |
|----|--------|----------|
| tjgiese | I do not understand the context of the question, or it is outside my field of expertise | is sander qm/mm described by Q4-C? Darrin mentioned Q4-A in the past, but is that how one would implement standard electrostatic embedding qm/mm? |

## Q5. Regions on different devices

**Should two regions be able to run on different devices (for example QM on CPU and MM on GPU) at the same time? If yes, what should decide where each region runs?**

| id | answer |
|----|--------|
| tjgiese | if everything can run on gpu, then run everything on gpu. The things on cpu are the things that can't run on gpu, or if the input file told it to run on cpu. |

## Q6. Can regions change during a run?

**Do regions need to change during a run?**

Options:
- **Q6-A** No: regions are fixed at setup for the whole run.
- **Q6-B** Yes, from the first release (adaptive QM/MM).
- **Q6-C** Fixed in the first release, with data structures designed so adaptive regions can be added later.

Choices (not votes): Q6-A ×1

| id | choice | comments |
|----|--------|----------|
| tjgiese | Q6-A: No: regions are fixed at setup for the whole run. |  |

## Q7. GPU portability: NVIDIA and AMD

**How should the code support both NVIDIA and AMD GPUs?**

Options:
- **Q7-A** Separate CUDA and HIP code.
- **Q7-B** One source in HIP, compiled for both NVIDIA and AMD.
- **Q7-C** A portability layer: Kokkos.
- **Q7-D** A portability layer: SYCL.
- **Q7-E** NVIDIA only for now.

Choices (not votes): Q7-A ×1

| id | choice | comments |
|----|--------|----------|
| tjgiese | Q7-A: Separate CUDA and HIP code. |  |

## Q8. Bit-for-bit reproducibility

**Should identical runs give bit-identical results?**

Options:
- **Q8-A** Yes: identical input, build and hardware give bit-identical results.
- **Q8-B** Only for a reference build (for example CPU double precision, or fixed point); fast builds may differ within stated tolerances.
- **Q8-C** No: results must agree within stated tolerances, not bit for bit.

Choices (not votes): Q8-B ×1

| id | choice | comments |
|----|--------|----------|
| tjgiese | Q8-B: Only for a reference build (for example CPU double precision, or fixed point); fast builds may differ within stated tolerances. |  |

## Q9. Numerical precision: per build or per region

**Should precision be chosen per executable or per region?**

Options:
- **Q9-A** Per executable (build), for all regions.
- **Q9-B** Per region, chosen at setup.
- **Q9-C** Per executable for MM; per region for QM and ML regions.

Choices (not votes): None of these (explain in the comments box) ×1

| id | choice | comments |
|----|--------|----------|
| tjgiese | None of these (explain in the comments box) | per executable for MM. The main program doesn't know the precision details of the plugins. The cpu code uses double precision, and the plugin interface uses double precision. |

## Q10. Licensing of plugins

**What licensing constraints or experience should the plan take into account (for example, which external codes must be usable, and under which licenses)?**

| id | answer |
|----|--------|
| tjgiese | don't distribute the gpl code. the main program can't extract internal information from the plugins beyond what the public interface provides, so we don't really know what the plugin data structures look like. |

## Q11. Long-range electrostatics with QM and ML regions

**How should QM and ML regions interact with long-range electrostatics?**

Options:
- **Q11-A** They take part in PME (Ewald embedding, as in sander's QM/MM-Ewald).
- **Q11-B** They see the MM charges only within a cutoff.
- **Q11-C** Both, as an option chosen per run.

Choices (not votes): Q11-C ×1

| id | choice | comments |
|----|--------|----------|
| tjgiese | Q11-C: Both, as an option chosen per run. | We should also support composite ewald method. We should also support an effective cosmo-like surface that projects the long range potential on a series of point charges around the QM molecule, because this would support most external qm packages. |

## Q12. Which ML potentials first

**Which ML potential families should be supported first, and why?**

| id | answer |
|----|--------|
| tjgiese | Let's start with pytorch. There might need to be different compilations for different ML backend software infrastructure. |

## Q13. Existing Amber files and input

**What should happen with Amber's existing file formats and mdin input?**

Options:
- **Q13-A** Read the existing files (parm7, rst7, NetCDF) and keep the mdin namelist input.
- **Q13-B** Read the existing files; use a new input format, with a converter from mdin.
- **Q13-C** New file formats only, with converters from the existing Amber formats.

Choices (not votes): Q13-B ×1

| id | choice | comments |
|----|--------|----------|
| tjgiese | Q13-B: Read the existing files; use a new input format, with a converter from mdin. | read existing parm7, rst7, netcdf, disang, and mdin formats, but also support a new json format to replace mdin. Write the input to detect the json/mdin formatting and produce an error message if the mdin contains unsupported options. |

## Q14. The surrounding ecosystem

**Which tools and workflows must keep working with the new code, and which may change?**

| id | answer |
|----|--------|
| tjgiese | keep unchanged initially. eventual replacement of tleap and parmchk2 eventually. |

## Q15. A Python interface

**Should the new code have a Python interface?**

Options:
- **Q15-A** Yes: a full Python API that can drive a simulation step by step (OpenMM-style).
- **Q15-B** Thin Python bindings for setup and analysis only; simulations run from an input file.
- **Q15-C** No Python API in the first release, but designed so one can be added.

Choices (not votes): None of these (explain in the comments box) ×1

| id | choice | comments |
|----|--------|----------|
| tjgiese | None of these (explain in the comments box) | Definitely B, but option A should be optional (not required). Embedding python can be a pain and if one normally doesn't use that functionality, then one shouldn't be forced to build the code to add that functionality. |

## Q16. How many executables

**Which executables (backend × precision × options) are needed, and which combinations are worth testing on every change?**

| id | answer |
|----|--------|
| tjgiese | Initially just CPU, but there will likely be different code versions for the various cuda/hip precision standards. |

## Q17. Order of development

**Is this order right? What should the first milestone's acceptance test be (for example: which systems, matching which energies to how many digits, at what speed)?**

| id | answer |
|----|--------|
| tjgiese | We should focus on a cpu implementation of each of these steps first. Only then should we try to optimize with gpus, but we should keep the eventual gpu implementation in mind when designing the cpu code. |

## Additional comments and ideas
