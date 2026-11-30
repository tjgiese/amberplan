# R01 response: tjgiese

- issue: https://github.com/tjgiese/amberplan/issues/1
- submitted: 2026-11-30T20:41:55Z
- last edited: 2026-11-30T20:42:06Z
- version: v1

## Q1. Users and use cases

- answer: amber developers. pure mm, qm/mm, ml/mm, and pure-ml simulations.

## Q2. Scale target

- choice: Q2-C: Multi-node domain decomposition (MPI across nodes).
- comments: CPU implementation initially. data structures designed so that several GPUs or nodes can be added later.

## Q3. Coupling schemes between regions

- answer: electrostatic embedding.  additive, but allow the flexibility to implement oniom

## Q4. Who prevents double counting at region boundaries

- choice: I do not understand the context of the question, or it is outside my field of expertise
- comments: is sander qm/mm described by Q4-C? Darrin mentioned Q4-A in the past, but is that how one would implement standard electrostatic embedding qm/mm?

## Q5. Regions on different devices

- answer: if everything can run on gpu, then run everything on gpu. The things on cpu are the things that can't run on gpu, or if the input file told it to run on cpu.

## Q6. Can regions change during a run?

- choice: Q6-A: No: regions are fixed at setup for the whole run.
- comments: (none)

## Q7. GPU portability: NVIDIA and AMD

- choice: Q7-A: Separate CUDA and HIP code.
- comments: (none)

## Q8. Bit-for-bit reproducibility

- choice: Q8-B: Only for a reference build (for example CPU double precision, or fixed point); fast builds may differ within stated tolerances.
- comments: (none)

## Q9. Numerical precision: per build or per region

- choice: None of these (explain in the comments box)
- comments: per executable for MM. The main program doesn't know the precision details of the plugins. The cpu code uses double precision, and the plugin interface uses double precision.

## Q10. Licensing of plugins

- answer: don't distribute the gpl code. the main program can't extract internal information from the plugins beyond what the public interface provides, so we don't really know what the plugin data structures look like.

## Q11. Long-range electrostatics with QM and ML regions

- choice: Q11-C: Both, as an option chosen per run.
- comments: We should also support composite ewald method. We should also support an effective cosmo-like surface that projects the long range potential on a series of point charges around the QM molecule, because this would support most external qm packages.

## Q12. Which ML potentials first

- answer: Let's start with pytorch. There might need to be different compilations for different ML backend software infrastructure.

## Q13. Existing Amber files and input

- choice: Q13-B: Read the existing files; use a new input format, with a converter from mdin.
- comments: read existing parm7, rst7, netcdf, disang, and mdin formats, but also support a new json format to replace mdin. Write the input to detect the json/mdin formatting and produce an error message if the mdin contains unsupported options.

## Q14. The surrounding ecosystem

- answer: keep unchanged initially. eventual replacement of tleap and parmchk2 eventually.

## Q15. A Python interface

- choice: None of these (explain in the comments box)
- comments: Definitely B, but option A should be optional (not required). Embedding python can be a pain and if one normally doesn't use that functionality, then one shouldn't be forced to build the code to add that functionality.

## Q16. How many executables

- answer: Initially just CPU, but there will likely be different code versions for the various cuda/hip precision standards.

## Q17. Order of development

- answer: We should focus on a cpu implementation of each of these steps first. Only then should we try to optimize with gpus, but we should keep the eventual gpu implementation in mind when designing the cpu code.

## Additional comments and ideas

(none)
