# Round R01: synthesis, follow-up questions and internal review

Written by the coordinator (Claude) from `rounds/R01/COLLECTED.md` and
`docs/ARCHITECTURE.md`. One person answered (tjgiese). The quorum is 3 answers, so
**every question is proposed as `open`**: nothing below is agreed, and a single
answer cannot show agreement or conflict. Quotes are exact and attributed. Text
labelled "(coordinator)" is the coordinator's own reading, not anyone's position.

No one wrote in the "anything else" box.

---

## Part 1. Synthesis per question

### Q1. Users and use cases. 1 answer. Proposed status: open

- tjgiese: "amber developers. pure mm, qm/mm, ml/mm, and pure-ml simulations."

(coordinator) The first users named are Amber developers, not end users. The answer
lists four simulation kinds, including pure-ML (no MM region), which the draft did not
mention. No speed or free-energy requirement was stated.

### Q2. Scale target. 1 answer. Proposed status: open

- tjgiese ticked **Q2-C** (multi-node domain decomposition) and wrote: "CPU
  implementation initially. data structures designed so that several GPUs or nodes can
  be added later."

(coordinator) The comment reads close to Q2-D ("designed so that several GPUs or nodes
can be added later"), but starting from the CPU rather than a single GPU. The ticked box
and the comment may mean different things; see follow-up F-Q2-1.

### Q3. Coupling schemes. 1 answer. Proposed status: open

- tjgiese: "electrostatic embedding.  additive, but allow the flexibility to implement
  oniom"

(coordinator) Required first: electrostatic embedding, additive energy. Later:
subtractive (ONIOM). Mechanical and polarizable embedding were not mentioned.

### Q4. Double counting at boundaries. 1 answer. Proposed status: open

- tjgiese ticked "I do not understand the context of the question, or it is outside my
  field of expertise" and asked: "is sander qm/mm described by Q4-C? Darrin mentioned
  Q4-A in the past, but is that how one would implement standard electrostatic embedding
  qm/mm?"

(coordinator) The question needs more context: a worked example of what sander does
today for electrostatic embedding would let people map the options onto known code.

### Q5. Regions on different devices. 1 answer. Proposed status: open

- tjgiese: "if everything can run on gpu, then run everything on gpu. The things on cpu
  are the things that can't run on gpu, or if the input file told it to run on cpu."

(coordinator) Yes, mixed devices are allowed; the default is GPU where possible, with an
input-file override. Who schedules overlap between devices was not addressed.

### Q6. Can regions change during a run? 1 answer. Proposed status: open

- tjgiese ticked **Q6-A** (regions fixed at setup for the whole run), no comment.

### Q7. GPU portability. 1 answer. Proposed status: open

- tjgiese ticked **Q7-A** (separate CUDA and HIP code), no comment.

### Q8. Bit-for-bit reproducibility. 1 answer. Proposed status: open

- tjgiese ticked **Q8-B** (bit-identical only for a reference build; fast builds within
  stated tolerances), no comment.

### Q9. Precision per build or per region. 1 answer. Proposed status: open

- tjgiese ticked "None of these" and wrote: "per executable for MM. The main program
  doesn't know the precision details of the plugins. The cpu code uses double precision,
  and the plugin interface uses double precision."

(coordinator) MM precision is per executable; each plugin (QM, ML) chooses its own
internal precision, invisible to the core; data cross the plugin interface in double
precision.

### Q10. Licensing of plugins. 1 answer. Proposed status: open

- tjgiese: "don't distribute the gpl code. the main program can't extract internal
  information from the plugins beyond what the public interface provides, so we don't
  really know what the plugin data structures look like."

(coordinator) Position: GPL code is not shipped with the core, and the core sees plugins
only through the public interface. No list of required external codes or licenses was
given. These are legal claims; see the claims to check.

### Q11. Long-range electrostatics with QM/ML regions. 1 answer. Proposed status: open

- tjgiese ticked **Q11-C** (both PME and cutoff, chosen per run) and wrote: "We should
  also support composite ewald method. We should also support an effective cosmo-like
  surface that projects the long range potential on a series of point charges around the
  QM molecule, because this would support most external qm packages."

(coordinator) Four options in total: Ewald embedding, cutoff, a composite Ewald method,
and a surface of point charges that represents the long-range potential so external QM
codes that only accept point charges can be used.

### Q12. Which ML potentials first. 1 answer. Proposed status: open

- tjgiese: "Let's start with pytorch. There might need to be different compilations for
  different ML backend software infrastructure."

(coordinator) The answer names a runtime (PyTorch), not a model family.

### Q13. Existing Amber files and input. 1 answer. Proposed status: open

- tjgiese ticked **Q13-B** and wrote: "read existing parm7, rst7, netcdf, disang, and
  mdin formats, but also support a new json format to replace mdin. Write the input to
  detect the json/mdin formatting and produce an error message if the mdin contains
  unsupported options."

(coordinator) This differs from Q13-B as written: mdin is read directly (not only
converted), alongside a new JSON input; DISANG restraint files are also read.

### Q14. Ecosystem. 1 answer. Proposed status: open

- tjgiese: "keep unchanged initially. eventual replacement of tleap and parmchk2
  eventually."

### Q15. A Python interface. 1 answer. Proposed status: open

- tjgiese ticked "None of these" and wrote: "Definitely B, but option A should be
  optional (not required). Embedding python can be a pain and if one normally doesn't use
  that functionality, then one shouldn't be forced to build the code to add that
  functionality."

(coordinator) Thin bindings for setup and analysis (Q15-B) always; a step-by-step API
(Q15-A) as an optional build feature.

### Q16. How many executables. 1 answer. Proposed status: open

- tjgiese: "Initially just CPU, but there will likely be different code versions for the
  various cuda/hip precision standards."

### Q17. Order of development. 1 answer. Proposed status: open

- tjgiese: "We should focus on a cpu implementation of each of these steps first. Only
  then should we try to optimize with gpus, but we should keep the eventual gpu
  implementation in mind when designing the cpu code."

(coordinator) The phase order (MM, one QM region, one ML region, composites) was not
disputed; each phase is done on the CPU first. No acceptance test was proposed.

---

## Part 2. Follow-up questions

Each is worded to stand on its own. At most three per question.

**Q1**
- F-Q1-1: If the first users are Amber developers, what must the first release let them
  do that they cannot do today (for example, add a new QM or ML model without touching
  the core), and how will we know it works?
- F-Q1-2: Pure-ML simulations (the whole system described by an ML potential) were named
  as a first-release use case. Must they support periodic boxes and long-range
  electrostatics, or are they gas-phase or short-range only at first?
- F-Q1-3: Which existing Amber capabilities, if any (free-energy methods, replica
  exchange, restraints, constant pH), must the first release include?

**Q2**
- F-Q2-1: The one answer ticked multi-node domain decomposition but described starting
  on the CPU and designing so that GPUs or nodes can be added later. Is MPI domain
  decomposition a requirement of the first release, or a later extension the data
  structures must allow?
- F-Q2-2: Should the first CPU implementation use MPI, shared-memory threads (OpenMP), or
  both?
- F-Q2-3: When a simulation is spread over several ranks or devices, does each QM or ML
  region live on one rank, or must a single region be split across ranks?

**Q3**
- F-Q3-1: Are mechanical embedding and polarizable embedding needed at all, and if so,
  in which release?
- F-Q3-2: For electrostatic embedding across a covalent boundary, which link-atom and
  charge-redistribution scheme must be supported first (for example, the one sander uses
  today)?
- F-Q3-3: To keep ONIOM (subtractive energy) possible later, must an MM model be able to
  evaluate a subset of atoms (the inner region) as a separate calculation? Should the
  first release's interfaces require that?

**Q4**
- F-Q4-1: In sander's electrostatic-embedding QM/MM today, which code removes the MM
  bonded terms and MM-MM charge interactions inside the QM region and across the
  boundary? Which of the three options (coupling object, each model, separate boundary
  component) does that correspond to?
- F-Q4-2: With PME on, part of the double-counting correction is in reciprocal space and
  involves the whole periodic system. Can that correction belong to a single coupling
  between two regions, or must it be owned centrally?

**Q5**
- F-Q5-1: When a CPU region and a GPU region run at the same time, who decides the order
  of work and the synchronization points within a step: the core's step scheduler, or
  each plugin?
- F-Q5-2: Is overlapping CPU and GPU work within one step a requirement, or is running
  them one after another acceptable at first?
- F-Q5-3: In the input file, is the device chosen per region, per plugin, or for the
  whole run?

**Q6**
- F-Q6-1: Regions fixed at setup means a region's atom list never changes. May its
  boundary data change during a run (for example, the set of MM atoms inside the
  electrostatic cutoff of a QM region, which changes as molecules move)?
- F-Q6-2: Should the data structures leave room for adaptive QM/MM later, or is it ruled
  out for this code?

**Q7**
- F-Q7-1: With separate CUDA and HIP code, how is it kept from drifting apart: generated
  from one source by a script (for example hipify), shared headers with thin
  vendor-specific kernels, or fully separate maintenance?
- F-Q7-2: Are AMD GPUs a first-GPU-release target, or can HIP follow CUDA?

**Q8**
- F-Q8-1: Which build is the reference build that must be bit-identical, and does
  bit-identical have to hold when the number of MPI ranks or threads changes?
- F-Q8-2: Must the reference build stay bit-identical when external plugins (QM codes,
  PyTorch models) are used, given that the core does not control their arithmetic?
- F-Q8-3: Must restarting from a checkpoint reproduce the uninterrupted run bit for bit?

**Q9**
- F-Q9-1: If the plugin interface passes data in double precision, does a GPU-resident
  plugin (for example a float32 ML model) receive host arrays, device arrays, or either?
- F-Q9-2: Which MM precision models are needed for GPU builds (for example the SPFP and
  DPFP models pmemd.cuda has)?

**Q10**
- F-Q10-1: Under which license will the new core itself be released (proprietary,
  open-source, or split like Amber and AmberTools today), and may it reuse code from
  existing AmberTools programs such as sander or sqm?
- F-Q10-2: Which external codes must be usable as plugins, and under which licenses?
- F-Q10-3: Who writes and distributes the adapter that connects a GPL code to the core's
  plugin interface, and has that arrangement been checked by a lawyer?

**Q11**
- F-Q11-1: Which "composite Ewald method" is meant (a published reference), and is it
  needed in the first QM/MM release or later?
- F-Q11-2: For the surface of point charges that represents the long-range potential
  around the QM region: how are the charges placed and fitted, and are they updated every
  step?
- F-Q11-3: With Ewald embedding, is the QM charge distribution updated inside the SCF
  iterations (as sander's QM/MM-Ewald can do) or once per step, and must ML regions with
  predicted charges take part the same way?

**Q12**
- F-Q12-1: Which ML model family should be the first one supported through PyTorch, and
  which existing model should be the first test case?
- F-Q12-2: Is the ML model loaded through LibTorch (no Python at run time), or does the
  engine call a Python PyTorch model?
- F-Q12-3: Does the ML model build its own neighbor list or use the engine's?

**Q13**
- F-Q13-1: Is the new JSON input a one-to-one rewrite of mdin options, or a new structure
  (for example one that describes regions and couplings), with mdin mapped onto it?
- F-Q13-2: Where are regions, couplings and plugin choices described: in the JSON input,
  in mdin, in the topology, or in a separate file?
- F-Q13-3: Which output files must match today's Amber (mdout layout, NetCDF trajectory
  and restart conventions) so that existing analysis tools keep working?

**Q14**
- F-Q14-1: If tleap and the existing tools stay unchanged, how are QM, ML and region
  information that parm7 cannot hold passed to the new code?
- F-Q14-2: Must cpptraj and ParmEd read every file the new code writes without changes?

**Q15**
- F-Q15-1: Are the thin Python bindings built on the same C interface that plugins use,
  or on a separate C++ binding layer (for example pybind11 or nanobind)?
- F-Q15-2: If the step-by-step Python API is an optional build feature, which parts of
  the orchestration layer must be designed now so that it can be added without
  restructuring?

**Q16**
- F-Q16-1: Are ML backends and Python support compile-time options (more executables) or
  run-time plugins (one executable)?
- F-Q16-2: Which configurations must every change be tested on, and which only nightly
  or before a release?

**Q17**
- F-Q17-1: What is the first milestone's acceptance test for the CPU MM-only phase:
  which systems, matching which sander or pmemd energies and forces to how many digits?
- F-Q17-2: Is the GPU work for a phase started after all four CPU phases are done, or
  after each CPU phase?
- F-Q17-3: What speed, if any, must the CPU implementation reach for it to count as
  done?

---

## Part 3. Internal review

Problems the coordinator found in `docs/ARCHITECTURE.md` read together with the answers,
which no contributor raised. Each ends with the question that would need answering.

**RV1 (blocking). The license of the core is undecided, and it limits what code can be
reused.** §1 says "Proprietary core MD engine", but the rewrite covers AmberTools, which
is distributed as open source today, and the natural starting points for QM/MM (sander,
sqm, QM/MM-Ewald) are AmberTools code. Porting or reusing that code into a proprietary
core may not be allowed, and the choice is very hard to change once code is written.
*Question:* Under which license is the core released, and which existing Amber/AmberTools
code may it reuse?

**RV2 (major). The goals, roadmap and answers disagree on CPU versus GPU first.** The
stated purpose leads with GPU acceleration, and §18 phase 1 is "plain MD with PME on one
GPU, matching pmemd energies and throughput". The answers to Q2, Q16 and Q17 put a CPU
implementation first for every phase. The draft's low-level rules (§4 to §6) are written
for GPUs. A CPU-first design with MPI domain decomposition uses different core data
structures (per-rank atom ownership, halo exchange) from a single-GPU design that keeps
the whole system on one device.
*Question:* Is the CPU implementation a reference and prototype that the GPU version
replaces, or the production code that the GPU version must share its data structures
with, and which of the two does phase 1's acceptance test measure?

**RV3 (major). A double-precision host-side plugin interface conflicts with GPU plugins.**
The Q9 answer has the plugin interface use double precision; §8's notes propose passing
device pointers and a CUDA/HIP stream so GPU plugins never copy through the host; ML
models usually run in float32 on the GPU (§6, §10). If the interface is host-side double,
every GPU QM or ML plugin copies coordinates and forces through the CPU and converts them
each step. The plugin interface is a C ABI that external codes build against, so it is
expensive to change after the first release.
*Question:* Does the first plugin interface carry device memory and a stream, and in
which precision are coordinates, forces and charges passed for GPU plugins?

**RV4 (major). Long-range electrostatics with external plugins needs more from the plugin
interface than energies and forces.** The Q11 answer asks for Ewald embedding, a cutoff,
a composite Ewald method and a point-charge surface, with external QM packages. Ewald
embedding needs the QM code to accept the periodic potential (or its gradient) at its
atoms and to return its charges, possibly inside its SCF iterations; double-counting
corrections in reciprocal space involve the whole system (see F-Q4-2). None of this is in
the draft's plugin contract (§8), and the step schedule (§3) depends on it.
*Question:* What must a QM or ML plugin accept and return for each long-range scheme
(external potential, MM charges, its own charges, SCF callbacks), and which schemes are
required of every plugin?

**RV5 (major). Determinism for the reference build is undefined once plugins or several
ranks are used.** Q8-B makes a reference build bit-reproducible, but the Q2 answer adds
MPI domain decomposition, and QM and ML work runs in external plugins (PyTorch, GPL QM
codes) whose arithmetic the core does not control. Sums across ranks or threads change
order with the rank count. The guarantee also sets the checkpoint format (§15).
*Question:* Which components and run settings (rank count, thread count, plugins) does the
reference-build determinism guarantee cover?

**RV6 (major). The build matrix has no rule for compile-time versus run-time options.**
The answers add, as possible separate builds: CPU, CUDA and HIP code kept separately
(Q7), several GPU precision models (Q16), "different compilations for different ML
backend software infrastructure" (Q12), MPI (Q2) and an optional embedded Python (Q15).
Each multiplies the executables to build and test on real GPUs (§14). Separately, plugins
loaded with `dlopen` that use CUDA, and LibTorch, which ships its own CUDA libraries, must
use compatible CUDA/HIP runtime versions in one process; the draft does not say how that
is managed.
*Question:* Which options are compile-time (separate executables) and which are run-time
plugins, and how are GPU runtime versions kept compatible between the core and its
plugins?

### Claims in the answers that should be checked

- "don't distribute the gpl code" as enough to keep the core separate from GPL plugins:
  whether GPL obligations also apply to whoever distributes an adapter plugin written
  against the core's interface (tjgiese, Q10).
- "the main program can't extract internal information from the plugins beyond what the
  public interface provides, so we don't really know what the plugin data structures look
  like": whether this keeps the works legally separate under the FSF's view that plugins
  sharing data structures with the host can form a combined work (tjgiese, Q10).
- An effective point-charge surface "would support most external qm packages": which of
  the QM packages the group needs accept external point charges and return what the
  coupling needs (tjgiese, Q11).
- "is sander qm/mm described by Q4-C?": how sander actually removes double-counted terms
  in electrostatic embedding (question raised by tjgiese, Q4).
- "Darrin mentioned Q4-A in the past": a recollection of another person's position, to
  confirm with that person (tjgiese, Q4).
- "There might need to be different compilations for different ML backend software
  infrastructure": whether ML backends can instead be loaded as run-time plugins (tjgiese,
  Q12).
