# 11. Files, input and a Python API

Survey questions: **Q13** (existing Amber files and input), **Q14** (the
surrounding ecosystem), **Q15** (a Python interface).

## The concern, in the operator's words

From the original guidelines (architecture record, §12):

> * **Separate Authoring from Execution:** If building a visual or node/dataflow-style workflow builder (similar to ComfyUI), use it to generate validated input configurations, execution schedules, or build/code configurations—not as a per-step node interpreter inside the MD inner loop.

## The problem in plain words

This is the part of the rewrite users notice first. Three linked decisions:

- **Files (Q13).** Amber users hold large collections of topology files
  (parm7/prmtop), coordinate and restart files (rst7/inpcrd), NetCDF
  trajectories, and **mdin** input files, written as Fortran namelists
  (`&cntrl ... /`). The new engine can read these unchanged, or introduce new
  formats. The input format matters most: composite systems need regions,
  couplings, plugins and devices described, and the mdin namelist was not
  designed for nested structures like that.
- **Ecosystem (Q14).** Many tools read, write or call Amber: tleap builds
  systems, ParmEd edits topologies, cpptraj and the rest of AmberTools analyse
  trajectories, ffpopt fits parameters, and countless user scripts drive runs.
- **Python (Q15).** OpenMM is driven entirely from Python; Amber engines run
  from input files. A Python interface shapes the top (orchestration) layer of
  the code: who owns the simulation loop, and whether a script can change the
  system between steps.

The operator's rule above draws a line that applies to all three: tools that
**author** a simulation (a workflow builder, a Python script, a converter) may
be as flexible as they like, as long as what reaches the **execution** engine
is a validated configuration, not an interpreter that runs inside each MD step.

## The picture: authoring and execution

```mermaid
flowchart LR
    subgraph author["Authoring"]
        TL["tleap / ParmEd"]
        PY["Python script"]
        WB["Workflow builder"]
        CV["mdin converter"]
    end
    CFG[("Validated config<br/>(regions, couplings,<br/>plugins, schedule)")]
    TOP[("parm7, rst7")]
    subgraph exec["Execution"]
        ENG["Engine<br/>(C++ / GPU)"]
    end
    OUT[("NetCDF trajectory,<br/>restart, energies")]
    AN["cpptraj, ParmEd,<br/>user analysis"]
    TL --> TOP
    PY & WB & CV --> CFG
    TOP & CFG --> ENG
    ENG --> OUT --> AN
    PY -.->|"step-by-step<br/>control (Q15-A only)"| ENG
```

The dotted arrow is the decision in Q15: whether Python only authors the
configuration, or also drives the engine while it runs.

The sketches below are illustrations, simplified to show one idea; they are
not proposed formats or APIs.

## Files and input (Q13)

### Q13-A: read existing files and keep mdin

```text
QM/MM run, electrostatic embedding
 &cntrl
   imin=0, nstlim=50000, dt=0.002, ntb=2, ntp=1, barostat=2,
   ifqnt=1, cut=10.0,
 /
 &qmmm
   qmmask=':LIG', qmcharge=0, qm_theory='PM3', qmcut=10.0, qm_ewald=1,
 /
```

**Benefits**

- Existing inputs, tutorials and scripts work unchanged; users switch with no
  learning cost.
- tleap, ParmEd and cpptraj keep working, since the files are the same.

**Limitations**

- Namelists are flat: several regions, couplings and plugins each with
  options do not fit well; new namelists (`&qmmm2`, ...) accumulate.
- Every historical mdin variable becomes something the new engine must
  accept or reject explicitly.
- The parser must reproduce Fortran namelist quirks.

### Q13-B: read existing files, new input format with a converter

```yaml
# run.yaml: topology and coordinates still parm7 and rst7
topology: complex.parm7
coordinates: complex.rst7
steps: 50000
timestep_fs: 2.0
ensemble: { type: NPT, barostat: monte_carlo, temperature_K: 300 }
regions:
  - { name: active_site, atoms: ":LIG", model: qm, plugin: libsqm.so,
      method: PM3, charge: 0 }
  - { name: environment, atoms: "!:LIG", model: mm }
couplings:
  - { between: [active_site, environment], scheme: electrostatic,
      long_range: ewald }
# converted from run.mdin by:  amber-convert run.mdin > run.yaml
```

**Benefits**

- parm7, rst7 and NetCDF stay, so building and analysis tools keep working.
- The input can describe regions, couplings, plugins and devices naturally,
  and is easy to validate against a schema.
- The converter carries old mdin files over.

**Limitations**

- Users learn a new input language; documentation and tutorials must be
  rewritten.
- The converter must be maintained, and some mdin options will have no clean
  translation.
- The choice of syntax (YAML, TOML, JSON, something else) is itself a
  decision.

### Q13-C: new file formats only, with converters

```text
$ amber-convert complex.parm7 complex.rst7  -o complex.amb   # one new file
$ amber-convert run.mdin                    -o run.yaml
$ amber-md run.yaml                          # reads only new formats
```

**Benefits**

- Free to fix long-standing limits of parm7 (fixed-width fields, flag
  sections bolted on over time, no place for region or plugin data).
- One coherent set of formats designed together.

**Limitations**

- Every tool in the ecosystem (Q14) must learn the new formats, or users
  convert back and forth.
- Converters both ways become permanent infrastructure.
- The largest switching cost for users.

## The ecosystem (Q14)

Q14 is open: which tools and workflows must keep working. The main
possibilities for each tool:

```python
# Possibility 1: unchanged. The engine reads and writes what the tool expects.
#   tleap -> complex.parm7 -> new engine -> traj.nc -> cpptraj
# Possibility 2: replaced. The project ships its own tool for the task.
#   new builder -> new topology -> new engine -> new analysis
# Possibility 3: updated. The tool learns the new formats or API.
import parmed
top = parmed.load_file("complex.parm7")    # works today
top.save("complex.amb")                    # needs a ParmEd update (Q13-C)
```

**Benefits of keeping tools unchanged**: no disruption; decades of validated
tooling (tleap, ParmEd, cpptraj, ffpopt) stays in use.

**Limitations**: the engine is bound to the old formats' limits, and composite
systems need data (regions, plugins) those formats cannot hold, which then
lives in a separate file.

**Benefits of replacing or updating tools**: tools and engine evolve together;
new features reach the whole workflow.

**Limitations**: work outside the engine itself, often in projects with their
own maintainers, and a period in which old and new tools must coexist.

## A Python interface (Q15)

### Q15-A: a full Python API, step-by-step control

```python
import amber

sys = amber.System.from_files("complex.parm7", "complex.rst7")
sys.add_region("active_site", atoms=":LIG", model=amber.QM("libsqm.so", method="PM3"))
sys.couple("active_site", "rest", scheme="electrostatic")

sim = amber.Simulation(sys, integrator=amber.Langevin(dt=0.002, T=300))
for block in range(1000):
    sim.step(50)                          # engine runs 50 steps in C++/GPU
    e = sim.energies(by_region=True)
    if e["active_site"] < threshold:
        sim.set_restraint(...)            # script changes the system mid-run
```

**Benefits**

- New methods and workflows can be prototyped in a script without changing
  the engine.
- Familiar to OpenMM users; easy to combine with NumPy, analysis and ML
  tools.
- Replica-exchange or adaptive-sampling drivers can be written in Python.

**Limitations**

- Shapes the whole orchestration layer: every object must be safe to create,
  inspect and change from Python, at any time between steps.
- Python control between steps can become a bottleneck if called too often;
  the operator's rule keeps it out of the inner loop.
- Two interfaces (Python and input file) to keep consistent, unless the input
  file is itself a Python script.

### Q15-B: thin bindings for setup and analysis only

```python
import amber

cfg = amber.Config.load("run.yaml")
cfg.regions["active_site"].method = "AM1"
errors = cfg.validate("complex.parm7")    # same checks the engine runs
cfg.save("run_am1.yaml")
# then:  amber-md run_am1.yaml   (the engine runs from the file)

res = amber.read_energies("run_am1.out")  # analysis helpers
```

**Benefits**

- Python helps author and check inputs (the operator's authoring/execution
  split) without owning the run.
- The engine's top layer stays a plain C++ program driven by a file.
- Much smaller interface to maintain.

**Limitations**

- Methods that need control during a run must be built into the engine.
- Users wanting OpenMM-style scripting will not find it.

### Q15-C: no Python in the first release, designed for one

```cpp
// The orchestration layer is a C++ API the input-file driver uses;
// Python bindings (pybind11, nanobind) could wrap it later.
Simulation sim = Simulation::from_config(Config::load("run.yaml"));
while (!sim.done()) sim.run_block(50);
```

**Benefits**

- The first release focuses on the engine; no binding layer to maintain yet.
- Writing the driver against a clean C++ API keeps the door open.

**Limitations**

- Without a real user of the API, it may end up shaped around the file
  driver and need rework when Python arrives.
- Users and method developers wait for scripting.

## What else it affects

- [Regions and how they couple](07-regions-and-coupling.md): the input must
  describe regions, couplings and devices (Q3, Q5).
- [Plugin interface](02-plugin-interface.md): who parses plugin options and atom
  selections such as `":LIG"`; the record suggests the host resolves Amber
  masks into index lists for every plugin.
- [Topology, replicas and sampling methods](01-topology-replicas-sampling.md):
  pmemd-style alchemical runs need both end states described in one
  topology (Q23).
- [Scope and roadmap](12-scope-and-roadmap.md): which workflows the first
  users need (Q1).

## The survey questions

- **Q13** What should happen with Amber's existing file formats and mdin
  input: read them and keep mdin, read them with a new input format and a
  converter, or new formats only with converters?
- **Q14** Which tools and workflows must keep working with the new code, and
  which may change?
- **Q15** Should the new code have a Python interface: a full API driving a
  simulation step by step, thin bindings for setup and analysis, or none in
  the first release but designed for one?
