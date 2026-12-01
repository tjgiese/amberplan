# 6. ML codes that need different library versions

Survey questions: **Q19** (conflicting ML runtime versions).

## The concern, in the operator's words

The operator's guidelines do not discuss library-version conflicts directly.
The guidelines that frame the question are the plugin model itself:

> * **Licensing & Modularity:** Proprietary core MD engine with support for external plugins (such as GPL-licensed QM modules) loaded dynamically at runtime.

> * Load plugins dynamically at runtime (`dlopen`/`dlsym` or `LoadLibrary`/`GetProcAddress`).

## The problem in plain words

An ML potential is a trained model plus the library that runs it: PyTorch or
its C++ form LibTorch, TensorFlow, JAX, often a specific CUDA version, and
sometimes a Python interpreter. These libraries are large, and a model is
often built and tested against one exact version. One model's plugin may need
LibTorch 2.1 with CUDA 11.8; another may need LibTorch 2.5 with CUDA 12.4.

Loading a plugin with `dlopen` puts it, and the libraries it depends on, into
the engine's own process. Two versions of the same library in one process
usually do not work: on Linux the second plugin's dependency often resolves
to the copy already loaded under the same name, or the two copies clash over
shared global state (one CUDA context per device, one Python interpreter per
process). Loading with `RTLD_LOCAL` keeps a plugin's own symbols private, but
in general does not stop its dependencies from colliding. (This is a general
description of how shared libraries behave; whether a particular pair of
library versions can coexist has to be tested case by case.)

So a simulation with two ML regions, or an ML region plus a QM code with its
own dependencies, may need two library stacks that cannot share a process.
Q19 asks how such a run works.

A proposal from another AI model (Gemini), supplied by the operator, names
two ways out: "separate out-of-process worker nodes with shared memory / IPC
behind the same C ABI pattern when step latency allows, or dedicated
plugin/runtime builds when running a single pinned stack." (IPC is
inter-process communication.)

| | In-process plugin | Worker process |
|-|-------------------|----------------|
| Library stack | must match the engine and other plugins | its own |
| Per-step cost | a function call | write coordinates, signal, wait, read forces |
| GPU data | pointers on the engine's stream (zero copy) | copied, unless device memory is shared between processes |
| A crash | takes down the run | can be detected and reported |

## The picture

```mermaid
flowchart LR
    subgraph P1["Engine process"]
        ENG["Engine<br/>step loop"]
        IN["ML plugin A<br/>LibTorch 2.5"]
        PROXY["Worker proxy<br/>(same C interface)"]
    end
    SHM[("Shared memory<br/>coords in,<br/>forces out")]
    subgraph P2["Worker process"]
        WK["ML plugin B<br/>LibTorch 2.1"]
    end
    ENG -->|"eval: pointers"| IN
    ENG -->|"eval: pointers"| PROXY
    PROXY <-->|"copy +<br/>signal"| SHM
    SHM <--> WK
```

To the engine, plugin B looks like any plugin: a proxy implements the same C
interface and forwards the work. Only the proxy knows a second process
exists.

## The options

The code on this page is illustration, simplified to show one idea each. It
is not proposed code. Objects own their data in C++ containers; raw pointers
appear only at the plugin interface and in the shared-memory buffer, which
is itself a C-style crossing between processes.

### Q19-A: out-of-process workers behind the same plugin interface

```cpp
// Engine side: a proxy that satisfies the ordinary plugin interface.
class WorkerProxy {
public:
    WorkerProxy(const std::string& worker_exe, const PluginConfig& cfg);
    int eval(std::size_t n, const double* x, const double* y, const double* z,
             const double* box, double* energy,
             double* fx, double* fy, double* fz) {
        std::copy(x, x + n, shm_.x());  std::copy(y, y + n, shm_.y());
        std::copy(z, z + n, shm_.z());  std::copy(box, box + 9, shm_.box());
        shm_.post_request();            // wake the worker
        if (!shm_.wait_reply(timeout_)) return EXT_ERR_WORKER_TIMEOUT;
        *energy += shm_.energy();
        for (std::size_t i = 0; i < n; ++i) {       // accumulate, as any plugin does
            fx[i] += shm_.fx()[i]; fy[i] += shm_.fy()[i]; fz[i] += shm_.fz()[i];
        }
        return shm_.status();
    }
private:
    SharedSegment shm_;       // owns the mapping; unmaps in its destructor
    Process       worker_;    // owns the child process; stops it in its destructor
    std::chrono::milliseconds timeout_{10000};
};
```

**Benefits**

- Any combination of library versions can run in one simulation.
- Plugins need no change: the worker loads an ordinary plugin library.
- A worker crash can be reported cleanly instead of killing the run.
- The same mechanism can host an MPI-parallel plugin built with another MPI
  library ([page 5](05-mpi-rank-groups.md), Q28-B).

**Limitations**

- A copy and a synchronization every step. For an expensive ML model this
  may be small next to the inference; for a cheap one it may dominate.
- Direct GPU-to-GPU passing (on the engine's stream) is lost, unless device
  memory is shared between processes (CUDA IPC), which brings its own
  constraints.
- Two processes to start, place on the right GPU, and shut down; error
  handling spans both.

### Q19-B: one build per library stack

The engine and its plugins are built together against one fixed stack. A run
may load only plugins from that stack; the engine checks at load.

```cpp
// Each plugin reports the stack it was built against (a capability, page 2).
const std::string engine_stack = "torch-2.5.1+cu124";   // fixed at build time

void check_stack(const LoadedPlugin& p) {
    std::string s = p.capabilities().runtime_stack;      // copied from a C string
    if (!s.empty() && s != engine_stack)
        throw SetupError("plugin '" + p.name() + "' was built for " + s +
                         " but this engine uses " + engine_stack +
                         "; use the matching engine build");
}
```

**Benefits**

- In-process speed: function calls and zero-copy GPU pointers.
- One process to launch, debug and profile.
- Simple to reason about: what is loaded is what was tested together.

**Limitations**

- Two models that need different stacks cannot run in one simulation.
- One engine build per supported stack multiplies the builds to ship and test
  (Q16).
- Updating the stack for one model forces every plugin in that build to move
  with it.

### Q19-C: both, chosen per plugin

Plugins load in-process by default. When a plugin's stack conflicts with the
engine's or another plugin's, it runs as a worker, either because the input
asks for it or because the engine detects the mismatch at load.

```cpp
for (const PluginSpec& spec : input.plugins()) {
    bool conflict = stack_of(spec.library) != engine_stack;
    if (spec.mode == Mode::Worker || conflict)
        plugins.push_back(make_worker_proxy(spec));     // as in Q19-A
    else
        plugins.push_back(load_in_process(spec));       // as in Q19-B
}
// The step loop calls plugins[i].eval(...) the same way for both kinds.
```

**Benefits**: plugins that agree run at full speed; plugins that do not can
still run; the choice is per plugin and invisible to the step loop.

**Limitations**: both mechanisms to build, document and test; detecting a
conflict reliably is not trivial (a stack label must be reported and kept
honest), and a wrong guess shows up as a crash at load or a slow run.

## What else it affects

- [Page 2](02-plugin-interface.md), **Q18**: the library stack a plugin was
  built against would be one of its reported capabilities.
- [Page 5](05-mpi-rank-groups.md), **Q28**: a worker process is also the way
  out for a plugin built with a different MPI library; one mechanism could
  serve both.
- **Q12** (which ML families and runtime first): if the first models share
  one runtime, the conflict may not arise in the first release.
- **Q16** (executables): one build per stack multiplies the build matrix;
  workers add a worker executable per stack instead.
- **Q9** (precision per region): ML models usually run in `float32`; a worker
  boundary is a natural place to convert, which the guidelines' "convert at
  phase boundaries" rule already suggests.
- ARCHITECTURE §10: zero-copy GPU passing (for example through DLPack) on the
  engine's stream is what an in-process plugin keeps and a worker loses.

## The survey question

- **Q19** How should models that need conflicting library versions run in one
  simulation: out-of-process workers behind the same plugin interface, one
  build per library stack, or both (in-process by default, a worker when
  versions conflict)?
