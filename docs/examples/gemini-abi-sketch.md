# Gemini's plugin interface sketch (ideas, not a template)

Supplied by the operator on 2026-12-01, kept word for word below. The operator's
note: these "should not be interpretted as a design template. It is merely a
collection of ideas that we may or may not want to change." What the sketch
shows, and what it leaves out compared with the architecture document, is listed
in [ARCHITECTURE.md §8](../ARCHITECTURE.md#8-plugin-architecture-and-the-licensing-boundary).

---

## Shared C ABI Header (ext_force_abi.h)
Distribute only this header to plugin authors. It contains plain C types, pointers/counts, and void*—no C++ containers, templates, or proprietary host headers.

```c
#ifndef EXT_FORCE_ABI_H
#define EXT_FORCE_ABI_H

#include <stddef.h>
#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

#define EXT_FORCE_ABI_VERSION 1U

typedef struct {
    const char* key;
    const char* value;
} ext_kv_t;

typedef struct {
    uint32_t abi_version;
    const char* model_path;
    const char* device;        /* e.g., "cpu", "cuda:0", or NULL */
    size_t n_options;
    const ext_kv_t* options;
} ext_plugin_config_t;

typedef struct {
    const char* label;         /* optional tag from input file */
    size_t n_atoms;
    const int* atom_indices;   /* indices into full-system SoA arrays */
    double weight;             /* fragment energy/force multiplier */
    size_t n_options;
    const ext_kv_t* options;
} ext_fragment_config_t;

/* Creates a plugin instance; returns non-null void* handle on success. */
typedef void* (*ext_create_fn)(const ext_plugin_config_t* cfg);

/* Registers a fragment; returns >= 0 fragment ID on success, < 0 on error. */
typedef int (*ext_init_fragment_fn)(void* handle, const ext_fragment_config_t* frag_cfg);

/* Evaluates all registered fragments for current coordinates (x, y, z) and
 * 3x3 row-major box_cell, accumulating (+=) into out_energy, out_fx/fy/fz,
 * and 9-element row-major out_virial. Returns 0 on success, != 0 on error. */
typedef int (*ext_eval_fn)(void* handle,
                           size_t n_total_atoms,
                           const double* x,
                           const double* y,
                           const double* z,
                           const double* box_cell,
                           double* out_energy,
                           double* out_fx,
                           double* out_fy,
                           double* out_fz,
                           double* out_virial);

/* Optional: inspect a single fragment's last energy contribution by ID. */
typedef int (*ext_get_fragment_energy_fn)(void* handle, int frag_id, double* out_energy);

/* Destroys a plugin instance and releases all memory owned by it. */
typedef void (*ext_destroy_fn)(void* handle);

#ifdef __cplusplus
}
#endif

#endif /* EXT_FORCE_ABI_H */
```

## Example Plugin Implementation (ml_subset_plugin.cpp)
The plugin owns its internal C++ structs (FragmentEntry, PluginState), copies atom_indices and options during init_fragment, assigns each fragment an integer frag_id, and accumulates results in ext_eval.

```cpp
#include "ext_force_abi.h"

#include <cstdlib>
#include <cstring>
#include <string>
#include <vector>

namespace {

struct FragmentEntry {
    int id = -1;
    std::string label;
    std::vector<int> atom_indices;
    double weight = 1.0;
    double scale = 1.0;
    double last_energy = 0.0;
};

struct PluginState {
    std::string model_path;
    std::string device;
    std::vector<FragmentEntry> fragments;

    // Placeholder for loaded model / backend session / batch scratch buffers.
    bool model_loaded = false;
};

const char* find_option(size_t n, const ext_kv_t* opts, const char* target_key) {
    if (!opts) return nullptr;
    for (size_t i = 0; i < n; ++i) {
        if (opts[i].key && std::strcmp(opts[i].key, target_key) == 0) {
            return opts[i].value;
        }
    }
    return nullptr;
}

} // namespace

extern "C" void* ext_create(const ext_plugin_config_t* cfg) {
    if (!cfg || cfg->abi_version != EXT_FORCE_ABI_VERSION) {
        return nullptr;
    }

    auto* state = new (std::nothrow) PluginState{};
    if (!state) return nullptr;

    if (cfg->model_path) state->model_path = cfg->model_path;
    if (cfg->device)     state->device = cfg->device;

    // Load ML weights / session once here using state->model_path and state->device.
    state->model_loaded = true;
    return static_cast<void*>(state);
}

extern "C" int ext_init_fragment(void* handle, const ext_fragment_config_t* frag_cfg) {
    auto* state = static_cast<PluginState*>(handle);
    if (!state || !frag_cfg || !frag_cfg->atom_indices || frag_cfg->n_atoms == 0) {
        return -1;
    }

    FragmentEntry frag;
    frag.id = static_cast<int>(state->fragments.size());
    frag.label = frag_cfg->label ? frag_cfg->label : ("frag_" + std::to_string(frag.id));
    frag.atom_indices.assign(frag_cfg->atom_indices, frag_cfg->atom_indices + frag_cfg->n_atoms);
    frag.weight = frag_cfg->weight;

    if (const char* scale_str = find_option(frag_cfg->n_options, frag_cfg->options, "scale")) {
        frag.scale = std::strtod(scale_str, nullptr);
    }

    state->fragments.push_back(std::move(frag));
    return frag.id;
}

extern "C" int ext_eval(void* handle,
                        size_t n_total_atoms,
                        const double* x,
                        const double* y,
                        const double* z,
                        const double* /*box_cell*/,
                        double* out_energy,
                        double* out_fx,
                        double* out_fy,
                        double* out_fz,
                        double* out_virial) {
    auto* state = static_cast<PluginState*>(handle);
    if (!state || !state->model_loaded || !x || !y || !z || !out_energy || !out_fx || !out_fy || !out_fz) {
        return -1;
    }

    // In real ML usage, gather coordinates across all fragments in state->fragments,
    // run a batched inference pass, and scatter/accumulate forces & virial.
    for (auto& frag : state->fragments) {
        double frag_e = 0.0;

        for (int idx : frag.atom_indices) {
            if (idx < 0 || static_cast<size_t>(idx) >= n_total_atoms) {
                return -2;
            }
            const double factor = frag.weight * frag.scale;
            const double fx_i = -0.01 * x[idx] * factor;
            const double fy_i = -0.01 * y[idx] * factor;
            const double fz_i = -0.01 * z[idx] * factor;

            out_fx[idx] += fx_i;
            out_fy[idx] += fy_i;
            out_fz[idx] += fz_i;
            frag_e += 0.005 * (x[idx] * x[idx] + y[idx] * y[idx] + z[idx] * z[idx]) * factor;

            if (out_virial) {
                // Example outer-product contribution; apply PBC/minimum-image convention as needed.
                out_virial[0] += x[idx] * fx_i;
                out_virial[4] += y[idx] * fy_i;
                out_virial[8] += z[idx] * fz_i;
            }
        }

        frag.last_energy = frag_e;
        *out_energy += frag_e;
    }

    return 0;
}

extern "C" int ext_get_fragment_energy(void* handle, int frag_id, double* out_energy) {
    auto* state = static_cast<PluginState*>(handle);
    if (!state || !out_energy || frag_id < 0 || static_cast<size_t>(frag_id) >= state->fragments.size()) {
        return -1;
    }
    *out_energy = state->fragments[static_cast<size_t>(frag_id)].last_energy;
    return 0;
}

extern "C" void ext_destroy(void* handle) {
    delete static_cast<PluginState*>(handle);
}
```

## Example Host Engine (md_host.cpp)
The host keeps its own SoA arrays (x, y, z, fx, fy, fz), loads the shared library once via dlopen/dlsym, creates one plugin handle, registers multiple fragments with per-fragment options, and calls ext_eval during the step loop.

```cpp
#include "ext_force_abi.h"

#include <dlfcn.h>
#include <iostream>
#include <string>
#include <vector>

struct LoadedPlugin {
    void* dl_handle = nullptr;
    void* instance = nullptr;
    ext_create_fn create = nullptr;
    ext_init_fragment_fn init_fragment = nullptr;
    ext_eval_fn eval = nullptr;
    ext_get_fragment_energy_fn get_fragment_energy = nullptr;
    ext_destroy_fn destroy = nullptr;

    ~LoadedPlugin() {
        if (instance && destroy) destroy(instance);
        if (dl_handle) dlclose(dl_handle);
    }
};

template <typename FnPtr>
bool load_sym(void* dl_handle, const char* name, FnPtr* out_fn) {
    dlerror();
    void* sym = dlsym(dl_handle, name);
    const char* err = dlerror();
    if (err != nullptr || !sym) {
        std::cerr << "Failed to load symbol " << name << ": " << (err ? err : "null") << "\n";
        return false;
    }
    *out_fn = reinterpret_cast<FnPtr>(sym);
    return true;
}

bool open_plugin(const std::string& so_path, const ext_plugin_config_t& cfg, LoadedPlugin& out) {
    out.dl_handle = dlopen(so_path.c_str(), RTLD_NOW | RTLD_LOCAL);
    if (!out.dl_handle) {
        std::cerr << "dlopen failed for " << so_path << ": " << dlerror() << "\n";
        return false;
    }

    if (!load_sym(out.dl_handle, "ext_create", &out.create) ||
        !load_sym(out.dl_handle, "ext_init_fragment", &out.init_fragment) ||
        !load_sym(out.dl_handle, "ext_eval", &out.eval) ||
        !load_sym(out.dl_handle, "ext_destroy", &out.destroy)) {
        return false;
    }

    // Optional symbol lookup
    out.get_fragment_energy = reinterpret_cast<ext_get_fragment_energy_fn>(
        dlsym(out.dl_handle, "ext_get_fragment_energy"));

    out.instance = out.create(&cfg);
    if (!out.instance) {
        std::cerr << "ext_create returned null\n";
        return false;
    }
    return true;
}

int main() {
    // Host SoA coordinates and forces for 6 atoms
    const size_t n_atoms = 6;
    std::vector<double> x = {0.0, 1.0, 2.0, 5.0, 6.0, 7.0};
    std::vector<double> y = {0.0, 0.5, 0.0, 2.0, 2.5, 2.0};
    std::vector<double> z = {0.0, 0.0, 0.5, 1.0, 1.0, 1.5};
    std::vector<double> fx(n_atoms, 0.0);
    std::vector<double> fy(n_atoms, 0.0);
    std::vector<double> fz(n_atoms, 0.0);
    double box_cell[9] = {20.0, 0.0, 0.0,
                          0.0, 20.0, 0.0,
                          0.0, 0.0, 20.0};

    // Suppose the input file specified plugin path, model, and two fragments
    std::vector<ext_kv_t> plugin_opts = {{"precision", "fp32"}};
    ext_plugin_config_t plugin_cfg{
        EXT_FORCE_ABI_VERSION,
        "/path/to/model.pt",
        "cpu",
        plugin_opts.size(),
        plugin_opts.data()
    };

    LoadedPlugin plugin;
    if (!open_plugin("./libml_subset_plugin.so", plugin_cfg, plugin)) {
        return 1;
    }

    std::vector<int> frag0_atoms = {0, 1, 2};
    std::vector<ext_kv_t> frag0_opts = {{"scale", "1.0"}};
    ext_fragment_config_t frag0_cfg{
        "ligand_a",
        frag0_atoms.size(),
        frag0_atoms.data(),
        1.0,
        frag0_opts.size(),
        frag0_opts.data()
    };

    std::vector<int> frag1_atoms = {3, 4, 5};
    std::vector<ext_kv_t> frag1_opts = {{"scale", "0.5"}};
    ext_fragment_config_t frag1_cfg{
        "ligand_b",
        frag1_atoms.size(),
        frag1_atoms.data(),
        1.0,
        frag1_opts.size(),
        frag1_opts.data()
    };

    int frag0_id = plugin.init_fragment(plugin.instance, &frag0_cfg);
    int frag1_id = plugin.init_fragment(plugin.instance, &frag1_cfg);
    if (frag0_id < 0 || frag1_id < 0) {
        std::cerr << "Failed to initialize fragments\n";
        return 1;
    }

    // Example MD step loop
    for (int step = 0; step < 3; ++step) {
        double total_energy = 0.0;
        double virial[9] = {0.0};

        // Zero forces before MM + plugin accumulation
        std::fill(fx.begin(), fx.end(), 0.0);
        std::fill(fy.begin(), fy.end(), 0.0);
        std::fill(fz.begin(), fz.end(), 0.0);

        if (plugin.eval(plugin.instance, n_atoms,
                        x.data(), y.data(), z.data(), box_cell,
                        &total_energy, fx.data(), fy.data(), fz.data(), virial) != 0) {
            std::cerr << "ext_eval failed at step " << step << "\n";
            return 1;
        }

        double e0 = 0.0, e1 = 0.0;
        if (plugin.get_fragment_energy) {
            plugin.get_fragment_energy(plugin.instance, frag0_id, &e0);
            plugin.get_fragment_energy(plugin.instance, frag1_id, &e1);
        }

        std::cout << "Step " << step
                  << " | E_total=" << total_energy
                  << " | E_frag0=" << e0
                  << " | E_frag1=" << e1 << "\n";
    }

    return 0;
}
```

---

## Sketch 2: capabilities and MPI rank groups (supplied by the operator, 2026-12-01)

Kept word for word; the prose that came with it is in
[ARCHITECTURE.md §3](../ARCHITECTURE.md#3-execution-model-backends-streams-and-scheduling-new-section).

```c
#ifndef EXT_FORCE_ABI_H
#define EXT_FORCE_ABI_H

#include <stdint.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef enum {
    EXT_CAP_NONE          = 0U,
    EXT_CAP_VIRIAL        = 1U << 0,
    EXT_CAP_NEIGHBOR_LIST = 1U << 1,
    EXT_CAP_MPI           = 1U << 2,
    EXT_CAP_MULTI_FRAG    = 1U << 3
} ext_capability_flags_t;

typedef struct {
    uint32_t capabilities;        /* bitmask of ext_capability_flags_t */
    int needs_neighbor_list;      /* non-zero if host should supply neighbor list */
    int preferred_nlist_format;   /* plugin-defined or agreed format enum */
    double neighbor_cutoff;       /* cutoff distance if needs_neighbor_list != 0 */
} ext_capabilities_t;

typedef struct {
    const char* name;
    const char* model_path;
    int has_mpi;                  /* 1 if MPI is active for this instance, 0 otherwise */
    void* mpi_comm_ptr;           /* pointer to MPI_Comm (e.g. &comm), or NULL */
    int group_rank;               /* rank within assigned communicator (0 if non-MPI) */
    int group_size;               /* size of assigned communicator (1 if non-MPI) */
} ext_plugin_init_t;

typedef void* (*ext_create_fn)(const ext_plugin_init_t* cfg);
typedef int   (*ext_get_caps_fn)(void* handle, ext_capabilities_t* out_caps);
typedef void  (*ext_destroy_fn)(void* handle);

#ifdef __cplusplus
}
#endif

#endif /* EXT_FORCE_ABI_H */
```
