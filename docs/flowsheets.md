# Flowsheet Configuration

Processforge flowsheets are defined as JSON files. Use `simulation.mode` to select steady-state or dynamic behavior.

| `mode` | Solver | Use case |
|--------|--------|----------|
| `"steady"` (default) | EO — global Newton-Raphson | Steady-state without Tank units |
| `"dynamic"` | SM — ODE time-marching | Flowsheets containing Tank units |

```json
{
  "metadata": { "name": "My Flowsheet", "version": "2.0" },
  "materials": {
    "Water":   { "id": 1 },
    "Toluene": { "id": 2 },
    "Steel":   { "id": 3 }
  },
  "material_mixes": {
    "Water_Toluene_Mix": {
      "id": 1,
      "percent_type": "ao",
      "components": [
        { "name": "Water",   "fraction": 0.8 },
        { "name": "Toluene", "fraction": 0.2 }
      ]
    }
  },
  "streams": {
    "feed": { "T": 298.15, "P": 101325, "flowrate": 1.0, "material_mix": 1 }
  },
  "units": {
    "pump_1":  { "type": "Pump",  "in": "feed",       "out": "after_pump", "delta_p": 200000, "efficiency": 0.75, "material": 3 },
    "valve_1": { "type": "Valve", "in": "after_pump",  "out": "product",   "pressure_ratio": 0.5,                "material": 3 }
  },
  "simulation": {
    "mode": "steady",
    "solver": "scipy"
  }
}
```

The optional `solver` key selects the EO numerical solver for the assembled steady-state system `F(x)=0`: `"scipy"`, `"pyomo"`, or `"casadi"`. Defaults to `"scipy"` via `default_solver`.

> `simulation.solver` is the EO numerical solver. It is **not** the same as the top-level `providers` block: `providers` selects thermophysical/unit-operation engines (e.g. `coolprop`, `idaes`, `openmc`) per unit and stream, while `solver` selects how the assembled nonlinear system is solved numerically.

## Materials and composition

Stream composition can be defined in two ways:

**Explicit `z` dict** — list component mole fractions directly on the stream:

```json
"feed": { "T": 298.15, "P": 101325, "flowrate": 1.0, "z": { "Water": 0.8, "Toluene": 0.2 } }
```

**`material_mix` reference** — define a reusable mix in the top-level `material_mixes` section and reference it by `id`:

```json
"material_mixes": {
  "Water_Toluene_Mix": {
    "id": 1,
    "percent_type": "ao",
    "components": [
      { "name": "Water",   "fraction": 0.8 },
      { "name": "Toluene", "fraction": 0.2 }
    ]
  }
},
"streams": {
  "feed": { "T": 298.15, "P": 101325, "flowrate": 1.0, "material_mix": 1 }
}
```

Rules:
- `z` and `material_mix` are mutually exclusive on a single stream.
- `id` values must be unique across all mixes.
- Each component `name` in a mix must match a key in the top-level `materials` section.
- When all component fractions are provided they must sum to 1.0.

Every unit also requires a `material` integer field pointing to an `id` in the `materials` section. This identifies the structural material the unit is made of, separate from the fluid composition.

## Available Unit Operations

| Unit Type | Mode | Description | Key Parameters |
|-----------|------|-------------|----------------|
| **Pump** | Steady-state (EO) | Adds pressure rise with efficiency losses | `delta_p`, `efficiency` |
| **Valve** | Steady-state (EO) | Isenthalpic pressure reduction | `pressure_ratio` |
| **Strainer** | Steady-state (EO) | Fixed pressure drop element | `delta_p` |
| **Pipes** | Steady-state (EO) & Dynamic | Laminar flow with friction losses | `delta_p`, `diameter` |
| **Tank** | Dynamic only | Well-mixed molar tank (ODE) | `outlet_flow`, `initial_n`, `initial_T`, `P`, `duty` |
| **Flash** | Steady-state (EO, SciPy backend) | Isothermal flash separator | `P` |
| **Heater** | Steady-state (EO, SciPy backend) | Temperature control unit | `duty`, `flowrate` |

> Flash and Heater use CoolProp internally and are supported on the SciPy backend only.
> Pump, Valve, Strainer, and Pipes support all three backends (SciPy, Pyomo, CasADi).

## Recycle streams

Recycle streams require no special configuration. Any stream produced as the `out` of one unit can be used as the `in` of any other unit — including upstream units:

```json
"units": {
  "tank_1": { "type": "Tank", "in": ["feed", "recycle"], "out": "after_tank", ... },
  "pipe_1": { "in": "after_tank", "out": "recycle", ... }
}
```

## Advanced: version pins and inline overrides

A flowsheet describes **simulation intent** with `metadata`, `materials`, `material_mixes`, `streams`, `units`, and `simulation`. Engine-specific settings must not be smuggled into those sections. Instead, every run is resolved through a three-layer stack with explicit ownership:

| Layer | Where it lives | Owner |
|---|---|---|
| **1. Engine defaults** | The engine's Pydantic schema, in code (e.g. `FestimModel`, `OpenMCSetting`) | Processforge maintainers |
| **2. Experiment intent** | Flowsheet unit blocks: `solver_config` (SolverUnit engines) or top-level unit keys (hydraulic units) | Domain / physics engineer |
| **3. Escape hatch** | `overrides` / `<engine>_overrides` declared inline on the owning provider or unit | Simulation / numerical specialist |

There is deliberately **no `<engine>_defaults` block in the JSON**. Duplicating defaults into every flowsheet creates ambiguity and copy-paste drift — a reader would have to mentally merge blocks just to guess what ran. Defaults live once in code, intent lives in the flowsheet, and overrides carry only **sparse deltas**: the parameters that changed from baseline, never a full copy of the configuration. When an analyst tightens `atol`/`rtol` or tunes adaptive time-stepping to resolve a sharp desorption peak, they patch those deltas without touching the physicist's experiment definition.

### Declaring pins and overrides

| Key | Where | Purpose |
|-----|-------|---------|
| `engine_version` (alias `version`) | provider or unit | PEP 440 pin the resolved engine must satisfy |
| `overrides` | provider or unit | Generic engine settings for that owner |
| `<engine>_overrides` | provider or unit | Engine-specific settings, e.g. `openmc_overrides`, `festim_overrides` |

An override block is either a flat `key -> value` map or a list of scoped entries:

```json
"openmc_overrides": [
  { "values": { "batches": 100 }, "versions": [">=0.15"], "targets": ["unit:core"] }
]
```

- `versions` scopes an entry to resolved engine versions (PEP 440 specifiers; a bare version means exact `==`). Entries whose version gates don't match are **skipped cleanly and recorded in the audit trail** — never an error.
- `targets` scopes an entry to `unit:<name>` / `provider:<name>` / `engine:<type>` owners. An entry without `targets` applies to the owner that declared it.
- Entries apply in declaration order (providers first, then units); later applicable entries win, merged recursively.
- Deployment keys (`type`, `url`, `docker_image`) are protected and can never be overridden.
- Every key is validated against the engine's allow-list (below), so typos and unknown keys fail fast at `pf validate` / before the run — never silently ignored.

`engine_version` is canonical; `version` is accepted as an alias. Declaring both with different values is an error. An unsatisfied pin fails the run before any unit executes. Docker-backed engines (OpenMC, FESTIM) report their version from the worker's `/health` endpoint; Python-backed engines (CoolProp, IDAES) resolve the installed distribution via `importlib.metadata`.

Example — pin IDAES to `>=2.0` and override its thermo package:

```json
"providers": {
  "idaes": {
    "type": "idaes",
    "engine_version": ">=2.0",
    "idaes_overrides": [
      { "values": { "package": "ideal_pure_thermo" }, "versions": [">=2.0"] }
    ]
  }
}
```

### What each engine allows

| Engine | Provider-scope keys | Unit-scope keys | Merged into |
|---|---|---|---|
| **FESTIM** | `output_dir` | Any `FestimModel` field: numerics (`atol`, `rtol`, `max_iterations`, `stepsize`, `convergence_criterion`, `final_time`, `element_degree`) and physics/geometry fields (`mesh`, `subdomains`, `species`, `implicit_species`, `reactions`, `sources`, `initial_conditions`, `boundary_conditions`, `temperature`, `exports`) | `solver_config`, re-validated against `FestimModel` |
| **OpenMC** | `output_dir`, `cross_sections` | Any `OpenMCSetting` field: `batches`, `inactive`, `particles`, `run_mode`, `source`, `resolution` (`quick`/`standard`/`high`), `temperature`, `cutoff`, `event_based`, `keff_trigger`, `entropy_mesh`, … | `solver_config`, re-validated against `OpenMCSetting` |
| **IDAES** | `package` | Hydraulic unit keys: `delta_p`, `efficiency`, `pump_curve`, `Cv`, `valve_opening`, `valve_function`, `pressure_ratio`, `diameter`, `length`, `viscosity`, `design_flowrate`, `outlet_pressure` | top-level unit block |
| **CoolProp** | *none — any key fails fast* | Same hydraulic keys as IDAES | top-level unit block |

Two merge-target patterns exist: SolverUnit engines (FESTIM, OpenMC) deep-merge unit overrides into `solver_config` and re-validate the merged result against the engine's Pydantic model; hydraulic engines (IDAES, CoolProp) merge into the top-level unit-block keys, because Pump/Valve/Pipes store their configuration there.

The FESTIM unit allow-list deliberately covers the whole `FestimModel`, so the three-layer ownership split is a **convention, not an enforced boundary**: physics fields are technically overridable, but in practice the escape hatch is reserved for numerical tuning (tolerances, time-stepping, solver controls) while physics changes belong in `solver_config`, owned by the domain engineer. Whatever an override touches is recorded in the run manifest.

### Example — sparse deltas on the tungsten TDS flowsheet

`flowsheets/festim/tds_tungsten.json` pins the provider and adds a sparse, version-gated escape hatch on the solver unit (`solver_config` elided):

```json
"providers": {
  "festim": { "type": "festim", "engine_version": ">=2.0" }
},
"units": {
  "tds_solver": {
    "festim_overrides": [
      {
        "versions": [">=2.0,<2.1"],
        "values": {
          "atol": 1e-12, "rtol": 1e-12, "max_iterations": 50,
          "stepsize": { "initial_value": 0.25, "growth_factor": 1.05 }
        }
      },
      { "versions": [">=3.0"], "values": { "convergence_criterion": "incremental" } }
    ],
    "solver_config": { "...": "experiment intent: mesh, species, traps, sources, BCs, temperature ramp" }
  }
}
```

On a FESTIM 2.0 runtime the `>=2.0,<2.1` block applies and the `>=3.0` block is skipped and logged.

### Provenance: why no defaults block is needed

Because defaults don't live in the input JSON, the run manifest in `.pfarchive` is the single explicit source of truth. Every run records:

- `pinned_version` / `resolved_version` per provider and unit,
- the applied-overrides audit trail — which entries applied, which were version-skipped, and why,
- `effective_settings` — read straight back from the post-override engine model (FESTIM publishes the exact mesh node counts, time-stepping controls, and tolerances that actually ran).

The physicist gets a clean input file, the numerical specialist gets an escape hatch, and the reviewer gets explicit provenance — numerical choices subtly move sensitive end-of-transient values, and the manifest explains why.

For the full override contract and provider-authoring details, see the [Provider Authoring Guide](provider-template.md).

## Parameter sweeps without extra files

Both sweep benchmarks follow a reusable pattern for any flowsheet:

1. Parse the shipped flowsheet JSON once into a base dict.
2. Per sweep point: `copy.deepcopy` the base, mutate the intent (streams/units/materials) and/or attach an override block, and point `PROCESSFORGE_OUTPUT_DIR` at a fresh per-point directory.
3. Call `run_flowsheet(config, no_plot=True)` — the run is fully isolated: distinct `run_id`, own archive/manifest, own provenance.
4. Read back the point's manifest (`result.manifest_path`) and observables and assert on the effective configuration, versions, audit trail, and physics.

No per-point flowsheet files are ever written; the shipped `flowsheets/` directory is unchanged.

## Worked example

`flowsheets/closed-loop-chain-overrides.json` is the closed-loop recycle demo run through IDAES with a version-scoped provider override:

```json
"providers": {
  "idaes": {
    "type": "idaes",
    "engine_version": ">=2.0",
    "overrides": [
      {
        "values": { "package": "ideal_pure_thermo" },
        "versions": [">=2.0"],
        "targets": ["provider:idaes"]
      }
    ]
  },
  "coolprop": { "type": "coolprop" }
}
```

CoolProp is declared as well because it supplies stream thermo properties; units still select IDAES explicitly for their hydraulic calculations.

It validates with `pf validate` without contacting any provider runtime. Executing it requires `pip install "processforge[idaes]"` (IDAES is a local, Python-backed engine — no container is needed).