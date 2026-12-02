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
    "backend": "scipy"
  }
}
```

The optional `backend` key selects the EO solver backend: `"scipy"`, `"pyomo"`, or `"casadi"`. Defaults to `"scipy"`.

## Materials and composition

Stream composition can be defined in two ways:

**Explicit `z` dict** — list component mole fractions directly on the stream:

```json
"feed": { "T": 298.15, "P": 101325, "flowrate": 1.0, "z": { "Water": 0.8, "Toluene": 0.2 } }
```

**`material_mix` reference** — define a reusable mix in the top-level `material_mixes` section and reference it by `id`.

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

Recycle streams require no special configuration. Any stream produced as the `out` of one unit can be used as the `in` of any other unit — including upstream units.

```json
"units": {
  "tank_1": { "type": "Tank", "in": ["feed", "recycle"], "out": "after_tank", ... },
  "pipe_1": { "in": "after_tank", "out": "recycle", ... }
}
```

## Engine version pins and inline overrides

A flowsheet describes **simulation intent** with `metadata`, `materials`,
`material_mixes`, `streams`, `units`, and `simulation`. Engine-specific
settings must not be smuggled into those sections. Instead, declare them
inline on the provider or unit that owns them:

| Key | Where | Purpose |
|-----|-------|---------|
| `engine_version` (alias `version`) | provider or unit | PEP 440 pin the resolved engine must satisfy |
| `overrides` | provider or unit | Generic engine settings for that owner |
| `<engine>_overrides` | provider or unit | Engine-specific settings, e.g. `openmc_overrides`, `festim_overrides` |

There are no external override files. `engine_version` is canonical; `version`
is accepted as an alias. Declaring both with different values is an error.

### Version pins

```json
"providers": {
  "openmc": { "type": "openmc", "engine_version": ">=0.15,<1.0" }
},
"units": {
  "core": { "type": "SolverUnit", "provider": "openmc", "version": "0.15.3", ... }
}
```

A bare version such as `"0.15.3"` means an exact match. Operator strings
(`>=`, `<`, `~=`, `!=`, …) form ranges; comma-separated constraints are AND-ed.
Versions are resolved before the simulation starts:

* Docker-backed engines (OpenMC, FESTIM) report their version from the worker's
  `/health` endpoint. The configured `url` is used for that probe, and the
  result is cached so the worker is contacted only once per run.
* Python-backed engines (CoolProp, IDAES) use the installed distribution
  version via `importlib.metadata` (with a module `__version__` fallback).

An unsatisfied pin fails the run before any unit executes.

### Override blocks

An override block is either a **flat map** (one unscoped entry) or a **list of
scoped entries**:

```json
"providers": {
  "openmc": {
    "type": "openmc",
    "overrides": { "output_dir": "outputs/openmc-alt" }
  }
},
"units": {
  "core": {
    "type": "SolverUnit",
    "provider": "openmc",
    "sim_type": "eigenvalue_reactor",
    "solver_config": { "batches": 20 },
    "openmc_overrides": [
      {
        "values": { "batches": 100 },
        "versions": [">=0.15,<1.0"],
        "targets": ["unit:core", "engine:openmc"]
      },
      {
        "values": { "batches": 200 },
        "versions": [">=0.16"]
      }
    ]
  }
}
```

Each scoped entry understands:

* `values` — a non-empty map of engine settings to merge (required).
* `versions` — PEP 440 specifier strings; the entry applies when the resolved
  engine version matches **at least one** of them.
* `targets` — `unit:<name>`, `provider:<name>`, `engine:<type>`, or a bare name;
  the entry applies when at least one matches the owner.

Scopes are disjoint:

* **Provider scope** (a block on a provider) patches the *provider
  configuration* (`output_dir`, `cross_sections`, `package`, …). Its targets
  may only name providers (or an engine).
* **Unit scope** (a block on a unit) deep-merges into the targeted unit's
  `solver_config` for `SolverUnit` engines (OpenMC, FESTIM), or into the
  *top-level unit-block keys* for hydraulic-unit engines (CoolProp, IDAES),
  because Pump/Valve/Pipes/Strainer units store their configuration as
  top-level keys rather than under `solver_config`. Each provider declares
  its merge target explicitly in its override contract; its targets may only
  name units (or an engine).

Deployment keys (`type`, `url`, `docker_image`) can never be overridden. An
entry without `targets` applies only to the owner that declared it. Within a
scope, entries are applied in declaration order (providers first, then units;
each block top-to-bottom) and later applicable entries win via recursive deep
merge. `overrides` and `<engine>_overrides` cannot both appear on one owner,
and an `<engine>_overrides` alias must match the owner's engine.

Allowed keys are owned by the provider, not the framework:

| Engine | Provider-scope keys | Unit-scope keys | Unit merge target |
|--------|---------------------|-----------------|-------------------|
| OpenMC | `output_dir`, `cross_sections` | `OpenMCSetting` fields | `solver_config` |
| FESTIM | `output_dir` | `FestimModel` fields | `solver_config` |
| IDAES | `package` | `delta_p`, `efficiency`, `pump_curve`, `Cv`, `valve_opening`, `valve_function`, `pressure_ratio`, `diameter`, `length`, `viscosity`, `design_flowrate`, `outlet_pressure` | top-level unit block |
| CoolProp | *(none — any key fails fast)* | same hydraulic key set as IDAES | top-level unit block |

An engine that declares no override contract at all (Cantera, Modelica)
rejects every override block with "does not support inline overrides".

Unknown keys, deployment keys, unknown or incompatible targets, malformed
blocks, conflicting aliases, invalid specifiers, and unsatisfied version pins
all fail **before** simulation starts. `pf validate` reports the static subset
of these without contacting any provider runtime; `pf run` / `pf apply` perform
the full resolution.

#### Mixed CoolProp / IDAES example

`flowsheets/idaes/hydraulic-chain-mixed-overrides.json` is the reference
example for Python-backed engines: `pump_1` delegates to IDAES (with a
per-unit `idaes_overrides` `delta_p` patch), `pump_2` and the remaining units
default to CoolProp (with a version-scoped `coolprop_overrides` `efficiency`
patch), and both providers carry explicit `engine_version` pins resolved via
`importlib.metadata` (`CoolProp` / `idaes-pse` distributions). The run
manifest records `pinned_version` / `resolved_version` for every provider and
unit, the merged effective configuration, and the applied-override audit
trail — see
`tests/test_coolprop_idaes_overrides.py`.

### Provenance

Every successful run records, in the manifest `provenance` and the Zarr
`run_info` group — for **every provider used in the run**, Docker-backed
(OpenMC, FESTIM) and Python-backed (CoolProp, IDAES) alike:

* `engine_versions.providers.<name>` and `engine_versions.units.<name>` with
  `engine`, `pinned_version`, and `resolved_version`.  Docker engines report
  their version from the worker's `/health` endpoint; Python engines resolve
  the installed distribution (`CoolProp`, `idaes-pse`) via `importlib.metadata`
  with a module-attribute fallback;
* `effective_config` — the simulation intent with applied overrides and
  normalized pins (override control blocks stripped).  For Python-backed
  hydraulic engines this is where the merged unit-block keys (e.g. an
  `idaes_overrides`-patched `delta_p`) are visible;
* `effective_settings` — per-unit, engine-owned summaries of the resolved
  mesh/time-stepping/solver settings actually used by the run. For FESTIM units
  this records the effective mesh (vertex count, bounds, spacing, segments),
  time-stepping (transient flag, final time, stepsize controls), and solver
  tolerances (`atol`, `rtol`, `max_iterations`, `element_degree`,
  `convergence_criterion`) *after* `festim_overrides` were applied — the same
  summary is also attached to the unit's `provenance.solver_settings` in the
  manifest, while pinned/resolved versions are recorded in `engine_versions`
  (and echoed in `diagnostics.festim`).
  including its source block, target/version scopes, and values;
* `applied_overrides` — the audit trail of every override entry that fired,
  with its `scope`, `owner`, `source` block, `values`, `versions` and
  `targets`.  An empty list means the run used pure declared intent.

Failed FESTIM runs record the same metadata so the settings an attempt used
are visible in forensics.

Warm starts also compare `engine_versions` against the checkpoint so an engine
upgrade is reported as drift rather than silently reused.

#### Parameter sweeps without extra files

Both sweep benchmarks (FESTIM TDS above, mixed CoolProp/IDAES below) follow
the same pattern — reusable for any flowsheet:

1. Parse the shipped flowsheet JSON once into a base dict.
2. Per sweep point: `copy.deepcopy` the base, mutate the intent
   (streams/units/materials) and/or attach an override block, and point
   `PROCESSFORGE_OUTPUT_DIR` at a fresh per-point directory.
3. Call `run_flowsheet(config, no_plot=True)` — the run is fully isolated:
   distinct `run_id`, own archive/manifest, own provenance.
4. Read back the point's manifest (`result.manifest_path`) and observables
   (`summarize_zarr_store`) and assert on the effective configuration,
   versions, audit trail, and physics.

No per-point flowsheet files are ever written; the shipped `flowsheets/`
directory is unchanged (the sweep tests assert this explicitly).

### TDS intent-vs-overrides sweep benchmark

The tungsten TDS example (`flowsheets/festim/tds_tungsten.json`) is the
reference benchmark for the **experiment intent / `festim_overrides`
separation**. The test suite
(`tests/test_festim_provider.py::test_tds_parameter_sweep_intent_and_overrides_sensitivity`)
mutates the flowsheet *in memory* across a parameter sweep — no per-point
flowsheet files are written — and varies both:

* **experiment intent** — physical parameters such as the trap density
  (`implicit_species[*].n`) and detrapping energy (`reactions[*].E_p`);
* **`festim_overrides`** — numerical parameters such as mesh resolution,
  time-step controls, and solver tolerances, including a version-gated block
  (`versions: [">=3.0"]`) that must be skipped on a `2.0.0` runtime.

Each sweep point runs end-to-end and asserts that:

* the **built** FESTIM model carried the effective intent and numerical
  settings (captured from the constructed `HydrogenTransportProblem`);
* the manifest records isolated metadata: pinned/resolved FESTIM versions,
  `applied_overrides`, and the explicit `effective_settings` mesh/solver/
  time-stepping summary;
* outputs stay under that point's output directory and no run metadata leaks
  between points.

To make the *behavioural* separation testable without a real FESTIM solve, the
fake backend emits a deterministic **surrogate TDS observable** (test-only, not
a physical desorption model):

```
peak_flux = trap_density × 1/(1 + mean_E_p) × num_vertices/(num_vertices + 700)
```

The sweep asserts the peak rises with trap density and mesh refinement, falls
with detrapping energy, and is **unchanged** by solver-/stepsize-only
overrides — demonstrating that intent, overrides, and numerical settings are
recorded and applied independently.

### Mixed CoolProp / IDAES parameter-sweep benchmark

`flowsheets/idaes/hydraulic-chain-mixed-overrides.json` carries the same
benchmark pattern to the **Python-backed engines**: `pump_1` delegates to
IDAES while `pump_2` and the remaining hydraulic units default to CoolProp.
The test suite
(`tests/test_coolprop_idaes_overrides.py::test_mixed_hydraulic_parameter_sweep_intent_and_overrides`)
mutates the flowsheet *in memory* across seven sweep points — no per-point
flowsheet files are written — varying both:

* **experiment intent** — feed temperature, `Water_Toluene_Mix` component
  fractions, and a pump `delta_p` declared directly on the unit block;
* **inline overrides** — the same `delta_p` expressed as a version-scoped
  `idaes_overrides` patch on `pump_1`, an efficiency patch via
  `coolprop_overrides` on `pump_2`, and a version-gated block
  (`versions: [">=99.0"]`) that must be skipped on the resolved runtime.

Each sweep point runs end-to-end (`run_flowsheet`) and asserts:

* the persisted stream observables (read from the run's Zarr store, the same
  path `pf runs` uses) match the declared physics: outlet pressure tracks the
  effective `delta_p`, a hot feed raises downstream temperatures, richer
  Water fractions propagate into the stream record, and lower pump
  efficiency raises the outlet temperature (`dT ∝ (1−η)/η`);
* the manifest records isolated metadata: `pinned_version` / `resolved_version`
  for **both** providers (`coolprop` via the `CoolProp` distribution, `idaes`
  via `idaes-pse`), the merged `effective_config`, and the
  `applied_overrides` audit trail;
* outputs stay under that point's output directory and no run metadata leaks
  between points (distinct `run_id`s; the shipped `flowsheets/` directory is
  byte-identical before and after).

Two structural assertions pin the *separation* itself:

* the **intent-only** point (`pump_1.delta_p = 300000` on the unit block) and
  the **override-only** point (`idaes_overrides` patching the same value)
  produce identical observables *and* an identical `flowsheet_hash` — the
  effective configuration is byte-identical, so intent and overrides are
  interchangeable declarations of the same effective run;
* the **version-gated skip** point is observationally identical to the
  baseline and shares its `flowsheet_hash`, proving the gate fired.

To run the sweep yourself without writing any files, deep-copy the parsed
flowsheet dict per point, apply the mutation, and call `run_flowsheet` with a
fresh `PROCESSFORGE_OUTPUT_DIR` — exactly what the test does.

### Worked example

`flowsheets/closed-loop-chain-overrides.json` is the closed-loop recycle demo
run through IDAES with a version-scoped provider override:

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

CoolProp is declared as well because it supplies stream thermo properties;
units still select IDAES explicitly for their hydraulic calculations.

It validates with `pf validate` without contacting any provider runtime.
Executing it requires `pip install "processforge[idaes]"` (IDAES is a local,
Python-backed engine — no container is needed).
