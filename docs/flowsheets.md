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

A flowsheet describes **simulation intent** with `metadata`, `materials`, `material_mixes`, `streams`, `units`, and `simulation`. Engine-specific settings must not be smuggled into those sections. Instead, declare them inline on the provider or unit that owns them:

| Key | Where | Purpose |
|-----|-------|---------|
| `engine_version` (alias `version`) | provider or unit | PEP 440 pin the resolved engine must satisfy |
| `overrides` | provider or unit | Generic engine settings for that owner |
| `<engine>_overrides` | provider or unit | Engine-specific settings, e.g. `openmc_overrides`, `festim_overrides` |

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

`engine_version` is canonical; `version` is accepted as an alias. Declaring both with different values is an error. An unsatisfied pin fails the run before any unit executes.

Docker-backed engines (OpenMC, FESTIM) report their version from the worker's `/health` endpoint; Python-backed engines (CoolProp, IDAES) resolve the installed distribution via `importlib.metadata`.

Every run records engine versions, effective configuration, and an applied-overrides audit trail in the run manifest's `provenance`. For the full override contract (provider-scope vs unit-scope keys, merge targets, version-gated entries) and worked sweep benchmarks, see the [Provider Authoring Guide](provider-template.md).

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