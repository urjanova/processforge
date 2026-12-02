# Usage Guide

## Plan / Apply Workflow

1. `pf init` — creates `.processforge/` and `outputs/`.
2. `pf plan` — validates schema, DOF, units, structural diff, and health-checks any Docker-containerized providers; no solver run.
3. `pf apply` — loads the last snapshot as warm start, runs the solver, and saves a new snapshot on success.

For dynamic flowsheets containing Tank units, use `pf run` instead (steady-state `pf apply` does not support dynamic mode).

```bash
pf init flowsheets/hydraulic-chain.json
pf plan flowsheets/hydraulic-chain.json
pf apply flowsheets/hydraulic-chain.json
```

Use `pf plan` to validate the flowsheet and preview changes without running the solver. Use `pf apply` to solve, warm-start from the last converged state, and save a new snapshot.

## CLI Quick Start

```bash
pf init [--path PATH]
pf plan flowsheets/hydraulic-chain.json [--no-diagram] [--output-dir diagrams/]
pf apply flowsheets/hydraulic-chain.json
pf run flowsheets/closed-loop-chain.json [--export-images]
pf diagram flowsheets/hydraulic-chain.json [--format svg] [--output-dir diagrams/]
pf export-modelica flowsheets/hydraulic-chain.json [--output-dir modelica/] [--no-compile]
pf export-fmu flowsheets/hydraulic-chain.json [--output-dir outputs/] [--backend scipy]
```

See [Commands Reference](commands.md) for every command in detail.

## Outputs

`pf apply` or `pf run` writes a single unified archive under `outputs/`:

- `outputs/<base>.pfarchive/` — the unified store for a flowsheet's solved state and outputs:
  - `snapshots/` — Zarr store of converged state vectors (one group per successful `pf apply`), each with `x`/`x_delta` arrays and config/var-name/metadata attributes, plus a `latest` pointer.
  - `runs/<run_id>.json` — the run manifest: every stream and unit engine output and run provenance (backend, version, flowsheet hash).
  - `outputs/streams/<name>.json` — per-stream timeseries from the solve.
  - `artifacts.json` — content-addressed registry of all output artifacts (local + remote URIs).
  - `index.json` — `field_name → occurrences` index for fast cross-run lookups.
  - `latest_run` — plain-text pointer to the most recent run.
- `outputs/<base>_divergence.json` — written when both direct and homotopy solves fail (on `pf apply`).

Inspect results with `pf runs flowsheets/hydraulic-chain.json latest`.

## Version pins, inline overrides, and run metadata

Declare an `engine_version` pin on a provider or unit to require a specific engine version; the run fails **before** any unit executes when the pin is not satisfied:

```json
"providers": {
  "coolprop": { "type": "coolprop", "engine_version": ">=6.4" },
  "idaes":    { "type": "idaes",    "engine_version": ">=2.0" }
}
```

Docker engines (OpenMC, FESTIM) report their version from the worker's `/health` endpoint; Python engines (CoolProp, IDAES) resolve the installed distribution via `importlib.metadata` (`CoolProp`, `idaes-pse`).

Engine-specific settings belong in inline override blocks — never in the intent sections. `overrides` is generic; `<engine>_overrides` is scoped to one engine:

```json
"providers": {
  "idaes": {
    "type": "idaes",
    "idaes_overrides": [
      { "values": { "package": "ideal_pure_thermo" }, "versions": [">=2.0"] }
    ]
  }
},
"units": {
  "pump_1": {
    "type": "Pump", "provider": "idaes", "delta_p": 100000.0,
    "idaes_overrides": [
      { "values": { "delta_p": 200000.0 }, "versions": [">=2.0"] }
    ]
  }
}
```

Each run's manifest records, under `provenance`: pinned/resolved engine versions, effective configuration, applied overrides, and engine settings actually used.

```bash
# Inspect the run metadata of the latest run
python -c "import json,glob; p=sorted(glob.glob('outputs/*.pfarchive/runs/*.json'))[-1]; \
print(json.dumps(json.load(open(p))['provenance']['engine_versions'], indent=2))"
```

Parameter sweeps: deep-copy the parsed flowsheet per point, mutate it in memory, and point `PROCESSFORGE_OUTPUT_DIR` at a fresh directory — no per-point flowsheet files are written. See [docs/flowsheets.md](flowsheets.md#parameter-sweeps-without-extra-files).

## Python API

### Low-level API

```python
from processforge import EOFlowsheet, validate_flowsheet

config = validate_flowsheet("flowsheets/closed-loop-chain.json")
fs = EOFlowsheet(config, backend="scipy")
results = fs.run()
```

Optional backends:
- `"pyomo"` — requires `processforge[eo]`
- `"casadi"` — requires `processforge[eo-casadi]`

### High-level runner (recommended for web apps)

For applications that need the full `pf run` / `pf apply` lifecycle — validation, provider health checks, persistence, and S3 upload — use the runner wrapper:

```python
from processforge import run_flowsheet, apply_flowsheet

result = run_flowsheet("flowsheets/hydraulic-chain.json")
print(result.run_id, result.status, result.archive_path)
print(result.remote_uris)  # S3 URIs for provider artifacts + pfarchive

# Warm-start / homotopy fallback
result = apply_flowsheet("flowsheets/hydraulic-chain.json")
```

The runner returns typed `RunResult` / `ApplyResult` objects and raises typed exceptions (`FlowsheetValidationError`, `ProviderUnavailableError`, `ConvergenceError`, …) instead of calling `SystemExit`.

## Docker (Provider Images)

Individual providers such as FESTIM and OpenMC can be run via Docker images using the provider image contract. Processforge itself is not distributed as a Docker image.

See [Running Providers](provider-docker-images.md).