# Commands Reference

Every `pf` command explained in plain language. Run `pf --help` at any time for a concise listing.

## `pf init`

**What it does:** initialises a `.processforge/` project directory and provider environment for a flowsheet. For containerized providers (OpenMC, FESTIM) addressed at `localhost`, it writes a `docker-compose.yml` and pulls the images — it never starts containers itself.

```bash
pf init flowsheets/hydraulic-chain.json
```

**Key behaviour:**
- Creates `.processforge/` and `outputs/` directories.
- Generates `docker-compose.yml` per flowsheet under `.processforge/<flowsheet-hash>/`.
- Runs `docker compose pull` to fetch provider images.
- Safe to re-run; warns if an environment already exists.

## `pf validate`

**What it does:** checks providers and environment are ready for a flowsheet, without running a solver.

```bash
pf validate flowsheets/hydraulic-chain.json
```

Good for catching static configuration errors (bad JSON, unknown materials, unsatisfied version pins) before contacting any provider.

## `pf plan`

**What it does:** validates the flowsheet, runs DOF analysis, structural diff, container health checks, and generates a Mermaid diagram — no solver run.

```bash
pf plan flowsheets/hydraulic-chain.json [--no-diagram] [--output-dir diagrams/]
```

Use this to preview changes safely before solving.

## `pf apply`

**What it does:** loads the last snapshot as a warm start, runs the solver, and saves a new snapshot on success. For steady-state EO flowsheets.

```bash
pf apply flowsheets/hydraulic-chain.json
```

Writes a unified archive under `outputs/<base>.pfarchive/` (snapshots, run manifest, stream timeseries, artifacts, index).

## `pf run`

**What it does:** runs a process simulation using the dynamic engine. Required for dynamic flowsheets containing Tank units; `pf apply` is steady-state only.

```bash
pf run flowsheets/closed-loop-chain.json [--export-images]
```

## `pf runs`

**What it does:** lists runs for a flowsheet, or inspects one run's Zarr result summary in the terminal.

```bash
# List all runs for a flowsheet
pf runs flowsheets/hydraulic-chain.json

# Show the most recent run's solved stream table
pf runs flowsheets/hydraulic-chain.json latest

# Inspect a specific run
pf runs flowsheets/hydraulic-chain.json <run_id>

# Include a CAE assurance report
pf runs flowsheets/hydraulic-chain.json latest --cae [--jurisdiction UK-GDA]
```

Pass `--schema` for the full stream/variable schema. `--cae` requires a run id (use `latest` for the most recent run).

## `pf diagram`

**What it does:** generates a flowsheet diagram.

```bash
pf diagram flowsheets/hydraulic-chain.json [--format svg] [--output-dir diagrams/]
```

## `pf export-modelica`

**What it does:** transpiles a flowsheet to Modelica `.mo` and compiles it via OMPython.

```bash
pf export-modelica flowsheets/hydraulic-chain.json [--output-dir modelica/] [--no-compile]
```

## `pf export-fmu`

**What it does:** exports a flowsheet as an FMI 2.0 co-simulation FMU.

```bash
pf export-fmu flowsheets/hydraulic-chain.json [--output-dir outputs/] [--backend scipy]
```

## Global options

| Flag | Meaning |
|------|---------|
| `--debug` | Enables detailed debug tracebacks |

## Environment variables

| Variable | Purpose |
|----------|---------|
| `PROCESSFORGE_OUTPUT_DIR` | Override the `outputs/` directory (useful for parameter sweeps) |
| `OPENMC_DATA_ROOT` | Mount point OpenMC containers use for cross-section data |
| `S3_BUCKET`, `S3_PREFIX`, `S3_ACCESS_KEY`, `S3_SECRET_KEY`, `S3_ENDPOINT_URL`, `S3_REGION_NAME` | S3 credentials for provider artifacts and pfarchive uploads |

## Typical workflow

```bash
pf init flowsheets/hydraulic-chain.json
pf plan flowsheets/hydraulic-chain.json
pf apply flowsheets/hydraulic-chain.json
pf runs flowsheets/hydraulic-chain.json latest
pf diagram flowsheets/hydraulic-chain.json
```

More detail on each step in the [10-Minute Start](quickstart.md).