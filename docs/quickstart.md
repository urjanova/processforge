# 10-Minute Start

New to Processforge? This guide walks you from install to solved results in ten minutes.

## 1. Install Processforge

Processforge provides the `pf` command-line tool. Install it with [uv](https://docs.astral.sh/uv/):

```bash
uv tool install processforge
```

CoolProp-backed units need the extra dependency:

```bash
uv tool install "processforge[coolprop]"
```

## 2. Get an example flowsheet

Download a flowsheet into a `flowsheets/` directory — the path all other docs use:

```bash
mkdir -p flowsheets
curl -o flowsheets/hydraulic-chain.json \
  https://raw.githubusercontent.com/urjanova/processforge/master/flowsheets/hydraulic-chain.json
```

This is a simple hydraulic chain — feed → pump → valve → product — that runs with no Docker or external services required.

## 3. Initialise the project (`pf init`)

`pf init` creates the `.processforge/` and `outputs/` directories and sets up any provider environment the flowsheet needs — for containerized providers (OpenMC, FESTIM) it writes a `docker-compose.yml` and pulls the images, but doesn't start them, it will give you instructions and a command to run it:

```bash
pf init flowsheets/hydraulic-chain.json
```

![Plan output preview](./images/quickstart/pf-init.png)

The hydraulic chain has no Docker providers, so this just creates the project directories. It's safe to re-run.

## 4. Preview safely (`pf plan`)

`pf plan` validates the flowsheet (schema, degrees of freedom, units) and generates a diagram — it does **not** run the solver:

```bash
pf plan flowsheets/hydraulic-chain.json
```

![Plan output preview](./images/quickstart/pf-plan.png)

If anything is wrong, `pf plan` reports it before you spend time solving.

## 5. Solve the flowsheet (`pf apply`)

`pf apply` runs the solver, warm-starts from any previous converged state, and saves a snapshot on success:

```bash
pf apply flowsheets/hydraulic-chain.json
```

![Apply output preview](./images/quickstart/pf-apply.png)

Results are written to a single archive under `outputs/`.

## 6. See the results (`pf runs`)

List every run for the flowsheet:

```bash
pf runs flowsheets/hydraulic-chain.json
```

![pf runs results table — paste your screenshot here](./images/quickstart/pf-runs.png)
Then show the most recent run's solved stream table (T, P, flowrate per stream):

```bash
pf runs flowsheets/hydraulic-chain.json latest
```

![pf runs results table — paste your screenshot here](./images/quickstart/pf-run-latest.png)

Want more detail? Add `--schema` for the full stream/variable schema, or `--cae` for a Claims/Arguments/Evidence assurance report (see [CAE](cae.md)).

## 7. Visualize (`pf diagram`)

Generate a Mermaid diagram of the flowsheet:

```bash
pf diagram flowsheets/hydraulic-chain.json
```

![Flowsheet diagram — paste your screenshot here](./images/quickstart/pf-diagram.png)

## Where to go next

- [Commands reference](commands.md) — every `pf` command explained
- [Usage guide](usage.md) — plan/apply workflow, outputs, and Python API
- [Flowsheets](flowsheets.md) — the flowsheet JSON format
- [Units](units.md) — every unit type and its properties
- [Providers](provider-docker-images.md) — Docker-based OpenMC/FESTIM providers