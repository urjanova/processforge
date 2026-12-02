# CAE — Claims, Arguments, Evidence

CAE is Processforge's assurance-case layer: you attach requirements, claims, arguments, and evidence to a flowsheet, and evidence values are pulled automatically from a run's results.

**Status:** under active development. The case-file structure and CLI flags may change as CAE matures.

## How it fits

A CAE case lives outside the flowsheet schema and is linked to flowsheets through `cae/index.yaml`:

- `cae/index.yaml` — maps each flowsheet path to one or more case IDs
- `cae/cases/<case>.ca.yaml` — the case file itself (requirements → claims → arguments → evidence)

Each piece of evidence references a stream result, e.g. "product stream pressure at end of run" (`type: stream`, `extract: final`) or "maximum temperature after pump" (`extract: max`).

Shipped examples live under `cae/cases/` (for instance `hydraulic-cae.ca.yaml`).

## Render a CAE report

Inspect a run and generate its assurance report:

```bash
pf runs flowsheets/hydraulic-chain.json latest --cae
```

Limit to one jurisdiction:

```bash
pf runs flowsheets/hydraulic-chain.json latest --cae --jurisdiction UK-GDA
```

Point at a different CAE repository:

```bash
pf runs flowsheets/hydraulic-chain.json latest --cae --cae-dir ./cae
```

![CAE report output — paste your screenshot here](./images/cae-report.png)

## Where to go next

- Read `cae/index.yaml` and the example YAML under `cae/cases/` in the repo
- See [pf runs](commands.md#pf-runs) for the full CLI flags