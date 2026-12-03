# CAE — Claims, Arguments, Evidence

CAE is Processforge's assurance-case layer: you attach requirements, claims, arguments, and evidence to a flowsheet, and evidence values are pulled automatically from a run's results.

**Status:** under active development. The case-file structure and CLI flags may change as CAE matures.

## How it fits

A CAE case lives outside the flowsheet schema and is linked to flowsheets through `cae/index.yaml`:

- `cae/index.yaml` — maps each flowsheet path to one or more case IDs
- `cae/cases/<case>.ca.yaml` — the case file itself (requirements → claims → arguments → evidence)

Each piece of evidence references a stream result, e.g. "product stream pressure at end of run" (`type: stream`, `extract: final`) or "maximum temperature after pump" (`extract: max`).

Shipped examples live under `cae/cases/` (for instance `hydraulic-cae.ca.yaml`).

## Get the CAE files

CAE cases ship in the Processforge repository under `cae/`. To follow the
[quickstart](quickstart.md) and use `--cae` outside that repo, download the
index and the case file for the flowsheet you ran into a local `cae/`
directory.

For the hydraulic-chain example:

```bash
mkdir -p cae/cases
curl -o cae/index.yaml \
  https://raw.githubusercontent.com/urjanova/processforge/master/cae/index.yaml
curl -o cae/cases/hydraulic-cae.ca.yaml \
  https://raw.githubusercontent.com/urjanova/processforge/master/cae/cases/hydraulic-cae.ca.yaml
```

Your working directory should now look like:

```
./flowsheets/
    hydraulic-chain.json
./cae/
    index.yaml
    cases/
        hydraulic-cae.ca.yaml
```

`pf` finds the CAE repository automatically by walking up from the flowsheet's
directory looking for a `cae/index.yaml`, so once the files are in place no
extra flag is needed:

```bash
pf runs flowsheets/hydraulic-chain.json latest --cae
```

If your CAE files live somewhere else, point at them with `--cae-dir` or the
`PROCESSFORGE_CAE_DIR` environment variable:

```bash
pf runs flowsheets/hydraulic-chain.json latest --cae --cae-dir /path/to/cae
# or
export PROCESSFORGE_CAE_DIR=/path/to/cae
pf runs flowsheets/hydraulic-chain.json latest --cae
```

> The `index.yaml` lists a case for each shipped flowsheet. You only need the
> case file for the flowsheet you're running — for other examples see
> [`cae/cases/`](https://github.com/urjanova/processforge/tree/master/cae/cases),
> e.g.
> [`hydraulic-cae.ca.yaml`](https://github.com/urjanova/processforge/blob/master/cae/cases/hydraulic-cae.ca.yaml).
> To get every case at once, clone the repo: `git clone https://github.com/urjanova/processforge`.

## Render a CAE report

Inspect a run and generate its assurance report:

```bash
pf runs flowsheets/hydraulic-chain.json latest --cae
```

![CAE report output — paste your screenshot here](./images/cae/cae-output.png)

Limit to one jurisdiction:

```bash
pf runs flowsheets/hydraulic-chain.json latest --cae --jurisdiction UK-GDA
```

Point at a different CAE repository:

```bash
pf runs flowsheets/hydraulic-chain.json latest --cae --cae-dir ./cae
```


## Where to go next

- Read `cae/index.yaml` and the example YAML under `cae/cases/` in the repo
- See [pf runs](commands.md#pf-runs) for the full CLI flags