# Processforge

![processforge-logo](images/processforge-logo.svg)

A lightweight, open-source Python framework for high-fidelity process simulation — coupling hydraulic, thermal, and reactor workflows into a single, reproducible digital process twin.

## What can you do?

Turn deep process knowledge into confident decisions across your plant's lifecycle.

- **Model complex processes as flowsheets** — define materials, units, and recycle rules as declarative JSON; no solver glue to maintain.
- **Validate before you solve** — `pf plan` checks schema, degrees of freedom, and units, so issues surface before compute time.
- **Solve, warm-start, and persist** — `pf apply` converges steady-state models, reuses the last snapshot, and writes a unified, inspectable `pfarchive` of every run.
- **Run dynamic regimes** — `pf run` handles transient `Tank`-based flowsheets for start-up, shut-down, and upset scenarios.
- **Couple external engines** — orchestrate OpenMC, FESTIM, and other providers through Docker without bespoke integrations.
- **Generate evidence, not just numbers** — every run ships structured provenance (engine versions, flowsheet hash, applied overrides) for audit and continuous oversight.
- **Drive it from the CLI or Python** — `pf` for operators, `run_flowsheet` / `apply_flowsheet` for apps and services.

## Who is it for?

Process and nuclear engineers, safety and licensing teams, and simulation tooling builders working in **new energy sectors — nuclear, hydrogen, and advanced process engineering** — who need a declarative, reproducible way to couple hydraulic, thermal, and reactor models and produce **regulatory-grade documentation and continuous oversight evidence** from the same models that drive design and operations.

## Get started

See the 10-minute start: <https://urjanova.github.io/processforge/quickstart/>

## Documentation

- [Commands reference](https://urjanova.github.io/processforge/commands/)
- [Usage guide](https://urjanova.github.io/processforge/usage/) — workflow, outputs, Python API
- [Flowsheets](https://urjanova.github.io/processforge/flowsheets/) — the JSON format
- [Units](https://urjanova.github.io/processforge/units/)
- [Providers](https://urjanova.github.io/processforge/provider-docker-images/)

## License

BSD 3-Clause License
