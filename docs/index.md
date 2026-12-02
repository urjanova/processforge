# Processforge

[Processforge](https://urjanova.github.io/processforge/) is an open-source Python framework for process-based modeling and simulation of chemical engineering systems.

It couples hydraulic, thermal, and reactor workflows — define a flowsheet as JSON, then `pf plan` → `pf apply` → inspect the results.

## Get started

- [10-Minute Start](quickstart.md) — install, solve a flowsheet, and see results
- [Commands Reference](commands.md) — every `pf` command explained

## Guides

- [Usage Guide](usage.md) — plan/apply workflow, outputs, and Python API
- [Flowsheets](flowsheets.md) — flowsheet JSON format, materials, units, and recycle rules
- [Units](units.md) — every unit type and its properties
- [CAE](cae.md) — Claims, Arguments, and Evidence assurance cases (in development)

## Providers

- [Running Providers](provider-docker-images.md) — Docker-based OpenMC/FESTIM setups
- [Provider Run Errors](provider-errors.md) — engine failure categories and fixes
- [Provider Authoring Guide](provider-template.md) — adding a new calculation-engine provider