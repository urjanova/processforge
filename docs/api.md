# API Reference

## Overview

Processforge provides a Python framework for process simulation and modeling.

## Core Modules

- **`processforge`** — Main framework package
- **`processforge.providers`** — Provider implementations (OpenMC, FESTIM, CoolProp, etc.)
- **`processforge.units`** — Unit operation models
- **`processforge.engine_config`** — Configuration management

## Provider API

Provider classes should subclass `AbstractProvider` or `BaseSimulationProvider` and implement the required hooks. See the [Provider Authoring Guide](provider-template.md) for details.

## CLI Reference

- `pf init` — Initialize a flowsheet with provider configurations
- `pf run` — Run a simulation
- `pf validate` — Validate a flowsheet configuration
- `pf plan` — Generate a simulation plan

