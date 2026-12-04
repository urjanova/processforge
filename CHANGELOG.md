# Changelog

All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.7.10] - 2026-12-04

### Changed
- **Renamed `simulation.backend` → `simulation.solver`** (and `simulation.default_backend` → `simulation.default_solver`). The new name disambiguates the EO numerical solver from the top-level `providers` block, which selects thermophysical engines (CoolProp, IDAES, OpenMC, …) per unit and stream. The old keys are no longer accepted.
- **Renamed CLI flags `pf apply --backend` → `--solver` and `pf export-fmu --backend` → `--solver`.**
- `docs/flowsheets.md` documents `simulation.solver` and clarifies the `providers` vs. `simulation.solver` distinction.

## [0.7.9] - 2026-12-02

### Added
- **Tank gas-cushion pressure mode:** `pressure_mode: "gas_cushion"` models a closed ideal-gas headspace whose pressure follows the liquid inventory. Requires a positive `volume`.
- **Dynamic hydraulic boundary feedback:** `HydraulicNetwork.set_boundary_pressure()` applies a gas-cushion tank's evolving pressure as the next timestep's boundary.

### Changed
- **Pump curve consistency:** A configured `pump_curve` now drives outlet pressure, power, and temperature rise; `delta_p` is ignored (with a warning) when both are set.
- **Hydraulic solver tolerances:** `ftol`/`gtol` tightened to `min(tol, 1e-12)` so small dynamic boundary moves aren't accepted as converged.
- **Schema:** Tank `volume` now requires `exclusiveMinimum: 0` and documents `pressure_mode` (`fixed` | `gas_cushion`).

## [0.7.8] - 2026-12-02

### Added
- Tungsten TDS intent-vs-`festim_overrides` sweep benchmark: a test-only, in-memory parameter sweep over `flowsheets/festim/tds_tungsten.json` that varies physical intent (trap density, detrapping energy) alongside `festim_overrides` numerical parameters (mesh resolution, time-step controls, solver tolerances) and a version-gated block that must be skipped. Each point asserts the built FESTIM model, isolated manifest metadata (pinned/resolved versions, `effective_settings`), and relative TDS sensitivity via a documented deterministic surrogate observable (test-only, not a physical desorption model).
- CoolProp / IDAES inline override support on Python-backed engines: `CoolPropProvider` now declares an explicit `override_spec()` (no provider-scope keys — any key fails fast; unit-scope allow-list of hydraulic unit-block keys), and `IdaesProvider` extends its contract with the same unit-scope allow-list. Both declare `unit_merge_target="block"` because hydraulic units store their configuration as top-level unit-block keys rather than under `solver_config`; `prepare_engine_config` honours this so `units.pump_1.idaes_overrides` / `coolprop_overrides` patches actually reach the unit. Both providers also gain `_resolve_and_check_pin()` (defence-in-depth version-pin validation via `importlib.metadata`, matching FESTIM).
- Explicit engine/distribution mapping documentation: `CoolProp` / `idaes-pse` resolve through `importlib.metadata` with the documented module-attribute fallback; engines without a mapping resolve to `None` (never implicitly guessed).
- Mixed-provider reference flowsheet `flowsheets/idaes/hydraulic-chain-mixed-overrides.json`: `pump_1` delegates to IDAES with a per-unit `idaes_overrides` patch, `pump_2` defaults to CoolProp with a version-scoped `coolprop_overrides` patch, and both providers carry `engine_version` pins. Covered end-to-end by `tests/test_coolprop_idaes_overrides.py` (version discovery, pin pass/fail, override validation, block-target merging, and manifest provenance with pinned/resolved versions per provider and unit).
- Mixed CoolProp/IDAES in-memory parameter-sweep benchmark: seven sweep points over the mixed hydraulic chain varying experiment intent (feed temperature, `Water_Toluene_Mix` fractions, pump `delta_p`) alongside version-scoped `idaes_overrides`/`coolprop_overrides` patches and a version-gated skip. Each point asserts the persisted Zarr stream observables, isolated manifest metadata (pinned/resolved versions for both providers, effective configuration, applied-override audit trail), and cross-point isolation (distinct `run_id`s, byte-identical `flowsheets/` before/after). Intent-only and override-only points with the same effective values share a `flowsheet_hash` and identical physics — pinning that the separation is purely declarative.

## [0.7.7] - 2026-11-29

## Added
- Inline `engine_version` pins and `overrides` / `<engine>_overrides` blocks on providers/units (flat-map or scoped-list form).
- Engine version resolution for Docker (worker `/health`) and Python (`importlib.metadata`) providers.
- Pre-run validation: unknown keys, bad targets, unsatisfied pins fail fast.
- Run provenance records `pinned_version`, `resolved_version`, `effective_config`, and applied-override audit trail.
- Explicit `effective_settings` in run provenance: per-unit summaries of the resolved mesh, time-stepping, and solver tolerances actually used by the run (populated by the FESTIM provider from the post-`festim_overrides` model; also recorded on the unit's own `diagnostics.festim` and `provenance.solver_settings`).
- FESTIM provider validates unit-level `engine_version` pins against the runtime FESTIM version before building the problem (defence-in-depth alongside the runner-level check).

## Fixed
- Flat-map shorthand rejects reserved scoped-entry keys (`values`, `versions`, `targets`) with a clear "wrap in a list" hint.
- FESTIM provider no longer records meaningless OpenMC-style placeholders (`nuclear_data_version`, `keff`) in its run diagnostics.



## [0.7.8] - 2026-12-02

### Fixed
- Provider default fallback: when `providers` block declares `coolprop` but `default_provider` is not set, CoolProp is now used as the automatic default (fixes `ValueError: Unit 'None' omits 'provider'` at runtime).
- Provider validation warning: `pf plan` and `pf validate` now log a warning when `coolprop` is declared in `providers` without `default_provider`, guiding users on the fallback behavior.
- Updated provider documentation in `providers/__init__.py` to clearly describe the four fallback scenarios.

## [0.7.6] - 2026-11-25## [0.7.6] - 2026-11-25

### Fixed
- **Hydraulic solver noise:** `least_squares` no longer disables `xtol`/`gtol`, which made SciPy warn and keep iterating past an already-converged solution — triggering an internal divide-by-zero warning and thousands of extra evaluations per solve. Hydraulic solves now terminate on the scaled gradient.
- **Pump-curve fit noise:** suppressed the benign `Covariance of the parameters could not be estimated` warning from exactly-3-point pump-curve fits; it is now logged at debug level instead.

## [0.7.5] - 2026-11-24

### Added
- **Hydraulic network solver:** Solves pressures and flows together using `scipy.optimize.least_squares` when `simulation.hydraulics.enabled` is turned on — in both `dynamic` and `steady` modes.
- **Equipment models:** Added hydraulic math for valves, pipes (geometry or design-point fallback), pumps (head-flow curves), strainers (linear resistance), and tanks (flow set by the network rather than `outlet_flow`).
- **Terminal outlets:** Produced streams that nothing consumes (drains, products) are anchored at the unit's `outlet_pressure`, a declared stream pressure, or atmospheric pressure.
- **Junction units:** Units with multiple inlets (for example a mixing valve) merge their inlet streams into one zero-volume node with a shared pressure and a summed mass balance.
- **Errors and schema:** Added hydraulic error classes and updated the schema with the new hydraulic and fluid properties, including `outlet_pressure`. Non-convergence diagnostics now report the worst equation, solver status, and active valve/pump states.

### Fixed
- **Closed-loop pressures:** Fixed closed-loop water systems ignoring the `4.13 bar` pressure difference at `tank_2`.
- **Feed/boundary flows:** declared feed streams that feed a `Tank` keep their
  configured `flowrate` in hydraulic mode, while feeds that feed an element
  directly take the network-solved flow so the boundary mass balance closes.
- **`pf plan` DOF analysis is hydraulic-aware:** when
  `simulation.hydraulics.enabled` is true, valves are checked for `Cv` (not
  `pressure_ratio`), pumps accept `delta_p` or `pump_curve`, strainers use
  `delta_p` + `design_flowrate`, pipes use geometry or design-point specs, and
  tanks no longer require `outlet_flow`. Legacy flowsheets still require
  `pressure_ratio` when hydraulics is disabled. (`pf run` itself never required
  `pressure_ratio`; the warning came from `pf plan`.)

## [0.7.4] - 2026-11-18

### Changed
- Flowsheet validation refactored: provider-specific checks (OpenMC/FESTIM `sim_type`, `solver_config`, materials) moved behind a new `AbstractProvider.validate_unit_config()` hook, so adding a provider no longer requires changes to the validator.
- Checks now accumulate and report all errors in one run; the "flowsheet is valid" log only prints after every check passes; `validate_flowsheet_dict` no longer mutates the caller's dict (returns a resolved copy).
- `convergence_signal.provider` is validated against declared provider names instead of a hardcoded `"openmc"` literal; the JSON schema enum was relaxed accordingly.

### Fixed
- Provider class lookup for subpackage providers (`openmc`, `festim`) in the registry, which silently skipped provider-owned material validation during flowsheet validation.
- Coupling `ref` sources now include `retentate_out`/`permeate_out` streams.
- `pf validate` reports file-read and JSON parse errors cleanly instead of a raw traceback.

## [0.7.3] - 2026-11-18

### Added
- Explicit `thermo_provider` selection on units and streams; `providers` is now a strict global allow-list with CoolProp as the default.
- Deterministic `K_values` ordering with component labels.
- Real IDAES thermodynamic property support for supported components.

### Changed
- Provider resolution is fully isolated: IDAES units use only IDAES, CoolProp units use only CoolProp, with no silent fallback.
- IDAES Pump/Pipes use fluid properties instead of hardcoded water constants.
- Updated provider documentation in `docs/flowsheets.md` and `docs/units.md`.

### Fixed
- Removed the eager CoolProp fallback in EO Flash and silent omission of stream outputs on provider errors.

## [0.7.2] - 2026-11-16

### Fixed
- **Tank `_ode_rhs`** evaluates enthalpies at tank `P` (not inlet `P`), eliminating phantom `v·ΔP` offset causing ~0.4 K equilibrium shift when P_in ≠ P_tank.
- **`run_dynamic`** now consumes full inlet timeseries via `_inlet_interpolator` instead of `values[0]`.
- All built-in units (Tank, Pump, Pipes) resolve Cp/molar_volume/viscosity through provider first, with explicit unit params overriding.
- **`Pump` efficiency**: values > 1 normalized as percent with warning; `require_pump_properties()` raises `RuntimeError` when unavailable.
- **`Pipes`**: Hagen–Poiseuille uses provider viscosity; warning (not error) when absent, flow set to 0.
- **CoolProp provider** now returns `molar_volume`, `density`, `viscosity` (best-effort per-component log-linear).
- All hard-coded fluid defaults (`rho=1000`, `MW=0.018`, `Cp=4180`, `mu=0.001`) removed from unit code.
- **`_tank_cp()`** now raises `RuntimeError` when Cp unavailable instead of silent fallback.
- Efficiency > 1 interpreted as percent with warning. 

## [0.7.1] - 2026-11-16

### Fixed
- **Tank energy balance** — the dynamic tank temperature integration (`Flowsheet._integrate_tank_step` and `Tank._ode_rhs`) was missing the `T·dn/dt` term of the enthalpy balance, adding a spurious `(F_in − F_out)·T / n_tot` term whenever inlet and outlet flows differed.
## [0.7.0] - 2026-10-29

### Added
- **CAE (Claims, Arguments, Evidence) reporting** — `pf runs <flowsheet> <run_id|latest> --cae` prints a regulatory-style assurance case for a run, with `--jurisdiction` filtering. Cases live outside the flowsheet schema in versioned `cae/cases/*.ca.yaml` files and are linked through `cae/index.yaml`. Evidence references units, streams, or artifacts from the flowsheet and is resolved strictly against the run's Zarr results; any unresolved reference fails the report. Local file storage sits behind a `CAERepository` interface for future remote backends.

## [0.6.9] - 2026-10-25

### Fixed
- Flowsheet validation no longer flags feed-less closed loops as unreachable/orphaned. Connectivity is now checked as an undirected graph, with feed streams, initialized Tanks (dynamic mode), and SolverUnits treated as valid boundaries; genuinely disconnected units still fail.

## [0.6.8] - 2026-10-22

### Changed
- **Cleaner console output** — replaced loguru's default verbose handler (timestamp + module:function:line) with a concise `LEVEL | message` format across all `pf` commands (`init`, `plan`, `run`, `apply`, `validate`, etc.). Colours auto-disable when piped/redirected. `--debug` now also enables DEBUG-level logs.

## [0.6.7] - 2026-10-11

### Added
- **Unit operations reference** — new `docs/units.md` documenting every unit type in the flowsheet schema with a built-in (SM) and IDAES provider surface per unit, so flowsheet authors can see both property surfaces side by side as the IDAES provider grows.

### Changed
- `pf runs <flowsheet> <run_id>` now omits the `Results:` and `Artifacts:` sections for flowsheets without any `SolverUnit`, instead of printing misleading `(no solver/engine outputs)` / `Artifacts: none` placeholders.

### Fixed
- Dynamic runs now collect `SolverUnit` `EngineOutput`s (and their artifacts) into the run manifest/Zarr; previously they were discarded, and the sequential path raised `KeyError` on a unit without an `in` key.

## [0.6.5] - 2026-09-24

### Added
- **IDAES provider** (`processforge.providers.idaes_provider`): rigorous process unit models and thermodynamic property calculations via IDAES-PSE. Declare `"provider": "idaes"` on units to delegate Pump, Valve, Strainer, and Pipes computations to IDAES steady-state models. Install with `pip install "processforge[idaes]"` (adds `idaes-pse>=2.0` to optional dependencies).
- `IdaesProviderConfig` added to `processforge.types` with a `package` field (default `"ideal_pure_thermo"`).

### Changed
- `flowsheet_schema.json` provider `type` enum extended with `"idaes"`.
- `_PROVIDER_CATALOG` and `_PROVIDER_CONFIG_REGISTRY` updated to include the `idaes` entry.
- Version bumped to `0.6.5` in `src/processforge/__init__.py` and `pyproject.toml`.

## [0.6.4] - 2026-09-18

### Added
- Terminal-based result visualization via plotext: `pf runs <flowsheet> <run_id>` now renders bar charts (temperatures, compositions) and timeseries plots directly in the terminal by default.
- `--no-plot` flag on `pf runs <flowsheet> <run_id>` to skip terminal plotting.

### Changed
- matplotlib removed from core dependencies; plotext added as a core dependency.
- `--export-images` flag removed from `pf run` (matplotlib-based PNG export removed).

### Removed
- `pf init` no longer writes `.processforge/config.json` — it was never read at runtime; the EO backend resolves from the flowsheet (`simulation.backend` / `simulation.default_backend`) with a hardcoded `scipy` fallback.
- `plot_results()` and `plot_timeseries()` functions removed from `processforge.result` and public API exports.

## [0.6.2] - 2026-09-16

### Added
- High-level Python runner (`processforge.runner`): `run_flowsheet()` and `apply_flowsheet()` expose the full `pf run`/`pf apply` lifecycle to library/HTTP callers, returning typed `RunResult`/`ApplyResult` and raising typed exceptions instead of `SystemExit`.
- Client-side S3 upload of the processforge archive: `ArtifactStore.upload_file`, `upload_directory`, and `persist_archive` upload the run manifest, Zarr results, snapshots, and registry files from the host process.

### Changed
- `pf run` and `pf apply` now delegate to the runner, removing duplicated logic and fixing the latent `stream_results` NameError in `pf run --export-images`.
- `ArtifactStore` now reads `S3_PREFIX` from the environment.
- Bump version to `0.7.0` in `src/processforge/__init__.py` and `pyproject.toml`.

## [0.6.0] - 2026-09-16

### Removed
- Deduplicated `.pfarchive`: removed `outputs/streams/*.json`, `results.zarr` symlink, `index.json`, `artifacts.json`; Zarr per-run store + `runs/*.json` manifest are now single source of truth.

### Changed
- Bump version to `0.6.0` in `src/processforge/__init__.py` and `pyproject.toml`.

## [0.6.7] - 2026-10-11

### Added
- **Unit operations reference** — new `docs/units.md` documenting every unit
  type in the flowsheet schema. Each unit keeps **one name with two property
  surfaces** (built-in SM vs. the IDAES provider), so flowsheet authors can see
  both surfaces side-by-side and keep them matching. Covers the provider
  resolution/fall-through model, common unit + stream conventions, per-unit
  property tables, and the IDAES-specific properties surface (which is designed
  to grow as the IDAES provider gains rigorous features).

## [0.5.1] - 2026-09-07

### Changed
- Bumped version to `0.5.1` in `src/processforge/__init__.py` and `pyproject.toml`.
- Fixed `run_id` generation in `cli/persist.py` to avoid collisions when multiple runs are started within the same second (now includes a 4-digit random suffix).


## [0.5.0] - Unreleased

### Added
- **Generic provider exception hierarchy** (`processforge.providers.errors`): new base `ProviderError` plus `ProviderInitError`, `ProviderNotAvailableError`, `ProviderRuntimeError`, `ProviderCleanupError`, `ProviderValidationError`, and `ProviderConfigError` so callers can catch provider failures with a single, stable exception type.
- **Engine-scoped run-error classification**: `classify_run_error()` now selects error signatures per engine (`openmc`, `festim`, `generic`) instead of using a single global list.
- **FESTIM-specific error categories**: `mesh_quality`, `bc_setup`, `solver_convergence`, and `material_property` with tailored remediation hints.

### Changed
- `classify_run_error()` now accepts an `engine` argument and falls back to generic signatures for unknown engines.
- `errors.py` now exposes an explicit `__all__` for its public API.
- Provider `initialize()` methods now raise `ProviderNotAvailableError` when their optional backend dependency is missing.
- **`ProviderCatalogEntry`** (`processforge.providers.registry`): validated Pydantic model for provider catalog metadata.
- `ProviderMap` is now a typed `MutableMapping[str, AbstractProvider]` instead of a Pydantic `BaseModel`; it implements `__iter__`, `__len__`, and `__repr__`.
- CoolProp registry seeding is now lazy (triggered on first registry access) so importing `processforge.providers.registry` does not import provider backends.
- **OpenMC/FESTIM restructuring**: the monolithic `openmc_provider.py` and `festim_provider.py` modules are replaced by focused subpackages (`processforge.providers.openmc`, `processforge.providers.festim`) containing `provider.py`, `strategies.py`, `build_helpers.py`, and `result_extraction.py`.
- Added `BaseSimulationProvider` base class capturing shared behavior for engine-style providers (OpenMC, FESTIM, and future SolverUnit-backed engines).
- Added shared `SimStrategy` ABC and engine-scoped strategy registry (`processforge.providers._sim_strategy`) so new engines can reuse the same `register_*_sim_type` / `get_registered_sim_types` pattern.
- Added `docs/provider-template.md` — a step-by-step guide for authoring new providers, including base-class selection, catalog registration, simulation-type strategies, containerized vs in-process checklists, and error-handling conventions.

## [0.4.3] - 2026-09-07

### Changed
- **`pf runs` compact single-run view**: `pf runs <flowsheet> <run_id>` now shows a compact summary by default. Stream time-series arrays are reduced to their final timestep, columns use fixed widths (28 chars for stream names, 16 chars per variable), and numeric values are humanized with comma thousands separators.

## [0.4.2] - 2026-09-07

### Fixed
- **`pf runs` multi-element arrays**: `_convert_value()` no longer crashes with `ValueError: can only convert an array of size 1 to a Python scalar` when summarising time-series Zarr arrays; multi-element arrays are now returned as Python lists.

## [0.4.1] - 2026-09-07

### Changed
- **`pf runs` result inspection**: `pf runs <flowsheet> <run_id>` now prints a human-readable summary of the run's Zarr results (solver fields, stream tables, and artifacts) instead of the raw manifest JSON.
- **`pf runs` listing**: `pf runs <flowsheet>` now shows a one-line result summary per run (e.g. `k_eff=1.02340±0.00120`) alongside the timestamp and latest marker.

### Added
- **`pf runs` shortcuts**: use `latest` as the run id to inspect the most recent run.
- **`pf runs --schema`**: prints the `results.zarr.schema.json` for a specific run.
- **`summarize_zarr_store`** and **`_one_line_summary`** helpers in `processforge.result` to extract provider-agnostic result summaries from Zarr stores.

## [0.4.0] - 2026-09-01

### Added
- SolverUnit-aware FMU export for FESTIM/OpenMC flowsheets.
- `fmu_interface.json` sidecar manifest for FMU consumers.
- First-class PathSim adapter (`processforge.pathsim`).
- Dynamic Tank co-simulation support in exported FMUs.

## [0.3.26] - 2026-08-26

### Fixed
- **`pf apply` homotopy success path**: persisted the *stale failed direct-solve* `results` instead of the converged homotopy solution, and referenced an undefined `snapshot_id` (it was discarded from `save_snapshot`). Now assembles real outputs from `x_hom` and links the saved snapshot.
- **`pf apply` runtime `NameError`**: `snapshot_id` from the homotopy branch was never captured, crashing on the `persist_run` call. Now captured and passed through.

### Changed
- Run-persistence logic (manifest + Zarr) extracted into `cli/persist.py` (`persist_run`, `make_run_id`, `flowsheet_hash`) and shared by `pf run` / `pf apply`, removing a duplicated, divergent copy.
- `EOFlowsheet.assemble_from_solution(manager, x_sol, converged, stats)` added so a pre-solved `x` (e.g. from homotopy) produces the same standardized `results` as `run()`; `run()` now delegates to it (single source of truth).

## [0.3.25] - 2026-08-26

### Changed
- `pf plan` now uses `typer.Exit(code=1)` instead of `SystemExit(1)` and drops a redundant `except SystemExit: raise` around flowsheet validation.
- `pf plan` reads the saved-state config via `state.config` directly instead of a fragile `hasattr`/`dict.get` fallback.
- `pf plan` renumbers its processing steps (load → unit-consistency → strip → validate → DOF → diff → warm-start → health → diagram) for clarity.
- `display.print_provider_health` now uses an explicit `import importlib.util` (was relying on a transitive import) and accepts a `strict` flag so missing pip providers can be treated as hard failures.

### Added
- `pf plan` gains `--no-dof` (skip DOF analysis), `--no-health` (skip the provider/container health probe for fast/CI plans), and `--strict` (treat a missing pip provider as a failure, not just a warning) flags.
- `pf plan` now skips rewriting the Mermaid diagram when its content is unchanged, avoiding needless mtime churn.

### Fixed
- `pf plan` now catches `OSError` when reading the flowsheet file (clearer message instead of an unhandled traceback) and no longer treats unknown extensions as JSON without a hint.

## [0.3.24] - 2026-08-26

### Changed
- `pf init` now reuses the shared provider-classification helpers (`is_local_provider_url`, `is_containerized`) and URL resolution from `cli/common.py` instead of re-implementing them, so local/remote/pip detection can't drift between commands.
- Legacy `.processforge/` migration now always targets the hashed per-flowsheet env dir (matching how `pf init`/`read_lock` locate environments), so a migrated environment is never orphaned under a basename dir.
- `pf init` validates the flowsheet schema before extracting providers, failing fast with a clear message on misconfiguration.

### Added
- `pf init` gains `--no-pull` (generate compose without pulling images) and `--force`/`-f` (re-initialise an existing environment without the "already initialized" warning) flags for non-interactive/CI use.

### Fixed
- `pf init` Docker image pull no longer leaks/blocks the child process on timeout (uses `subprocess.run(..., timeout=600)`, which reaps the process, and logs captured output after completion).
- Added an explicit `import importlib.util` in `cli/init.py` and `cli/common.py` so provider importability checks don't rely on a transitive import.

## [0.3.23] - 2026-08-26

### Fixed
- **`pf apply` drift detection**: `detect_drift` now recursively compares the entire flowsheet config (`simulation`, `materials`, `material_mixes`, `providers`, and nested `units.*.solver_config`/`geometry_config`), not just a whitelist of stream/unit scalar keys. Editing e.g. `simulation.tf`, OpenMC `solver_config`/`materials.*`, or FESTIM `solver_config` now correctly triggers a re-solve instead of falsely reporting "No drift detected". Cosmetic `metadata` and the runtime `_config_path` are excluded; structural unit keys (`type`/`in`/`out`/`provider`) remain cold-start concerns.
- **`pf plan` now shows parameter drift**: in addition to the structural (topology) diff, `plan` reports non-structural value changes vs. the saved state with old → new values (e.g. `~ simulation.tf: 25.0 → 40.0`), and `apply` logs drift the same way.

## [0.3.22] - 2026-08-26

### Added
- `pf run`/`pf apply` now show a visible Docker provider health check (with a retry/poll while a container is still booting) and a pre-run banner listing the active containerized providers, plus a "waiting for container to finish simulation" message during the long container compute — so the command line isn't silent while waiting on containers.

## [0.3.21] - 2026-08-25

### Changed
- Bumped version to `0.3.21`.

## [0.3.20] - 2026-08-25

### Added
- **`pf runs` command**: list runs stored in a flowsheet's `.pfarchive` (`pf runs <flowsheet>`), showing run id, timestamp, mode, a `*` marker on the latest run, a one-line summary of primary unit fields (e.g. `keff`), and a `ZARR` column indicating whether each run's `results.zarr` is still present on disk (`✓`) or has been deleted (`✗`). Passing a `run_id` (`pf runs <flowsheet> <run_id>`) prints that run's full manifest JSON plus per-artifact on-disk presence.

### Changed
- **Per-run Zarr outputs**: `pf run` and `pf apply` now write each run's standardized results to `<archive>/results/<run_id>/results.zarr` instead of clobbering a single `<archive>/results.zarr`. The archive-root `results.zarr` is kept as a symlink (or copy on non-POSIX filesystems) to the latest run for backward compatibility. This lets two runs be compared/visualized side by side.
- Bumped version to `0.3.20`.

## [0.3.19] - 2026-08-25

### Fixed
- **State history**: `StateManager` now correctly tracks the history of state snapshots, ensuring that rollbacks and state reconstructions work as intended. The `latest` pointer is updated after each successful `pf apply`, and structural diffs are accurately detected between snapshots.
## [0.3.19] - 2026-08-25

### Changed
- **Container output_dir ownership**: the CLI (`ContainerProviderClient`) no longer computes or sends `output_dir`; the container server resolves its own scratch path once, under `PROCESSFORGE_OUTPUT_DIR` (default `/tmp/processforge` in the Docker images). This removes a client/server `PROCESSFORGE_OUTPUT_DIR` mismatch and the double-nested `outputs/outputs/...` run folder. The container only holds provider scratch (e.g. OpenMC `h5m`/statepoint); `results.zarr` remains CLI-side.
- **Artifact upload coverage**: `ArtifactStore.persist_outputs` now sweeps each output's `run_dir` and uploads *every* model output file to S3 (not just explicitly-declared artifacts), appending the swept files to `EngineOutput.artifacts` with `remote_uris` filled. `EngineOutput` gains a `run_dir` field for this.
- **S3 startup check**: the provider server logs where runs are kept at startup and, when `S3_BUCKET` is set, validates credentials/connectivity via `validate_s3()` — failing fast on misconfiguration instead of silently producing outputs with no `remote_uris`. When `S3_BUCKET` is unset it logs a clear warning (uploads disabled, runs ephemeral).

### Added
- `processforge.utils.s3_upload.validate_s3()` — fail-fast S3 connectivity/credential check for the container server.

## [0.3.18] - 2026-08-25

### Added
- `pf run` and `pf apply` now always write a `results.zarr` inside `<base>.pfarchive/`, capturing each unit/stream's standardized fields plus a nested `artifacts` group referencing local paths (local runs) or S3 `remote_uris` (remote docker providers). Provider-agnostic (OpenMC, CoolProp, FESTIM, Cantera).

## [0.3.17] - 2026-08-25

### Added
- **Provider run-error classification** (`processforge.providers.errors`): run-time failures raised inside a provider/engine (OpenMC, FESTIM, …) are now caught and classified into a typed `ProviderRunError` (`source="provider"`) with a category (e.g. `nuclear_data`, `cross_sections`, `mpi_abort`, `geometry`, `tally`, `convergence`) plus a concrete remediation hint. The `EngineOutput` returned on failure now carries this via an `error` field (and `diagnostics.error_category`).
- **Docs**: `docs/provider-errors.md` documenting the provider run-error taxonomy and remediation hints.

### Changed
- OpenMC and FESTIM providers return the structured `ProviderRunError` instead of a bare `diagnostics["error"]` string when a run fails in the container.
- `pf run` now detects any `SolverUnit` whose run returned `status="failed"` and exits non-zero with the categorized error and hint, instead of silently saving a successful manifest.

## [0.3.16] - 2026-08-24

### Changed
- **OpenMC provider**: consolidated the hand-rolled `SolverConfig` into the rich `OpenMCSetting` model and split solver settings from per-strategy geometry (`geometry_config`), shrinking flowsheet `solver_config`. Added an approximate `reactor_core` geometry (core + reflector + vessel + gap + structure) using all declared materials, replacing the single homogeneous sphere. Mesh tallies are now optional (auto-default bounding-box tally). Result extraction now emits unit-bearing `power` (W) / `flux` (n/cm²/s) / `fission` (1/cm³/s) outputs plus a raw mesh-field CSV artifact, enabling comparison with CoolProp/FESTIM. Removed duplicated `inactive < batches` / `point_source_material` validation checks (now schema-enforced).
- **UnitConfig**: renamed the stream-inlet field from `inputs` to `inlets` so the JSON key `inputs` is now reserved for cross-engine coupling declarations (see Added).

### Added
- **Multi-physics coupling resolver** (`processforge.coupling`): scalar/uniform parameter coupling between heterogeneous solver units. Each `SolverUnit` may declare an `inputs` block mapping a dotted config path to `{"ref": "<unit>.<field>", "reduce": "mean|sum|max|min", "as_unit": "<unit>"}`. A shared `ParameterStore` collects every unit/stream output as a unit-bearing `Quantity`; the resolver reduces array fields, converts units via the process-wide `pint` registry, and injects the magnitude into the consumer's config before it runs. The steady-state driver now iterates (jointly with recycle convergence) until coupling parameters stabilize. CoolProp stream thermo (e.g. `coolant.T`) is a valid coupling source. New flowsheet `flowsheets/coupled/msre_coupled.json` demonstrates OpenMC↔FESTIM↔CoolProp coupling.

## [0.3.15] - 2026-08-17

### Fixed
- **FESTIM provider**: the FESTIM 2.0 `Stepsize` constructor no longer accepts a
  `milestone_tolerance` keyword, so `build_settings` no longer passes it (the
  `tds_tungsten.json` flowsheet was failing with
  `Stepsize.__init__() got an unexpected keyword argument 'milestone_tolerance'`).
  The now-orphaned `milestone_tolerance` field was also removed from
  `StepsizeConfig`. All other `festim.*` API calls already match the FESTIM 2.0
  signatures.

## [0.3.14] - 2026-08-17

### Fixed
- **FESTIM provider**: the FESTIM 2.0 API renamed `ArrheniusReaction` → `Reaction`; the
  provider now builds `festim.Reaction` objects (the kwargs were already compatible), so the
  `tds_tungsten.json` flowsheet no longer fails with `module 'festim' has no attribute
  'ArrheniusReaction'`.
- **Dockerfile.festim**: pinned `festim=2.0` so the image is reproducible instead of pulling
  whatever latest 2.0-series build is on conda-forge (which is what exposed the rename).

## [0.3.12] - 2026-08-16

### Added
- **Standardized engine outputs**: every provider now emits a single canonical
  `EngineOutput` model (typed, unit-aware `OutputField`s via `pint` + content-addressed
  `OutputArtifact`s) instead of the old free-form `SimulationResult`. CoolProp/Cantera
  stream thermo (`H`, `Cp`, `K_values`) are captured as `StreamOutput` records so all
  engines are comparable. FESTIM exports now reduce to `{title}_mean_total` /
  `{title}_std_dev` summaries (mirroring OpenMC tally convention) with full series
  written to CSV artifacts.
- **Unified `ProcessStateArchive`** (`<base>.pfarchive`): one store holding versioned
  state snapshots, per-run `RunManifest`s, stream timeseries, an artifact registry, and
  a field index — replacing the split of `.pfstate` + `_results.zarr` + loose run-dir files.
- **Content-addressed `ArtifactStore`**: providers declare output files as artifacts; the
  store computes a sha256, uploads to S3 under a deterministic key, and fills `remote_uris`
  (no more whole-directory dumps). Dockerized outputs are uploaded in-container and the
  CLI reconciles `remote` vs `unavailable` artifacts via the shared `run_id`.

### Changed
- **Breaking**: `SimulationResult` removed; `provider.run_simulation()` returns
  `EngineOutput`. `pint` is now a core dependency (was the `pcl` extra).

### Notes
- **No `pf outputs` subcommand**: to keep the CLI surface minimal, there is no
  dedicated command for browsing the archive. Runs are written by `pf run` /
  `pf apply` into the `ProcessStateArchive`, and inspected programmatically via
  `processforge.persistence.ProcessStateArchive` (e.g. `list_runs()`,
  `load_run()`, `field_occurrences()`, `read_stream()`).

### Added
- FESTIM stays a Docker-containerized provider (like OpenMC): the CLI always
  talks to the container via `ContainerProviderClient` (local docker-compose from
  `pf init`, or a remote/cloud `url`); the container runs the packaged
  `processforge.api.serve`, which executes the simulation in-process with
  `FestimProvider.run_simulation()`. No host-side `import festim` is ever needed.
- New `processforge.schemas.festim.festim_model.FestimModel`: the single source
  of truth for the FESTIM `solver_config` block (mesh, subdomains, species,
  implicit species, Arrhenius reactions, particle sources, boundary conditions,
  temperature, exports, settings). Expression-like values are expressed as
  structured profiles (`GaussianProfile`, `RampProfile`, `AfterTProfile`).
- `hydrogen_transport_tds` simulation type with implicit-trap trapping model.
- New TDS flowsheet `flowsheets/festim/tds_tungsten.json` reproducing
  `notebooks_task02.ipynb.py` (tungsten implantation, resting, and desorption
  phases).

### Changed
- **Breaking**: the FESTIM sim type is now `hydrogen_transport_tds` (the legacy
  `hydrogen_transport` HTTP-body strategy was removed) and the full problem is
  declared inside `solver_config`, validated by `FestimModel`. `mesh` supports
  `np.linspace`-style `segments` in addition to explicit `vertices`.
- `flowsheets/festim/hydrogen_transport_1d.json` was migrated to the new schema;
  both FESTIM flowsheets now pin `url: http://localhost:9002` in their provider
  blocks (the catalog default port).
- Flowsheet validation (`_check_festim_unit_config`) now reports per-location
  Pydantic errors for FESTIM `solver_config` and checks volume-subdomain
  material references against the flowsheet materials registry.
- FESTIM material validation is stricter: `D_0` must be positive, `E_D`
  non-negative, and `K_S_0`/`E_K_S` must be paired.

## [0.3.11] - 2026-08-16

### Changed
- Hardened the OpenMC provider: runs execute via `Model.run(cwd=...)` (no process-wide `chdir`/env mutation), failures return `status="failed"` with `run_dir`/error metadata, and statepoint detection uses the path returned by the run instead of a batch-keyed glob.
- `solver_config` is strictly validated — unknown keys rejected, `run_mode` typed as the OpenMC enum, mesh tally dimensions/scores/tally-id uniqueness checked up front.
- Tighter material validation (nuclide/element entries, `percent_type`); duplicate material IDs and missing cross-section files now fail at initialization with clear errors.
- Docker OpenMC image pins the conda-forge OpenMC version for reproducible rebuilds.

### Fixed
- Concurrent OpenMC runs via the provider HTTP API could corrupt each other's working directory and `OPENMC_CROSS_SECTIONS`; runs are now serialized and no longer mutate process-global state.

## [0.3.10] - 2026-08-14

### Added
- Provider containers upload run outputs (`run_dir`: `statepoint.h5`, mesh tallies, `*.h5m`, …) to S3 when `S3_BUCKET` is set in the container environment. The uploaded `s3://` location is returned in the `/run` response `metadata.s3_uri`.
- FESTIM image now runs the packaged `processforge.api.serve`; removed the duplicate `docker/provider_server.py`.

## [0.3.8] - 2026-08-14

### Changed
- **Breaking**: `pf init` now writes each flowsheet's `lock.json` and `docker-compose.yml` into its own `.processforge/<sha1(flowsheet-path)[:12]>/` directory instead of a single shared `.processforge/lock.json` / `.processforge/docker-compose.yml`. This lets multiple flowsheets keep separate provider environments without clobbering each other.
- `pf init` migrates an existing legacy root-level `lock.json` / `docker-compose.yml` into the hashed per-flowsheet dir on first run (warns if the recorded flowsheet is no longer on disk).

## [0.3.7] - 2026-08-14

### Changed
- `pf init` now skips docker-compose generation and image pulls for providers whose `url` points at a remote (non-localhost) endpoint, avoiding wasted pulls when using cloud-deployed provider images.
- Generated `docker-compose.yml` now publishes each provider's API-contract port (`ports: ["<port>:<port>"]`) instead of using `network_mode: host`.

## [0.3.6] - 2026-08-14

### Added
- `pf plan` now health-checks Docker-containerized providers: probes each provider's `/health` endpoint and reports URL, status, and `provider_type`. Fails (non-zero exit) if a declared container provider is unreachable.

## [0.3.5] - 2026-08-13

### Changed
- Removed `pf run` / `pf apply` auto-manage containers, it can be done manually outside the processforge CLI. This is to avoid unexpected container start/stop behaviour when running in a containerized environment (e.g. `docker run` or `docker-compose run`) where the provider containers are already running and reachable.

## [0.3.3] - 2026-08-13

### Added
- `pf run` and `pf apply` now automatically start containerized provider containers (via the `docker-compose.yml` generated by `pf init`) before executing and stop them afterwards — matching the documented behaviour.
- `--keep-containers` flag on `pf run` and `pf apply` to leave provider containers running after the run instead of tearing them down.
- `compose.start_provider_containers()` / `compose.stop_provider_containers()` helpers for managing provider containers, and `cli.common.wait_for_provider_health()` to poll `/health` of localhost containerized providers until ready.

### Changed
- `pf run` / `pf apply` only auto-manage containers when the flowsheet being executed declares at least one containerized provider (e.g. `openmc`, `festim`); pure pip-provider flowsheets like `coolprop` never trigger Docker, even if a stale `docker-compose.yml` exists. Remote provider URLs are skipped by the health wait.

## [0.3.2] - 2026-08-13

### Changed
- Renamed `deltaP` → `delta_p` across the codebase for consistent snake_case naming. Updated all flowsheets (e.g. `simple_hyrdaulic_scheme.json`) to use `delta_p`.

## [0.3.1] - 2026-07-18

### Changed
- **Breaking**: Flattened Zarr result layout — composition arrays are now written directly in the stream group instead of a `__composition__` sub-group. SolverUnit results are stored as group attrs instead of 1-element arrays. `_load_dataframe_from_zarr` uses raw variable names as DataFrame columns. Removed backward compat with v0.2 stores.
- **Added**: `schema.json` file written alongside the Zarr store with per-stream variable names, dtypes, units, and structural metadata, backed by new `ResultSchema` Pydantic model in `result_schema.py`.
## [0.2.41] - 2026-07-17

### Changed
- Renamed `ProviderMixin` → `BaseUnitMixin` (`provider_mixin.py` → `base.py`) to avoid confusion with the external provider concept.

### Removed
- Removed unused `units/solver.py` compatibility shim and stale `__pycache__/` directory.

## [0.2.40] - 2026-07-16

### Changed
- Migrated CLI from `argparse` to `typer` for type-safe argument definitions, shell completion support, and cleaner command signatures.
- Each CLI module now exports a single typed function (replacing the `add_*_args()` / `cmd_*()` pair).
- Updated tests to call command functions directly instead of constructing `argparse.Namespace` objects.

## [0.2.39] - 2026-07-16

### Changed
- Refactored `simulate.py` (930 lines) into a modular `cli/` subpackage with one module per command. `simulate.py` is now ~50 lines (argparse setup + dispatch only).
- Extracted shared helpers into `cli/common.py`: `output_root`, `require_existing_file`, `validate_runtime_flowsheet`, `validate_snapshot_config`, `build_run_metadata`, `extract_providers`, `load_state_manager`, `check_providers`, `log_residual_breakdown`, `build_divergence_report`, `write_divergence_report`, `save_snapshot`.
- Merged duplicated provider-checking logic (`_cmd_validate` verbose mode vs `_check_providers` fail-fast mode) into a single `check_providers()` with `fail_fast` and `verbose` parameters.
- Merged duplicated divergence-report construction in `_cmd_apply` (homotopy vs cold-start failure branches) into `build_divergence_report()`.
- Merged duplicated residual-breakdown logging into `log_residual_breakdown()`.
- Extracted display functions (`_print_dof_report`, `_print_unit_mismatches`, `_print_structural_diff`) into `cli/display.py`.
- Added `load_state_manager()` helper replacing the repeated 3-line state-loading pattern across `run`, `plan`, and `apply`.
- Added `save_snapshot()` helper with proper error handling and logging for state persistence failures.
- Added `add_*_args()` / `cmd_*()` function pairs to each command module, enabling `set_defaults(func=...)` dispatch and eliminating the manual command dictionary.
- Added full type annotations to all functions in the `cli/` subpackage (Python 3.12+ style).

### Added
- Added `cli/__init__.py` with `register_commands()` for subparser registration.
- Added `cli/common.py` with shared CLI helpers.
- Added `cli/display.py` with output formatting functions.
- Added `cli/init.py`, `cli/validate.py`, `cli/run.py`, `cli/apply.py`, `cli/plan.py`, `cli/diagram.py`, `cli/export_fmu.py`, `cli/export_modelica.py` — one module per command.
- Added `tests/test_cli.py` with tests for `main()` dispatch, `common.py` helpers, `display.py` formatting, and basic command error paths.

### Improved logging
- `pf run`: logs convergence status after `fs.run()`; logs when snapshot streams don't match current flowsheet; wraps `plot_results`/`plot_timeseries` in try/except with warning; wraps `build_dynamic_x0` failure with context.
- `pf apply`: logs elapsed time and convergence status of direct solve; logs homotopy convergence stats (norm + iterations); logs which snapshot is being rolled back to; wraps `sm.save_state` in try/except with clear "state not persisted" message; improved cold-start failure messages distinguishing no-snapshot vs `--skip-homotopy`.
- `pf plan`: wraps `validate_flowsheet_dict` unexpected exceptions; wraps `generate_mermaid` in try/except; creates output directory before diagram generation.
- `pf diagram`: wraps `json.load` and `draw_flowsheet` in try/except with exception type context.
- `pf export-fmu`: logs exception type alongside message; adds `logger.debug` with full traceback.
- `pf export-modelica`: same pattern for both `transpile` and `compile_modelica` failures.
- `extract_providers`: handles invalid JSON/missing files with SystemExit; warns when no providers are declared.
- `validate_runtime_flowsheet`: adds `logger.debug` with full traceback on validation failure.
- `pf init`: logs count of stale `.pfstate` snapshots removed.
- `main()` catch-all: always logs traceback at debug level, even in non-debug mode.

## [0.2.38] - 2026-07-15

### Fixed
- Fixed `detect_drift` ignoring top-level unit scalar keys (e.g. `delta_p`, `efficiency`, `diameter`), causing `pf apply` to report "No drift detected" and skip re-solving even when unit parameters had changed.

### Changed
- Improved `pf apply` drift logging to categorize drift paths by stream vs unit.

## [0.2.37] - 2026-07-15

### Changed
- Refactored FESTIM sim-type registry to use a strategy pattern matching OpenMC: `register_festim_sim_type` now accepts `(name, strategy_cls)` instead of `(name, description=...)`. New sim types are added by subclassing `FestimSimStrategy` and calling `register_festim_sim_type(name, MyStrategy)` — no changes to `FestimProvider` needed.

### Added
- Added `FestimSimStrategy` ABC and `FestimBuildHelpers` utility class to `festim_provider.py`.
- Added `_HydrogenTransportStrategy` built-in strategy with local validation of `mesh`, `species`, `subdomains` fields.
- Added `FestimProvider.run_simulation()` dispatch via `_SIM_TYPE_REGISTRY` lookup (mirrors OpenMC's strategy dispatch).

## [0.2.36] - 2026-07-15

### Added
- Added `pf validate` command to check provider reachability and pip importability before running simulations.
- Added Docker provider support: `pf init flowsheet.json` reads provider declarations from the flowsheet, generates `docker-compose.yml` for containerized providers (openmc, festim), and writes `.processforge/lock.json`.
- Added `url` field to flowsheet provider schema for declaring containerized provider endpoints.
- Added `festim` to the provider catalog with Docker image and default port.
- Added `docker_image`, `default_port` fields to `_PROVIDER_CATALOG` for all providers.
- Added `get_provider_docker_image()`, `get_provider_default_port()`, `is_containerized()` helper functions to provider registry.
- Added `lock.py` module for lock file read/write.
- Added `compose.py` module for docker-compose.yml generation.
- Added `docs/provider-docker-images.md` — guide for building Docker-based provider containers with API contract.

### Changed
- Rewrote `pf init` to be flowsheet-driven: reads provider declarations from the flowsheet JSON instead of accepting `--providers` flag. Generates compose + lock for containerized providers, validates pip providers are importable.
- `pf run` and `pf apply` now check provider availability before executing (containerized providers must be reachable, pip providers must be importable).
- Updated flowsheet schema to accept `festim` as a provider type and `url` field for containerized providers.
- Updated `msre_eigenvalue.json` flowsheet to include `url` for local Docker container.

## [0.2.35] - 2026-07-15

### Fixed
- Fixed `pf plan` hardcoding the output directory to `outputs/` instead of using `_output_root()`, which caused it to miss `.pfstate` snapshots written by `pf apply` when running inside Docker (where `PROCESSFORGE_OUTPUT_DIR=/data`).

## [0.2.34] - 2026-07-13

### Added
- Added `_PROVIDER_CATALOG` and `list_providers()` to the provider registry, exposing metadata (description, optional dependency, installed/registered status) for all supported providers without importing their modules.

### Changed
- Introduced a centralised unit type registry (`units/registry.py`) with `register_unit()` / `get_unit_class()` — all unit classes self-register at import time, eliminating hardcoded type maps.
- Refactored `Flowsheet.build_units` into a compact dict-comprehension backed by the shared registry, removing the `UnitTypeRegistry` Pydantic wrapper class.
- Refactored `EOFlowsheet._build_units` to reuse the same `_build_unit` factory and registry, unifying the two parallel implementations and eliminating the `(class, style)` dispatch tuple.
- Standardised `Heater` and `Flash` constructors to accept `**kwargs` instead of a positional `params` dict, removing the last constructor-signature divergence across unit types.
- Moved `_UNIT_META_KEYS` to module level in `flowsheet.py`.
- Extracted `_DEFAULT_T` / `_DEFAULT_P` module-level constants replacing hardcoded magic numbers across `flowsheet.py`.
- Replaced triplicated flow-weighted merge logic in `_get_merged_inlet`, `_get_inlet_snapshot`, and `_merge_inlet_timeseries` with a shared `_flow_weighted_merge_streams` static helper.
- Vectorised `_merge_inlet_timeseries` with numpy to eliminate the per-timestep Python loop, and added type hints and an empty-list guard.
- Added `StreamTimeseries` and `MergedInletTimeseries` Pydantic models in `types.py` for typed stream-timeseries data; `_merge_inlet_timeseries` now returns `MergedInletTimeseries` instead of a plain dict.

## [0.2.33] - 2026-07-13

### Added
- Added typed `FlowsheetConfig`, `UnitDef`, `StreamDef`, and `SimulationConfig` Pydantic models in `models.py` for request-level validation of flowsheet payloads.
- Added thread-safe `JobStore` class replacing the raw in-memory dict for job state management.
- Added HTTP request logging middleware via loguru.

### Changed
- Replaced `BackgroundTasks` with `asyncio.create_task` for background job execution, enabling task handle access for future cancellation/monitoring.
- Refactored `runner.py` to accept a `JobStore` instance and use structured loguru logging with `job_id` context binding instead of manual f-string prefixes.
- Deduplicated S3 client creation into a shared `_build_s3_client()` helper in `runner.py`.
- `RunRequest.flowsheet` is now typed as `FlowsheetConfig` instead of a raw `dict`, catching invalid payloads at the API boundary.

## [0.2.32] - 2026-07-13

### Changed
- Improved Docker layer caching: package metadata and source are copied before `pip install`, so dependency installation is cached across application code changes.
- Removed deprecated DAGMC references from Dockerfile and startup script comments.

## [0.2.31] - 2026-05-24

### Added
- Added `RunResponse` Pydantic model for typed API run endpoint response.

### Changed
- Replaced deprecated `@app.on_event("startup")` with the modern lifespan pattern in FastAPI.
- Replaced deprecated `datetime.utcnow()` with timezone-aware `datetime.now(timezone.utc)` across the API module.
- Refactored in-memory job store from raw dicts to `JobStatus` model instances with attribute access throughout runner.


## [0.2.30] - 2026-05-21

### Removed
- Removed DAGMC support from OpenMC provider, including all DAGMC-specific strategies, configuration options, and validation logic. DAGMC is no longer a supported feature in the OpenMC provider. We will use Point source and Mesh tally for OpenMC. This simplifies the codebase and focuses on the core OpenMC functionality without the added complexity of DAGMC integration. 


## [0.2.29] - 2026-05-21

### Removed
- Removed the FESTIM provider (`FestimProvider`, `festim_provider.py`), `FestimMembrane` unit, and all associated flowsheet examples, schema entries, references, and validation logic. FESTIM is no longer a supported provider.


## [0.2.28] - 2026-05-08

### Changed
- Unified OpenMC solver config representations: replaced inline dataclasses (`OpenMCSolverConfig`, `OpenMCSourceBox`, `OpenMCMeshTally`) with Pydantic models (`SolverConfig`, `SourceBox`, `MeshTallyConfig`) in `schemas/openmc/openmc_model.py`, eliminating manual `from_dict()` translation layer.
- Replaced `id(mdef)` with `mdef.id` for material deduplication in `OpenMCProvider`, using stable material IDs instead of Python object identity.

### Removed
- Removed unused `OpenMCNuclide` and `OpenMCElement` dataclasses from `openmc_provider.py`.


## [0.2.27] - 2026-05-06

### Changed
- Refactored OpenMC DAGMC strategies (`_EigenvalueDAGMCStrategy`, `_FixedSourceDAGMCStrategy`) to share common build logic via `_DAGMCStrategyBase`, reducing duplication.
- Removed private API usage (`sp._f.close()`) in OpenMC result extraction, replacing it with explicit `del sp` to rely on standard garbage collection for HDF5 handle cleanup.


## [0.2.26] - 2026-04-25

### Added
- Added run metadata tracking in `.pfstate` checkpoints (version, flowsheet hash, solver settings).
- Added metadata validation on checkpoint load to detect incompatible solver configurations.
- Added incremental checkpointing in `.pfstate` - saves deltas from parent snapshot when topology unchanged.
- Added `reconstruct_from_deltas()` method to rebuild full state from incremental checkpoint chain.
- Added `convergence_signal` configuration in `simulation` block for provider-aware homotopy convergence.
- Added default convergence signals: `k_eff` → target 1.0 for OpenMC, `flux` for FESTIM.
- Added `ConvergenceSignal` dataclass with configurable `signal_key`, `target`, `tolerance`, and `provider`.
- Added intermediate checkpointing in homotopy solver - saves best intermediate result for fallback on failure.
- Added `_unit_scalars` storage in `GlobalJacobianManager` for tracking SolverUnit scalar results.
- Added validation for `convergence_signal` in flowsheet validation.

### Changed
- Refactored `_DEFAULT_SIGNALS` dictionary to use `ConvergenceSignal` dataclass instances.


## [0.2.25] - 2026-04-13

### Changed 
- Moved CoolProp as a provider, removed it as a core dependency. 
- This means that it will be used as the default provider for units that require thermodynamic properties. 

## [0.2.24] - 2026-04-12

### Changed 
- Updated to zip and upload zarr file to S3 instead of entire directory via pf-serve
- Updated `pf-serve` with new port exposed

## [0.2.23] - 2026-04-12

### Changed 
 - Updated the `pf-serve` CLI command to bind to port 9000 instead of 8080, and updated the README instructions accordingly. This change was made to avoid potential conflicts with other services commonly using port 8080 and to provide a more unique default port for Processforge's API server.
 - Added S3 endpoint and region environment variables to the README Docker run instructions, ensuring users can easily configure their S3-compatible storage for results export when running the API server in a containerized environment. This enhances the flexibility and usability of the API server for users with different S3 setups. 

## [0.2.22] - 2026-04-11

### Added 
- Added `save_results_zarr_s3` for direct Zarr result export to S3.
- Added optional `api` dependencies with `fastapi`, `uvicorn`, `boto3`, `s3fs`, and `pydantic`.
- Added `pf-serve` CLI entry point for serving Processforge APIs.
- Added cloud/Docker run instructions to the README.


## [0.2.21] - 2026-04-07

### Added 
- Added Basic Festim support 
- Refactored base class to include provider specific dictionaries

## [0.2.20] - 2026-04-06

### Added
- Added the `pf init` CLI command to initialise the `.processforge/` project directory and `outputs/` folder.
- Added versioned snapshots to `.pfstate` State Management. Every successful `pf apply` now saves a new numbered snapshot in `snapshots/` with a `latest` file pointer, allowing for safe rollbacks.
- Added structural diff generation (unit additions, removals, modifications) to the `pf plan` and `pf apply` commands to preview topology changes against the last saved state.
- Added divergence guardrails to `pf apply`: if both standard Newton solve and homotopy fallback fail, it automatically reverts to the last good state snapshot and writes a detailed debug report (`*_divergence.json`).
- Added support in `pf run` (dynamic mode) to automatically load the latest converged `.pfstate` values as the initial conditions for time-integration.

### Changed
- Updated `README.md` to reflect new `pf` CLI commands and added details on the new `plan` and `apply` workflow, including snapshot versioning and divergence guardrails.
- Updated `flowsheet.py` to store the solver convergence status and statistics after solving.
- Refactored `StateManager` to fully support Zarr-backed versioning, structural diff detection (`detect_structural_diff`), rollback capability, and state to stream dict conversion.
- Updated `pf apply` to automatically fall back to a cold start when flowsheet topology changes are detected.

## [0.2.19] - 2026-04-06
### Added
- Added `.pfstate` State Management backed by Zarr to persistently store converged simulation values alongside configuration.
- Added drift detection to intelligently compare the "Desired State" (current flowsheet definition) against the "Actual State" (.pfstate).
- Added the `pf apply` CLI command to execute simulations with automatic drift detection and warm-starting.
- Implemented a Homotopy Solver that acts as a step-wise parameter continuation method (10 steps) if the standard non-linear solver fails.

## [0.2.18] - 2026-04-06
### Added
- Added a provider Jacobian contribution API with `JacobianContributor`, `ReferenceState`, and `ReferenceStateRegistry`.
- Added provider mixins for analytic/semi-analytic Jacobian contributions, including `CanteraJacobianMixin` and `ModelicaJacobianMixin`.

### Changed
- Updated global Jacobian evaluation to route provider-contributed Jacobian blocks through the analytic path and fall back to block-sparse finite differences when needed.

## [0.2.17] - 2026-04-06
### Added
- Added the `plan` CLI command for flowsheet validation, DOF analysis, and Mermaid diagram generation.
- Added `validate_flowsheet_dict` utility for validating flowsheet configurations from dictionaries.
- Added `pcl` optional dependency group containing `pint`.

### Modified
- Replaced the `validate` CLI command with the new `plan` command.

## [0.2.16] - 2026-04-05

### Added

- Added the `pf` command to be used interchangably and updated Readme.
- Changed provider behavior: No providers block means all units silently get `coolprop` (zero change for existing flowsheets).
- Added support for `"default_provider": "cantera"` where all units without an explicit "provider" key will use `cantera`.
- Changed `simulation.backend` default to `"scipy"` (was `"pyomo"` in schema default, now resolves to a scipy fallback in code).
- Updated dependencies: `ompython` moved from core dependencies to the `[modelica]` optional group; `fmpy` and `cantera` were added as new optional dependency groups.

## [0.2.15] - 2026-03-23

### Added

- Added validation for `friendly_material_mix_id` in flowsheet JSON, ensuring it is required and unique across all material mixes. This enhances data integrity and consistency in flowsheet definitions.
- Removed the `z` key from the `feed` stream in `closed-loop-chain.json`, as the composition is now defined via `material_mix: 1`. This eliminates redundancy and potential confusion in stream definitions.

## [0.2.12] - 2026-03-16

### Fixed

- Made material mandatory for all unit types. 

## [0.2.11] - 2026-03-16

### Fixed

- Updated `build_units` function to accomodate materials and material_mixes so that it can be processed. 

## [0.2.10] - 2026-03-16

### Added

- Added support for OpenMC material definitions, allowing users to define materials using OpenMC's format for use in simulations. We dont use OpenMC in the flow but this allows users to easily convert their OpenMC material definitions for use in Processforge, enhancing compatibility and ease of use for those familiar with OpenMC.

## [0.2.7] - 2026-03-02

### Added

- FMU export capability, the ability to generate a FMU output for a flowsheet.


## [0.2.6] - 2026-03-02

### Added

- A new metadata to the Zarr output to include the version of Processforge used for the simulation, aiding in reproducibility and tracking of results.



## [0.2.5] - 2026-03-01

### Removed

- Removed validation to a new [processforge-validation](https://www.github.com/urjanova/processforge-validation) repository, updated dependencies

## [0.2.4] - 2026-02-25

### Fixed

- Fixed a bug in the pump.py file when flowrate is 0.0, both power and mass_flow are zero, making dT = 0/0. Physically, zero flow means no heat exchange, so dT should be 0.0.

## [0.2.3] - 2026-02-25

### Removed

- Removed Upload logs to S3 and upload Zarr to S3 features to simplify codebase and focus on core simulation functionality.

## [0.2.2] - 2026-02-25

### Added

- Upload logs to S3 

## [0.2.1] - 2026-02-25

### Added

- Upload to S3 and set environment variables

## [0.2.0] - 2026-02-25

### Added

- Zarr support for storing simulation results, enabling efficient access and analysis of large datasets.
- Added support for CasADi backend for solving dynamic optimization problems, providing an alternative to Pyomo + IPOPT.

### Fixed
- Fixed a bug in the flowsheet diagram generation where certain unit types were not rendered correctly.

### Changed

- Made image generation optional to speed up simulations and reduce output size when not needed.
- Updated documentation to reflect changes in command-line interface and new features.

### Removed

- CSV / JSON output formats to simplify codebase and focus on Zarr for results storage.


[0.2.0]: https://github.com/urjanova/processforge/compare/v0.1.0...HEAD

[0.8.0]: https://github.com/urjanova/processforge/compare/v0.7.2...v0.8.0

[0.4.3]: https://github.com/urjanova/processforge/compare/v0.4.2...v0.4.3
[0.4.2]: https://github.com/urjanova/processforge/compare/v0.4.1...v0.4.2
[0.4.1]: https://github.com/urjanova/processforge/compare/v0.4.0...v0.4.1
[0.3.14]: https://github.com/urjanova/processforge/compare/v0.3.13...v0.3.14
[0.3.12]: https://github.com/urjanova/processforge/compare/v0.3.11...v0.3.12
