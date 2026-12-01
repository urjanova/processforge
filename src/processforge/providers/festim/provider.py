"""FESTIM provider — in-process hydrogen transport FEM solver."""
from __future__ import annotations

import os
from typing import TYPE_CHECKING

from loguru import logger

from processforge.providers.base_simulation_provider import BaseSimulationProvider
from processforge.providers.errors import ProviderNotAvailableError, classify_run_error, make_failed_output
from processforge.providers.registry import register_provider
from processforge.schemas.festim.festim_model import FestimModel
from processforge.types import EngineOutput, OutputProvenance

from .build_helpers import FestimBuildHelpers
from .metadata import summarize_effective_settings
from .result_extraction import extract_results
from .strategies import get_registered_sim_types

if TYPE_CHECKING:
    from processforge.types import FestimProviderConfig, FlowsheetConfig, MaterialDef, UnitConfig


class FestimProvider(BaseSimulationProvider):
    """In-process hydrogen transport provider backed by FESTIM."""

    def __init__(self):
        super().__init__()
        self._provider_output_dir: str = "outputs/festim"

    def initialize(
        self,
        provider_config: "FestimProviderConfig",
        flowsheet_config: "FlowsheetConfig",
    ) -> None:
        """Verify FESTIM is installed, store config, build material registry."""
        try:
            import festim  # noqa: F401
        except ImportError as exc:
            raise ProviderNotAvailableError(
                "FESTIM is not installed. Install with: pip install festim"
            ) from exc

        self._provider_output_dir = self._expand_output_dir(provider_config.output_dir)
        self._materials = dict(flowsheet_config.materials.items())

        self._initialized = True
        logger.info(
            f"FestimProvider initialized with {len(self._materials)} material(s). "
            f"Registered sim_types: {sorted(get_registered_sim_types())}"
        )

    def resolve_engine_version(self) -> "str | None":
        """Installed FESTIM version (``importlib.metadata`` / module attr)."""
        from ..engine_version import resolve_engine_version

        return resolve_engine_version("festim")

    @classmethod
    def override_spec(cls):
        """Inline override contract: provider-level output dir and unit-level
        ``FestimModel`` fields (merged into ``solver_config``)."""
        from processforge.engine_config import OverrideSpec

        return OverrideSpec(
            engine="festim",
            provider_keys={"output_dir"},
            unit_model=FestimModel,
        )

    @classmethod
    def validate_material(cls, mat_name: str, mat_def: "MaterialDef", unit_cfg) -> list:
        """Validate FESTIM-specific material properties."""
        errors = []
        extra = mat_def.extra or {}

        d0 = extra.get("D_0")
        if d0 is None:
            errors.append(
                f"Material '{mat_name}' is missing 'extra.D_0' "
                "(diffusion pre-exponential, required for FESTIM)."
            )
        elif not isinstance(d0, (int, float)):
            errors.append(
                f"Material '{mat_name}' 'extra.D_0' must be numeric, "
                f"got {type(d0).__name__}."
            )
        elif d0 <= 0:
            errors.append(
                f"Material '{mat_name}' 'extra.D_0' must be positive "
                f"(diffusion pre-exponential, m2 s-1), got {d0}."
            )

        ed = extra.get("E_D")
        if ed is None:
            errors.append(
                f"Material '{mat_name}' is missing 'extra.E_D' "
                "(diffusion activation energy, required for FESTIM)."
            )
        elif not isinstance(ed, (int, float)):
            errors.append(
                f"Material '{mat_name}' 'extra.E_D' must be numeric, "
                f"got {type(ed).__name__}."
            )
        elif ed < 0:
            errors.append(
                f"Material '{mat_name}' 'extra.E_D' must be non-negative "
                f"(activation energy, eV), got {ed}."
            )

        has_k = "K_S_0" in extra
        has_e = "E_K_S" in extra
        if has_k != has_e:
            errors.append(
                f"Material '{mat_name}' must define 'extra.K_S_0' and "
                "'extra.E_K_S' together."
            )

        return errors

    @classmethod
    def validate_unit_config(cls, unit_cfg: dict, flowsheet_config: dict) -> list:
        """Validate FESTIM-specific ``SolverUnit`` fields for one unit.

        Checks:
        1. ``sim_type`` is present and registered.
        2. ``solver_config`` validates against ``FestimModel`` — the single
           source of truth for the whole problem (mesh, subdomains, species,
           reactions, sources, boundary conditions, exports, settings,
           temperature).  Pydantic errors are reported per-location.
        3. Every material referenced by a volume subdomain exists in the
           flowsheet ``materials`` registry (the JSON schema cannot check
           this — materials live outside ``solver_config``).

        Returns:
            List of human-readable error strings (without unit prefix).
        """
        from pydantic import ValidationError as PydanticValidationError

        sim_type = unit_cfg.get("sim_type")
        if not sim_type:
            return ["uses a FESTIM provider but is missing 'sim_type'."]

        registry = get_registered_sim_types()
        if sim_type not in registry:
            return [
                (
                    f"has unknown FESTIM sim_type '{sim_type}'. "
                    f"Registered types: {sorted(registry)}"
                )
            ]

        sc = unit_cfg.get("solver_config") or {}
        if not sc:
            return [
                (
                    "solver_config is empty — define the FESTIM problem "
                    "(mesh, subdomains, species, …) in 'solver_config'."
                )
            ]

        try:
            festim_model = FestimModel.model_validate(sc)
        except PydanticValidationError as exc:
            return [
                f"{'solver_config.' + '.'.join(str(part) for part in err['loc']) if err['loc'] else 'solver_config'} — {err['msg']}"
                for err in exc.errors()
            ]
        except Exception as exc:  # noqa: BLE001
            return [f"solver_config failed FESTIM schema validation: {exc}"]

        # Material references must exist in the flowsheet materials registry.
        materials = flowsheet_config.get("materials", {})
        errors = []
        for vol in festim_model.subdomains.volume:
            if vol.material not in materials:
                errors.append(
                    f"volume subdomain id={vol.id} references unknown material "
                    f"'{vol.material}'. Available: {sorted(materials)}"
                )
        return errors

    def _resolve_and_check_pin(
        self, unit_config: "UnitConfig"
    ) -> "tuple[str | None, str | None]":
        """Resolve the runtime FESTIM version and validate the unit's pin.

        Returns ``(pinned_version, resolved_version)``.  Raises
        :class:`~processforge.engine_config.EngineConfigError` on an
        unsatisfied pin — defence-in-depth for direct provider use; the
        standard runner path validates pins earlier via
        ``prepare_engine_config``.
        """
        from processforge.engine_config import EngineConfigError
        from ..engine_version import version_matches

        pin = unit_config.engine_version
        resolved = self.resolve_engine_version()
        if pin is not None and not version_matches(resolved, pin):
            hint = (
                "Update the flowsheet pin or the provider runtime."
                if resolved
                else "The FESTIM runtime version could not be resolved "
                "(check that FESTIM is installed in the container/runtime)."
            )
            raise EngineConfigError(
                f"FestimProvider: FESTIM version pin '{pin}' is not satisfied "
                f"by resolved version '{resolved or 'unknown'}'. {hint}"
            )
        return pin, resolved

    def _run_metadata(
        self,
        festim_model: "FestimModel",
        pinned_version: "str | None",
        resolved_version: "str | None",
    ) -> dict:
        """Build the explicit FESTIM run-metadata block.

        Records the pinned version (if any), the resolved FESTIM version, and
        the effective mesh/time-stepping/solver settings actually used by the
        run (post ``festim_overrides`` merge).  Deliberately explicit — nothing
        is implied from the raw config.
        """
        return {
            "pinned_version": pinned_version,
            "resolved_version": resolved_version,
            "effective_settings": summarize_effective_settings(festim_model),
        }

    def run_simulation(
        self, unit_config: "UnitConfig", inlet: dict
    ) -> "EngineOutput":
        """Build and run a FESTIM simulation from a typed ``UnitConfig``."""
        if not self._initialized:
            raise RuntimeError(
                "FestimProvider has not been initialized — call initialize() first."
            )

        sim_type = unit_config.sim_type
        strategy_cls = get_registered_sim_types().get(sim_type)
        if strategy_cls is None:
            raise ValueError(
                f"FestimProvider: unknown sim_type '{sim_type}'. "
                f"Register with register_festim_sim_type(). "
                f"Built-in types: {sorted(get_registered_sim_types())}"
            )

        # Validate the version pin against the runtime *before* any engine
        # work (defence-in-depth; the runner validates earlier too).
        pinned_version, resolved_version = self._resolve_and_check_pin(unit_config)

        import festim

        festim_model = FestimModel.model_validate(unit_config.solver_config or {})
        festim_meta = self._run_metadata(
            festim_model, pinned_version, resolved_version
        )

        helpers = FestimBuildHelpers()
        materials_map: dict = {}
        for key, mdef in self._materials.items():
            materials_map[key] = helpers.build_material(festim, key, mdef)

        logger.info(
            f"FestimProvider: running sim_type='{sim_type}' "
            f"with strategy {strategy_cls.__name__}"
        )

        problem_kwargs = strategy_cls().build(
            festim, festim_model, materials_map, helpers
        )

        run_dir = self._resolve_run_dir()

        prev_cwd = os.getcwd()
        os.chdir(run_dir)
        try:
            problem = festim.HydrogenTransportProblem(**problem_kwargs)
            problem.initialise()
            problem.run()
            logger.info(f"FestimProvider: '{sim_type}' completed in '{run_dir}'")
        except Exception as exc:  # noqa: BLE001
            logger.exception(
                f"FestimProvider: '{sim_type}' failed in '{run_dir}': {exc}"
            )
            err = classify_run_error("festim", exc)
            failed = make_failed_output("festim", sim_type, run_dir, err)
            # Failed runs still record the explicit FESTIM metadata so
            # forensics can see the settings the attempt used.
            failed.diagnostics["festim"] = festim_meta
            failed.provenance = OutputProvenance(
                provider_version=resolved_version or "",
                solver_settings=dict(festim_meta["effective_settings"]),
            )
            return failed
        finally:
            os.chdir(prev_cwd)

        fields, artifacts, diagnostics = extract_results(
            problem_kwargs["exports"], run_dir
        )

        # Record the explicit FESTIM run metadata (versions + effective
        # settings) on the output so it lands in the manifest and Zarr
        # ``run_info`` — no implicit placeholders.
        merged_diagnostics = dict(diagnostics)
        merged_diagnostics["festim"] = festim_meta

        return EngineOutput(
            status="completed",
            engine="festim",
            sim_type=sim_type,
            fields=fields,
            artifacts=artifacts,
            diagnostics=merged_diagnostics,
            provenance=OutputProvenance(
                provider_version=resolved_version or "",
                solver_settings=dict(festim_meta["effective_settings"]),
            ),
            run_dir=str(run_dir),
        )


register_provider("festim", FestimProvider)
