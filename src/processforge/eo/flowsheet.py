"""EOFlowsheet: equation-oriented steady-state flowsheet solver."""
from __future__ import annotations

from copy import deepcopy
from typing import TYPE_CHECKING

import numpy as np
from loguru import logger

if TYPE_CHECKING:
    from ..providers.manager import ProviderMap

from .jacobian import GlobalJacobianManager
from .solver import EOSolver
from ..types import EngineOutput, SnapshotState
from ..utils.topology import get_inlets, get_outlets


class EOFlowsheet:
    """
    Equation-oriented steady-state flowsheet solver.

    Reads the same JSON config as ``Flowsheet``.  Assembles all unit equations
    and stream connections into a global ``F(x) = 0`` system and solves
    simultaneously via Newton-Raphson.

    Recycles are handled natively — no tear stream initialisation needed.

    Args:
        config: Validated flowsheet configuration dict.
        backend: Explicit EO solver override — ``"pyomo"``, ``"casadi"``,
                 or ``"scipy"``. When omitted, ``simulation.solver`` (then
                 ``simulation.default_solver``) selects the solver; both
                 fall back to ``"scipy"``.

    Raises:
        NotImplementedError: If the flowsheet contains a Tank unit (dynamic
            ODE units are not supported in steady-state EO mode).
    """

    def __init__(
        self,
        config: dict,
        backend: str | None = None,
        prepared=None,
    ) -> None:
        logger.info("Initializing EOFlowsheet")
        self.config = config
        self.source_config = config
        self._prepared = prepared
        # Resolve solver: explicit arg > simulation.solver > simulation.default_solver > "scipy"
        sim_cfg = config.get("simulation", {})
        self.backend = (
            backend
            or sim_cfg.get("solver")
            or sim_cfg.get("default_solver", "scipy")
        )
        self._unit_objects: dict = {}
        self._provider_map: ProviderMap | None = None
        self.solver_tol: float = 1e-6
        self.solver_max_iter: int = 50
        # Populated by :meth:`_build` once the engine configuration is prepared.
        self.effective_config = (
            prepared.effective_config if prepared is not None else config
        )
        self.engine_versions: dict = (
            prepared.engine_versions if prepared is not None else {}
        )
        self.applied_overrides: list = (
            prepared.applied_overrides if prepared is not None else []
        )

    def set_run_context(self, run_id: str | None = None, flowsheet_hash: str | None = None) -> None:
        """Store run-level metadata so containerized providers can tag artifacts."""
        from processforge.types import RunContext

        self._run_context = RunContext(run_id=run_id, flowsheet_hash=flowsheet_hash)

    # ------------------------------------------------------------------
    # Public API
    # ------------------------------------------------------------------

    def run(self) -> dict:
        """
        Build and solve the EO system.

        After this method returns, ``self.x0`` holds the initial-guess vector
        and ``self.var_names`` holds a human-readable label for each element —
        both can be passed directly to
        :func:`processforge.provenance.build_run_info` for reproducibility.

        Returns:
            Stream result dict in the same format as ``Flowsheet.run()``:
            ``{stream_name: {"T": ..., "P": ..., "flowrate": ..., "z": {...}}}``
        """
        from processforge.providers.manager import apply_run_context, teardown_providers
        manager = self._build()
        apply_run_context(self._provider_map, getattr(self, "_run_context", None))
        self.engine_outputs: dict = {}
        try:
            x0 = self._warm_start(manager)
            self.x0: "np.ndarray" = x0.copy()
            self.var_names: list[str] = self._build_var_names(manager)
            solver = EOSolver(
                backend=self.backend,
                tol=getattr(self, "solver_tol", 1e-6),
                max_iter=getattr(self, "solver_max_iter", 50),
            )
            x_sol, converged, stats = solver.solve(manager, x0)
            self.x_converged = x_sol
            self.converged = converged
            self.solver_stats = stats
            if not converged:
                logger.warning("EOFlowsheet: solver did not fully converge.")
                from .solver import compute_residual_breakdown
                try:
                    self.residual_breakdown = compute_residual_breakdown(
                        manager, x_sol, self.var_names
                    )
                except Exception:  # noqa: BLE001
                    self.residual_breakdown = []
            results = self.assemble_from_solution(manager, x_sol, converged, stats)

            logger.info("EOFlowsheet: simulation complete.")
            return results
        finally:
            teardown_providers(self._provider_map)

    def assemble_from_solution(
        self,
        manager: "GlobalJacobianManager",
        x_sol: "np.ndarray",
        converged: bool,
        stats: dict,
    ) -> dict:
        """Populate run outputs from an already-computed solution vector.

        Used both by :meth:`run` (after the Newton solve) and by callers such as
        the homotopy fallback in ``pf apply``, where a solved ``x`` is produced
        externally and must be turned into the same standardized ``results`` that
        :meth:`run` would have returned. This keeps the post-solve assembly in
        exactly one place.

        Args:
            manager: The live Jacobian manager used to build ``x_sol``.
            x_sol: The converged (or best-effort) solution vector.
            converged: Whether the solve was judged converged.
            stats: Solver statistics dict (e.g. ``final_norm``, ``iterations``).

        Returns:
            The stream/unit result dict (also stored on ``self.results``).
        """
        self.x_converged = x_sol
        self.converged = converged
        self.solver_stats = stats

        results = manager.extract_results(x_sol)

        # Run standalone SolverUnit instances (no inlet/outlet streams —
        # they delegate entirely to their provider's run_simulation()).
        from processforge.units.solver_unit import SolverUnit

        self.engine_outputs = {}
        for unit_name, unit in self._unit_objects.items():
            if isinstance(unit, SolverUnit):
                logger.info(f"EOFlowsheet: running standalone SolverUnit '{unit_name}'")
                unit_result = unit._run_impl({})
                results[unit_name] = unit_result
                self.engine_outputs[unit_name] = unit_result

        self.results = results
        return results

    # ------------------------------------------------------------------
    # Standardized output collection
    # ------------------------------------------------------------------
    def _thermo_provider(self):
        """Return the first provider capable of stream thermo properties."""
        provider_map = getattr(self, "_provider_map", None) or {}
        for provider in provider_map.values():
            name = type(provider).__name__
            if "Container" in name:
                continue
            if callable(getattr(provider, "get_thermo_properties", None)):
                return provider
        return None

    def collect_outputs(self, run_id: str, mode: str, flowsheet_name: str, provenance: dict | None = None):
        """Assemble a :class:`RunManifest` from this run's results."""
        from ..output_collector import build_run_manifest

        stream_results = {
            k: v for k, v in getattr(self, "results", {}).items()
            if not isinstance(v, EngineOutput)
        }
        return build_run_manifest(
            run_id=run_id,
            mode=mode,
            flowsheet_name=flowsheet_name,
            provenance=provenance or {},
            engine_outputs=getattr(self, "engine_outputs", {}),
            stream_results=stream_results,
            thermo_provider=self._thermo_provider(),
        )

    # ------------------------------------------------------------------
    # Build phase
    # ------------------------------------------------------------------

    def _build(self) -> GlobalJacobianManager:
        """Parse config, build units, register everything with the manager."""
        from processforge.engine_config import ensure_prepared

        effective_config, shared = ensure_prepared(
            self.source_config, self._prepared
        )
        self._prepared = shared
        self.effective_config = effective_config
        self.engine_versions = shared.engine_versions
        self.applied_overrides = shared.applied_overrides
        # The EO system is assembled from the effective configuration
        # (simulation intent + matching inline overrides).
        self.config = effective_config

        self._check_no_tank()
        self._check_provider_backend_compat()

        from processforge.providers.manager import build_provider_map
        from processforge.types import FlowsheetConfig
        flowsheet_cfg = FlowsheetConfig.from_dict(effective_config)
        self._provider_map = build_provider_map(
            flowsheet_cfg.providers, flowsheet_cfg, shared=shared
        )

        components = self._collect_components()
        logger.info(f"EOFlowsheet: components = {components}")

        manager = GlobalJacobianManager(components)

        # Register feed streams (boundary conditions)
        for name, stream_dict in self.config["streams"].items():
            manager.register_feed(name, stream_dict)

        # Build unit objects and register them
        self._unit_objects = self._build_units(self._provider_map)
        for unit_name, unit in self._unit_objects.items():
            unit_cfg = self.config["units"][unit_name]
            inlet_names = get_inlets(unit_cfg)
            outlet_names = get_outlets(unit_cfg)
            manager.register_unit(unit, inlet_names, outlet_names, unit_cfg)
            logger.debug(
                f"Registered unit '{unit_name}': "
                f"inlets={inlet_names} outlets={outlet_names}"
            )

        return manager

    def _build_units(self, provider_map: ProviderMap | None = None) -> dict:
        """Instantiate unit objects using the shared registry."""
        from ..flowsheet import _build_unit, _merge_provider_types
        _merge_provider_types(provider_map)

        units = {}
        for unit_name, unit_cfg in self.config["units"].items():
            units[unit_name] = _build_unit(unit_name, unit_cfg, provider_map)
            logger.info(f"Built unit '{unit_name}' ({unit_cfg['type']})")
        return units

    def _check_provider_backend_compat(self) -> None:
        """Raise if a Cantera provider is used with a symbolic EO backend.

        Cantera thermo calls return Python floats and are not symbolically
        differentiable.  They cannot be used with Pyomo or CasADi backends.
        """
        providers_cfg = self.config.get("providers", {})
        has_cantera = any(
            p.get("type") == "cantera" for p in providers_cfg.values()
        )
        if has_cantera and self.backend in ("pyomo", "casadi"):
            raise NotImplementedError(
                f"CanteraProvider is not compatible with backend='{self.backend}'. "
                "Cantera thermo calls are not symbolically differentiable. "
                "Use solver='scipy' (or omit 'solver' — it defaults to 'scipy')."
            )

    def _check_no_tank(self) -> None:
        """Raise if any Tank unit is present (dynamic units not EO-compatible)."""
        tank_units = [
            n for n, cfg in self.config["units"].items()
            if cfg.get("type") == "Tank"
        ]
        if tank_units:
            raise NotImplementedError(
                f"EOFlowsheet does not support Tank units: {tank_units}. "
                "Tank requires ODE/DAE integration. "
                "Use mode='dynamic' for flowsheets containing Tank units."
            )

    def _collect_components(self) -> list[str]:
        """
        Return sorted list of all component names found anywhere in the config.
        """
        comps: set[str] = set()
        for stream in self.config["streams"].values():
            comps.update(stream.get("z", {}).keys())
        return sorted(comps)

    # ------------------------------------------------------------------
    # Provenance helpers
    # ------------------------------------------------------------------

    def _build_var_names(self, manager: "GlobalJacobianManager") -> list[str]:
        """Return a human-readable label for every scalar in the x vector.

        Variable order mirrors ``GlobalJacobianManager`` layout:
        ``T``, ``P``, ``flowrate``, then one entry per component ``z_<comp>``
        for each registered stream in registration order.
        """
        suffixes = ["T", "P", "flowrate"] + [
            f"z_{c}" for c in manager.components
        ]
        names: list[str] = []
        for stream_name in manager._streams:
            for suffix in suffixes:
                names.append(f"{stream_name}/{suffix}")
        return names

    # ------------------------------------------------------------------
    # Warm-start
    # ------------------------------------------------------------------

    def _warm_start(self, manager: GlobalJacobianManager) -> "import numpy; numpy.ndarray":
        """
        Build initial guess x0 by one forward SM pass (no iteration).

        Feed stream values are propagated through the processing order
        (skipping back-edges / cycle streams).  Unresolved streams default
        to the first feed stream's values.
        """
        import numpy as np

        stream_vals: dict[str, dict] = {}

        # Check if saved_state provides a warm start
        state: SnapshotState | dict | None = getattr(self, "saved_state", None)
        if isinstance(state, SnapshotState):
            saved_x = np.asarray(state.x, dtype=float)
            saved_var_names = state.var_names
            snapshot_id = state.snapshot_id or "?"
            current_var_names = self._build_var_names(manager)
            if len(saved_x) == manager.n_vars and saved_var_names == current_var_names:
                logger.info(
                    f"Warm-start: using saved x from snapshot "
                    f"'{snapshot_id}' (n={len(saved_x)})."
                )
                return saved_x
            logger.warning(
                f"Warm-start: snapshot has {len(saved_x)} vars, "
                f"current system has {manager.n_vars}. "
                "Variable layout changed — using forward-pass guess."
            )
        elif isinstance(state, dict):
            state_x = state.get("x")
            if state_x is not None:
                saved_x = np.asarray(state_x, dtype=float)
                saved_var_names = state.get("var_names", [])
                snapshot_id = state.get("snapshot_id", "?")
                current_var_names = self._build_var_names(manager)
                if len(saved_x) == manager.n_vars and saved_var_names == current_var_names:
                    logger.info(
                        f"Warm-start: using saved x from snapshot "
                        f"'{snapshot_id}' (n={len(saved_x)})."
                    )
                    return saved_x
                logger.warning(
                    f"Warm-start: snapshot has {len(saved_x)} vars, "
                    f"current system has {manager.n_vars}. "
                    "Variable layout changed — using forward-pass guess."
                )

        # Seed with feed streams
        for name, feed in self.config["streams"].items():
            stream_vals[name] = deepcopy(feed)

        default_feed = deepcopy(next(iter(self.config["streams"].values()), None))

        # One forward pass in config order (no topological sort needed for warm start)
        for unit_name, unit_cfg in self.config["units"].items():
            unit = self._unit_objects[unit_name]
            inlet_names = get_inlets(unit_cfg)
            outlet_names = get_outlets(unit_cfg)

            # Skip if any inlet is not yet available
            if not all(n in stream_vals for n in inlet_names):
                continue

            inlet_snapshot = self._merge_inlets(stream_vals, inlet_names)

            try:
                if unit_cfg.get("type") == "Heater":
                    # Heater.run() takes full streams dict
                    tmp = {unit.inlet: inlet_snapshot}
                    result = unit.run(tmp)
                    stream_vals[outlet_names[0]] = result[unit.outlet]
                elif unit_cfg.get("type") == "Flash":
                    # Flash.run() takes full streams dict, produces 2 outlets
                    tmp = {unit.inlet: inlet_snapshot}
                    result = unit.run(tmp)
                    if len(outlet_names) >= 2:
                        stream_vals[outlet_names[0]] = result.get(unit.out_liq, {})
                        stream_vals[outlet_names[1]] = result.get(unit.out_vap, {})
                else:
                    out = unit.run(inlet_snapshot)
                    if outlet_names:
                        stream_vals[outlet_names[0]] = out
            except Exception as exc:  # noqa: BLE001
                logger.debug(
                    f"Warm-start: unit '{unit_name}' failed ({exc}); "
                    "using feed defaults."
                )

        # Fill any unresolved streams with defaults
        for name in manager._streams:
            if name not in stream_vals and default_feed is not None:
                stream_vals[name] = deepcopy(default_feed)

        return manager.get_x0(stream_vals)

    @staticmethod
    def _merge_inlets(stream_vals: dict, inlet_names: list[str]) -> dict:
        """Flow-weighted merge of multiple inlet stream dicts."""
        if len(inlet_names) == 1:
            return deepcopy(stream_vals[inlet_names[0]])

        merged: dict = {"T": 0.0, "P": 0.0, "flowrate": 0.0, "z": {}}
        total_f = 0.0
        for name in inlet_names:
            s = stream_vals.get(name, {})
            f = s.get("flowrate", 0.0)
            total_f += f
            merged["T"] += s.get("T", 298.15) * f
            merged["P"] += s.get("P", 101325.0) * f
            for c, frac in s.get("z", {}).items():
                merged["z"][c] = merged["z"].get(c, 0.0) + frac * f

        if total_f > 1e-20:
            merged["T"] /= total_f
            merged["P"] /= total_f
            for c in merged["z"]:
                merged["z"][c] /= total_f
        merged["flowrate"] = total_f
        return merged
