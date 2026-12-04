from __future__ import annotations

from typing import TYPE_CHECKING

from loguru import logger
import numpy as np
from copy import deepcopy

if TYPE_CHECKING:
    from .providers.manager import ProviderMap

from .providers.manager import apply_run_context, build_provider_map, teardown_providers
from .types import EngineOutput, FlowsheetConfig, MergedInletTimeseries, StreamTimeseries
from .solver import Solver
from .providers.manager import UnitProviderConfig
from .units.registry import get_unit_class
from .units.tank import TANK_CP_FALLBACK, gas_cushion_moles, gas_cushion_pressure
from .hydraulic_network import build_hydraulic_network

_UNIT_META_KEYS = {"type", "in", "out", "material", "material_mix", "provider"}
_DEFAULT_T = 298.15
_DEFAULT_P = 101325.0


def _is_control_key(key: str) -> bool:
    """True for keys that carry the override contract rather than unit intent.

    ``engine_version`` / ``version`` pins and every ``overrides`` /
    ``<engine>_overrides`` block are consumed by the engine-config
    preparation layer and must never reach a unit constructor.
    """
    from .engine_config import is_override_key

    return key in ("engine_version", "version") or is_override_key(key)


def _build_unit(unit_name, unit_config, provider_map):
    """Instantiate a single unit from its config dict."""
    unit_type = unit_config["type"]
    unit_class = get_unit_class(unit_type)
    if not unit_class:
        logger.error(f"Unknown unit type: {unit_type}")
        raise ValueError(f"Unknown unit type: {unit_type}")
    unit = unit_class(
        unit_name,
        **{
            k: v
            for k, v in unit_config.items()
            if k not in _UNIT_META_KEYS and not _is_control_key(k)
        },
    )
    if "material" in unit_config:
        unit.material = unit_config["material"]
    if "material_mix" in unit_config:
        unit.material_mix = unit_config["material_mix"]
    if provider_map:
        unit._provider = provider_map.resolve(UnitProviderConfig(**unit_config))
    return unit


def _merge_provider_types(provider_map):
    """Register any extra unit types contributed by active providers."""
    if not provider_map:
        return
    for provider in provider_map.values():
        extra = getattr(provider, "unit_types", {})
        if extra:
            from .units.registry import register_unit
            for name, cls in extra.items():
                register_unit(name, cls)


class Flowsheet:
    """
    A class to represent and simulate a process flowsheet.
    The Flowsheet class manages units and streams for process simulations,
    supporting both steady-state and dynamic modes. It builds units from
    a configuration, runs simulations, and stores results.
    Attributes:
        config (dict): Configuration dictionary containing simulation settings,
                       units, and streams.
        units (dict): Dictionary of instantiated unit objects, keyed by name.
        streams (dict): Dictionary of stream data (initially empty).
        results (dict): Dictionary of simulation results, populated after running.
    """

    """
    Initializes the Flowsheet with the given configuration.
    Args:
        config (dict): Configuration dictionary including units, streams,
                        and simulation settings.
    """
    """
    Builds unit objects from the configuration.
    Iterates through the units in the config, instantiates the appropriate
    unit classes (e.g., Pump, Valve, etc.), and stores them in self.units.
    Raises:
        ValueError: If an unknown unit type is encountered.
    """
    """
    Starts the simulation based on the mode specified in the config.
    Builds units, determines the simulation mode (steady or dynamic),
    and calls the appropriate run method.
    Returns:
        dict: Simulation results.
    """
    """
    Runs a steady-state simulation.
    Processes each unit sequentially, updating stream results based on
    inlet conditions.
    Returns:
        dict: Dictionary of stream results after steady-state simulation.
    """
    """
    Runs a dynamic simulation.
    Simulates over time for dynamic units like Tank, using a solver.
    Assumes a simple 1-tank system for now.
    Args:
        solver: The solver object used for dynamic simulation.
    Returns:
        dict: Dictionary of stream results after dynamic simulation,
                including time-series data for dynamic units.
    """

    def __init__(self, config, prepared=None):
        logger.info("Initializing Flowsheet")
        self.config = config
        self.source_config = config
        self._prepared = prepared
        self.units = {}
        self.streams = {}
        self.tear_streams = set()
        self.has_recycles = False
        self._hydraulic_network = None
        self._tank_outlet_streams = {}
        # Populated by :meth:`run` once the engine configuration is prepared.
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

    def build_units(self, provider_map: ProviderMap | None = None):
        logger.info("Building units")
        _merge_provider_types(provider_map=provider_map)
        self.units = {
            name: _build_unit(name, cfg, provider_map)
            for name, cfg in self.config["units"].items()
        }
        for name, unit in self.units.items():
            logger.info(f"Built unit {name} of type {self.config['units'][name]['type']}")

    def _get_unit_inlets(self, unit_name):
        """Get inlet stream(s) for a unit, handling both single and multiple inlets."""
        inlet = self.config["units"][unit_name].get("in")
        if isinstance(inlet, list):
            return inlet
        return [inlet] if inlet else []

    def _get_unit_outlets(self, unit_name):
        """Get all output streams for a unit."""
        cfg = self.config["units"][unit_name]
        outlets = []
        if "out" in cfg:
            out = cfg["out"]
            if isinstance(out, list):
                outlets.extend(out)
            else:
                outlets.append(out)
        if "retentate_out" in cfg:
            outlets.append(cfg["retentate_out"])
        if "permeate_out" in cfg:
            outlets.append(cfg["permeate_out"])
        # Add other potential outlet keys here
        return outlets

    def _detect_cycles_and_tear_streams(self):
        """
        Detects cycles in the flowsheet graph and identifies tear streams.
        Uses DFS to find back-edges (cycles). For each cycle found, selects a tear stream,
        preferring streams that enter Tank units (since Tanks provide holdup for stability).
        
        Returns:
            tuple: (has_cycles: bool, tear_streams: set, cycles: list of lists)
        """
        # Build graph: stream -> producing unit, unit -> output stream
        stream_producers = {}
        for unit_name in self.config["units"]:
            for out_stream in self._get_unit_outlets(unit_name):
                stream_producers[out_stream] = unit_name
        
        # Build adjacency: unit -> list of downstream units
        adj = {unit_name: [] for unit_name in self.units}
        for unit_name, unit_config in self.config["units"].items():
            inlets = self._get_unit_inlets(unit_name)
            for inlet_stream in inlets:
                if inlet_stream in stream_producers:
                    producer = stream_producers[inlet_stream]
                    if producer != unit_name:  # Avoid self-loops
                        adj[producer].append((unit_name, inlet_stream))
        
        # DFS to find cycles
        WHITE, GRAY, BLACK = 0, 1, 2
        color = {u: WHITE for u in self.units}
        parent = {u: None for u in self.units}
        cycles = []
        back_edges = []  # (from_unit, to_unit, stream_name)
        
        def dfs(u, path):
            color[u] = GRAY
            path.append(u)
            for v, stream in adj[u]:
                if color[v] == GRAY:
                    # Found a back-edge (cycle)
                    cycle_start = path.index(v)
                    cycle = path[cycle_start:] + [v]
                    cycles.append(cycle)
                    back_edges.append((u, v, stream))
                elif color[v] == WHITE:
                    parent[v] = u
                    dfs(v, path)
            path.pop()
            color[u] = BLACK
        
        for unit in self.units:
            if color[unit] == WHITE:
                dfs(unit, [])
        
        if not cycles:
            return False, set(), []
        
        # Select tear streams - prefer streams entering Tanks
        tear_streams = set()
        for from_unit, to_unit, stream in back_edges:
            tear_streams.add(stream)
            logger.info(f"Identified tear stream: '{stream}' (from {from_unit} to {to_unit})")
        
        return True, tear_streams, cycles

    def run(self):
        """
        In steady-state mode, the simulation models the system at equilibrium, where process variables (such as flows, pressures, and temperatures) are assumed to be constant over time, focusing on the long-term behavior without considering transients or time-dependent changes.
        In dynamic mode, the simulation accounts for time-dependent changes, modeling how the system evolves over time, including transients, start-ups, shut-downs, and responses to disturbances, providing a more comprehensive view of process dynamics.
        Runs the simulation based on the configured mode. This method initializes the simulation by building the units, determines the simulation mode from the configuration (defaulting to 'steady' if not specified), and executes either a dynamic or steady-state simulation accordingly.
        Returns:
            The result of the simulation run, which depends on the mode:
            - For dynamic mode: the output of self.run_dynamic(solver).
            - For steady mode: the output of self.run_steady().

        Example of difference between modes:


        Consider a tank filling with liquid from a pump and discharging through an outlet. In steady-state mode, the simulation calculates the final equilibrium level and flow rates once the system stabilizes, ignoring the time it takes to fill and the transients. In dynamic mode, it simulates the level rising and falling over time, showing how the tank level changes gradually in response to inflow and outflow until it reaches a steady value, capturing transients like initial surges or responses to flow changes.
        """

        logger.info("Starting simulation")
        from .engine_config import ensure_prepared

        effective_config, shared = ensure_prepared(self.source_config, self._prepared)
        self._prepared = shared
        self.effective_config = effective_config
        self.engine_versions = shared.engine_versions
        self.applied_overrides = shared.applied_overrides
        # The simulation runs on the effective configuration (intent + the
        # inline overrides that applied to this run).
        self.config = effective_config

        flowsheet_cfg = FlowsheetConfig.from_dict(effective_config)
        provider_map = build_provider_map(
            providers_config=flowsheet_cfg.providers,
            flowsheet_config=flowsheet_cfg,
            shared=shared,
        )
        self._provider_map = provider_map
        apply_run_context(provider_map, getattr(self, "_run_context", None))
        self.engine_outputs: dict = {}
        try:
            self.build_units(provider_map=provider_map)
            mode = self.config.get("simulation", {}).get("mode", "steady")
            logger.info(f"Simulation mode: {mode}")
            solver = Solver()
            return self.run_dynamic(solver) if mode == "dynamic" else self.run_steady()
        finally:
            teardown_providers(provider_map)

    def run_steady(self):
        """
        Runs a steady-state simulation for the flowsheet.
        This method initializes the results dictionary with the configured streams,
        then iterates through each unit in the flowsheet. For flowsheets with recycles
        or cross-engine couplings, it uses iterative convergence with optional
        Wegstein acceleration.
        Returns:
            dict: A dictionary containing the updated stream results after simulation.
        """
        logger.info("Running steady-state simulation")

        if self._hydraulics_enabled():
            return self._run_steady_hydraulic()

        # Determine processing order (this also detects recycles)
        processing_order = self._get_processing_order()

        self.has_couplings = any(
            isinstance(u.get("inputs"), dict) and u.get("inputs")
            for u in self.config.get("units", {}).values()
        )

        if self.has_recycles or self.has_couplings:
            return self._run_steady_iterative(processing_order)

        # Simple sequential processing for non-recycle, non-coupled flowsheets
        results = {k: deepcopy(v) for k, v in self.config["streams"].items()}
        for unit_name in processing_order:
            unit = self.units[unit_name]
            cfg = self.config["units"][unit_name]
            inlet = self._get_merged_inlet(results, cfg)
            unit_out = unit.run(inlet)
            if isinstance(unit_out, EngineOutput):
                self.engine_outputs[unit_name] = unit_out
            if "out" in cfg:
                out_val = cfg["out"]
                if isinstance(out_val, list):
                    for stream_name in out_val:
                        results[stream_name] = unit_out
                else:
                    results[out_val] = unit_out
            else:
                for out_key in ["retentate_out", "permeate_out"]:
                    if out_key in cfg and out_key in unit_out:
                        results[cfg[out_key]] = unit_out[out_key]
            logger.debug(f"Processed unit {unit_name}")
        self.results = results
        logger.info("Steady-state simulation completed")
        return results

    # ------------------------------------------------------------------
    # Standardized output collection
    # ------------------------------------------------------------------
    def _thermo_provider(self, stream_name: Optional[str] = None):
        """Return the thermo provider for a given stream.

        If *stream_name* is provided, the provider is selected from the
        stream's ``thermo_provider`` (if declared) or the producing unit's
        ``thermo_provider``.  Otherwise the run-level default is used.

        Returns:
            The selected :class:`AbstractProvider` or ``None`` if no provider
            is configured and the run-level default is unavailable.
        """
        provider_map = getattr(self, "_provider_map", None)
        if provider_map is None:
            return None

        # If a stream name is given, try to find its producing unit and use
        # that unit's thermo_provider, then fall back to run defaults.
        if stream_name is not None:
            # Look up which unit produces this stream
            for unit_name, unit_cfg in self.config["units"].items():
                out = unit_cfg.get("out")
                if isinstance(out, list):
                    if stream_name in out:
                        unit = self.units[unit_name]
                        ucfg = UnitProviderConfig(**{k: v for k, v in unit_cfg.items() if k not in _UNIT_META_KEYS})
                        return provider_map.thermo_resolve(ucfg)
                elif out == stream_name:
                    unit = self.units[unit_name]
                    ucfg = UnitProviderConfig(**{k: v for k, v in unit_cfg.items() if k not in _UNIT_META_KEYS})
                    return provider_map.thermo_resolve(ucfg)

        # Fall back to run-level default
        return provider_map._thermo_default

    def collect_outputs(self, run_id: str, mode: str, flowsheet_name: str, provenance: dict | None = None):
        """Assemble a :class:`RunManifest` from this run's results.

        Combines solver-unit :class:`EngineOutput` objects with stream thermo
        :class:`StreamOutput` records into the canonical, unit-aware store
        entry consumed by :class:`ProcessStateArchive`.
        """
        from .output_collector import build_run_manifest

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
            # Pass the run-level default; per-stream selection happens in
            # _register_stream via _thermo_provider(stream_name=...).
            thermo_provider=self._thermo_provider(),
        )

    @staticmethod
    def _flow_weighted_merge_streams(streams: list[dict]) -> dict:
        """Flow-weighted merge of single-timestep stream dicts into one.

        Computes total flowrate as the sum, and flow-weighted averages for
        temperature, pressure, and mole fractions.
        """
        merged: dict = {"T": 0.0, "P": 0.0, "flowrate": 0.0, "z": {}}
        total_flow = 0.0

        for stream in streams:
            flow = stream.get("flowrate", 0.0)
            total_flow += flow
            merged["T"] += stream.get("T", _DEFAULT_T) * flow
            merged["P"] += stream.get("P", _DEFAULT_P) * flow
            for comp, frac in stream.get("z", {}).items():
                merged["z"].setdefault(comp, 0.0)
                merged["z"][comp] += frac * flow

        if total_flow > 0:
            merged["T"] /= total_flow
            merged["P"] /= total_flow
            for comp in merged["z"]:
                merged["z"][comp] /= total_flow

        merged["flowrate"] = total_flow
        return merged

    def _get_merged_inlet(self, results: dict, unit_cfg: dict) -> dict:
        """Get the inlet stream for a unit, merging multiple inlets if needed."""
        inlets = unit_cfg.get("in")
        if not inlets:
            return {}
        if isinstance(inlets, str):
            return results.get(inlets, {})
        return self._flow_weighted_merge_streams(
            [results.get(name, {}) for name in inlets]
        )

    def _register_stream(self, store, stream_name: str, stream_dict: dict) -> None:
        """Register a stream's scalars (and thermo fields) into the coupling store."""
        store.register_stream(stream_name, stream_dict)
        try:
            from .output_collector import collect_stream_outputs

            # Use the stream's producing unit's thermo_provider, or the run default.
            tp = self._thermo_provider(stream_name=stream_name)
            if tp is not None:
                so = collect_stream_outputs(tp, {stream_name: stream_dict})
                for _name, s_out in so.items():
                    for f in s_out.fields:
                        store.register(stream_name, f.name, f.quantity)
        except Exception:  # noqa: BLE001
            # Thermo enrichment is best-effort; never block coupling on it.
            pass

    def _run_steady_iterative(self, processing_order):
        """
        Runs steady-state simulation with iterative convergence.

        Convergence is checked jointly on (a) recycle tear-stream properties
        and (b) cross-engine coupling parameters (when ``has_couplings``).  The
        latter resolve one solver unit's output field into another's input via
        the :mod:`processforge.coupling` resolver, with unit conversion.

        Uses iterative sequential modular approach with Wegstein acceleration
        for tear streams.

        Args:
            processing_order: List of unit names in processing order.

        Returns:
            dict: Converged stream results.
        """
        logger.info("Running steady-state simulation with iterative convergence")
        from .coupling import ParameterStore, CouplingResolver, CouplingError

        max_iter = 100 if self.has_recycles else 30
        tear_tolerance = 1e-6
        coupling_tolerance = 1e-3
        coupling_units = (
            {
                name: cfg["inputs"]
                for name, cfg in self.config.get("units", {}).items()
                if isinstance(cfg.get("inputs"), dict) and cfg["inputs"]
            }
            if self.has_couplings
            else {}
        )
        store = ParameterStore()

        # Initialize results with feed streams
        results = {k: deepcopy(v) for k, v in self.config["streams"].items()}

        # Auto-initialize tear streams from the first available feed stream
        default_stream = None
        if self.tear_streams and self.config.get("streams"):
            try:
                default_stream = deepcopy(next(iter(self.config["streams"].values())))
            except StopIteration:
                default_stream = None
        for stream_name in self.tear_streams:
            if stream_name not in results:
                results[stream_name] = deepcopy(default_stream)
                logger.debug(f"Auto-initialized tear stream '{stream_name}' from feed values")

        # Seed the coupling store with feed/initial streams so downstream units
        # may reference them (e.g. a CoolProp stream temperature).
        for sname, sdict in results.items():
            if isinstance(sdict, dict):
                self._register_stream(store, sname, sdict)

        # Wegstein acceleration storage
        wegstein_prev = {}  # Previous iteration values for each tear stream property
        wegstein_prev2 = {}  # Two iterations ago

        prev_injected: dict = {}  # (unit, path) -> resolved scalar from last iter
        converged = False
        for iteration in range(max_iter):
            # Store old tear stream values for convergence check.
            # Manual copy avoids deepcopy overhead on large composition dicts.
            old_tear_values = {}
            for stream in self.tear_streams:
                if stream in results:
                    s = results[stream]
                    old_tear_values[stream] = {
                        "T": s["T"],
                        "P": s["P"],
                        "flowrate": s["flowrate"],
                        "z": dict(s.get("z", {})),
                    }
            
            # Process all units in order
            injected_all: dict = {}
            for unit_name in processing_order:
                unit = self.units[unit_name]
                cfg = self.config["units"][unit_name]
                inlet = self._get_merged_inlet(results, cfg)

                # Resolve cross-engine coupling inputs for this unit.
                overrides = {}
                if self.has_couplings and unit_name in coupling_units:
                    resolver = CouplingResolver(store)
                    try:
                        overrides, injected = resolver.build_overrides(
                            cfg["inputs"]
                        )
                        for path, val in injected.items():
                            injected_all[(unit_name, path)] = val
                    except CouplingError as exc:
                        logger.error(
                            f"Coupling resolution failed for unit '{unit_name}': {exc}"
                        )

                unit_out = unit.run(inlet, overrides=overrides)
                if isinstance(unit_out, EngineOutput):
                    self.engine_outputs[unit_name] = unit_out
                    store.register_unit(unit_name, unit_out)
                if "out" in cfg:
                    out_val = cfg["out"]
                    if isinstance(out_val, list):
                        for stream_name in out_val:
                            results[stream_name] = unit_out
                    else:
                        results[out_val] = unit_out
                else:
                    for out_key in ["retentate_out", "permeate_out"]:
                        if out_key in cfg and out_key in unit_out:
                            results[cfg[out_key]] = unit_out[out_key]

                # Register any produced streams into the coupling store.
                if "out" in cfg:
                    out_val = cfg["out"]
                    targets = out_val if isinstance(out_val, list) else [out_val]
                    for stream_name in targets:
                        sdict = results.get(stream_name)
                        if isinstance(sdict, dict):
                            self._register_stream(store, stream_name, sdict)
            
            # Check convergence on tear streams
            max_error = 0.0
            for stream_name in self.tear_streams:
                if stream_name not in results or stream_name not in old_tear_values:
                    continue
                    
                new_val = results[stream_name]
                old_val = old_tear_values[stream_name]
                
                # Compare flowrate, T, P
                for prop in ["flowrate", "T", "P"]:
                    if prop in new_val and prop in old_val:
                        old_p = old_val[prop]
                        new_p = new_val[prop]
                        if abs(old_p) > 1e-10:
                            error = abs(new_p - old_p) / abs(old_p)
                        else:
                            error = abs(new_p - old_p)
                        max_error = max(max_error, error)
                
                # Compare compositions
                if "z" in new_val and "z" in old_val:
                    for comp in new_val["z"]:
                        if comp in old_val["z"]:
                            old_z = old_val["z"][comp]
                            new_z = new_val["z"][comp]
                            if abs(old_z) > 1e-10:
                                error = abs(new_z - old_z) / abs(old_z)
                            else:
                                error = abs(new_z - old_z)
                            max_error = max(max_error, error)
            
            # Coupling convergence: compare resolved scalars to last iteration.
            coupling_error = 0.0
            if self.has_couplings and iteration > 0:
                for (u, path), val in injected_all.items():
                    prev = prev_injected.get((u, path))
                    if prev is None:
                        continue
                    denom = abs(prev) if abs(prev) > 1e-12 else 1.0
                    coupling_error = max(coupling_error, abs(val - prev) / denom)
            if self.has_couplings and iteration == 0:
                coupling_error = float("inf")  # force at least one more pass

            logger.debug(
                f"Iteration {iteration + 1}: tear error = {max_error:.2e}, "
                f"coupling error = {coupling_error:.2e}"
            )

            converged = True
            if self.tear_streams and max_error >= tear_tolerance:
                converged = False
            if (
                self.has_couplings
                and iteration < max_iter - 1
                and coupling_error >= coupling_tolerance
            ):
                converged = False
            if converged:
                logger.info(
                    f"Converged after {iteration + 1} iterations "
                    f"(tear error: {max_error:.2e}, coupling error: {coupling_error:.2e})"
                )
                break
            
            # Apply Wegstein acceleration if we have enough history
            if iteration >= 2:
                for stream_name in self.tear_streams:
                    if stream_name in results:
                        results[stream_name] = self._apply_wegstein(
                            results[stream_name],
                            wegstein_prev.get(stream_name, {}),
                            wegstein_prev2.get(stream_name, {})
                        )
            
            # Update history — Wegstein only reads T, P, flowrate, so skip z.
            wegstein_prev2 = {k: {"T": v["T"], "P": v["P"], "flowrate": v["flowrate"]} for k, v in wegstein_prev.items()}
            wegstein_prev = {k: {"T": v["T"], "P": v["P"], "flowrate": v["flowrate"]} for k, v in old_tear_values.items()}
        
        if not converged:
            logger.warning(
                f"Iterative steady-state did not converge after {max_iter} "
                f"iterations (tear error: {max_error:.2e}, "
                f"coupling error: {coupling_error:.2e})"
            )

        self.results = results
        logger.info("Steady-state simulation with iterative convergence completed")
        return results

    def _apply_wegstein(self, new_val, prev_val, prev2_val):
        """
        Apply Wegstein acceleration to speed up convergence.
        
        Wegstein formula: x_new = x + q * (g(x) - x)
        where q = s / (s - 1), s = (g(x) - g(x_prev)) / (x - x_prev)
        
        Bounded q to [-5, 0] for stability.
        """
        if not prev_val or not prev2_val:
            return new_val
        
        accelerated = {
            "T": new_val["T"],
            "P": new_val["P"],
            "flowrate": new_val["flowrate"],
            "z": dict(new_val.get("z", {})),
        }
        
        for prop in ["flowrate", "T", "P"]:
            if prop not in new_val or prop not in prev_val or prop not in prev2_val:
                continue
            
            x = prev_val.get(prop, 0)
            x_prev = prev2_val.get(prop, 0)
            g_x = new_val.get(prop, 0)
            g_x_prev = prev_val.get(prop, 0)
            
            dx = x - x_prev
            dg = g_x - g_x_prev
            
            if abs(dx) > 1e-12 and abs(dg - dx) > 1e-12:
                s = dg / dx
                q = s / (s - 1) if abs(s - 1) > 1e-12 else 0
                q = max(-5, min(0, q))  # Bound for stability
                accelerated[prop] = x + q * (g_x - x)
        
        return accelerated

    def _get_processing_order(self):
        """
        Determines the processing order of units in the flowsheet using topological sorting.
        This method constructs a directed graph where units are nodes and edges represent
        the flow of streams from producer units to consumer units. It then applies Kahn's
        algorithm (a breadth-first topological sort) to compute a valid processing order.
        
        For flowsheets with recycles (cycles), it identifies tear streams and computes
        a valid processing order that starts from units fed by external feeds or tear streams.
        
        Returns:
            list: A list of unit names in the order they should be processed.
        Raises:
            ValueError: If recycle loops exist without Tank units.
        """
        # First, detect cycles and tear streams
        has_cycles, tear_streams, cycles = self._detect_cycles_and_tear_streams()
        self.has_recycles = has_cycles
        self.tear_streams = tear_streams
        
        if has_cycles:
            logger.info(f"Detected {len(cycles)} recycle loop(s) with tear streams: {tear_streams}")

        stream_producers = {}
        for unit_name in self.config["units"]:
            for out_stream in self._get_unit_outlets(unit_name):
                stream_producers[out_stream] = unit_name

        # Create adjacency list (unit -> downstream units)
        adj = {unit_name: [] for unit_name in self.units}
        in_degree = dict.fromkeys(self.units, 0)

        for unit_name, unit_config in self.config["units"].items():
            inlets = self._get_unit_inlets(unit_name)
            for inlet_stream in inlets:
                # Skip tear streams when computing in-degree (break the cycle)
                if inlet_stream in tear_streams:
                    continue
                if inlet_stream in stream_producers:
                    producer_unit = stream_producers[inlet_stream]
                    adj[producer_unit].append(unit_name)
                    in_degree[unit_name] += 1

        # Kahn's algorithm for topological sort
        queue = [u for u, d in in_degree.items() if d == 0]
        order = []
        while queue:
            u = queue.pop(0)
            order.append(u)
            for v in adj.get(u, []):
                in_degree[v] -= 1
                if in_degree[v] == 0:
                    queue.append(v)

        if len(order) != len(self.units):
            # This shouldn't happen if tear streams are correctly identified
            remaining = [u for u in self.units if u not in order]
            logger.error(
                f"Could not determine processing order. Remaining units: {remaining}"
            )
            raise ValueError("Could not determine processing order for flowsheet.")

        logger.info(f"Processing order: {order}")
        return order

    def _process_static_unit(self, unit, inlet_stream_ts, t_eval, num_steps):
        """
        Helper method to process a static unit in dynamic simulation.
        Builds timeseries for the outlet stream by applying the unit's logic at each time step.
        Returns:
            dict: Timeseries dictionary for the outlet stream.
        """
        outlet_stream_ts = {prop: [] for prop in inlet_stream_ts if prop != "z"}
        outlet_stream_ts["time"] = t_eval.tolist()
        if "z" in inlet_stream_ts:
            outlet_stream_ts["z"] = {comp: [] for comp in inlet_stream_ts["z"].keys()}

        for i in range(num_steps):
            inlet_snapshot = {}
            for prop, values in inlet_stream_ts.items():

                if prop == "time":
                    continue
                if prop == "z":
                    inlet_snapshot["z"] = {
                        comp: comp_ts[i] for comp, comp_ts in values.items()
                    }
                    logger.debug(
                        f"Inlet snapshot for {prop} at step {i}: {inlet_snapshot['z']}"
                    )
                else:
                    if isinstance(values, list) and i < len(values):
                        logger.debug(
                            f"Inlet snapshot for {prop} at step {i}: {values[i]}"
                        )
                        inlet_snapshot[prop] = values[i]
                    else:
                        # For non-list properties, pass them as is.
                        inlet_snapshot[prop] = values

            outlet_snapshot = unit.run(inlet_snapshot)

            for prop, value in outlet_snapshot.items():
                logger.debug(f"Outlet snapshot for {prop}: {value}")
                if prop == "z":
                    for comp, comp_val in value.items():
                        if comp not in outlet_stream_ts["z"]:
                            outlet_stream_ts["z"][comp] = [0.0] * i
                        outlet_stream_ts["z"][comp].append(comp_val)
                else:
                    if prop not in outlet_stream_ts:
                        outlet_stream_ts[prop] = []
                    outlet_stream_ts[prop].append(value)

        for prop, values in outlet_stream_ts.items():
            if prop == "time":
                continue
            if prop == "z":
                for comp, comp_values in values.items():
                    if len(comp_values) < num_steps:
                        inlet_comp_ts = inlet_stream_ts.get("z", {}).get(
                            comp, [0.0] * num_steps
                        )
                        outlet_stream_ts["z"][comp] = inlet_comp_ts
            elif len(values) < num_steps:
                outlet_stream_ts[prop] = inlet_stream_ts.get(prop, [0.0] * num_steps)

        return outlet_stream_ts

    def run_dynamic(self, solver):
        """
        Run a dynamic simulation of the flowsheet over a specified time range.
        This method performs a time-dependent simulation by processing units in topological order.
        For units with a specialized 'run_dynamic' method, it delegates to that method for full
        timeseries handling. For static units, it applies their logic at each discrete time step,
        building timeseries data for inlet and outlet streams.
        
        For flowsheets with recycles, it uses timestep-by-timestep processing where recycle
        stream values from the previous timestep are used as inputs for the current timestep.
        The Tank holdup naturally integrates and stabilizes the recycle.
        
        Args:
            solver: The solver object (e.g., from scipy.integrate) used for dynamic unit simulations.
                    This is passed to unit-specific 'run_dynamic' methods if available.
        Returns:
            dict: A dictionary containing timeseries results for all streams in the flowsheet.
                  Each stream's data includes a 'time' key with the evaluation times, and other
                  properties as lists or nested dictionaries (e.g., 'z' for compositions).
        """
        logger.info("Running dynamic simulation")
        sim_config = self.config.get("simulation", {})
        start_time, end_time, time_step = (
            sim_config.get("t0", 0),
            sim_config.get("tf", 100),
            sim_config.get("dt", 1),
        )
        # Generate time evaluation points from start to end with given step size
        t_eval = np.arange(start_time, end_time + time_step, time_step)
        num_steps = len(t_eval)

        # Get processing order (this also detects recycles)
        processing_order = self._get_processing_order()

        # Initialize results with timeseries structure for all feed streams
        results = {}
        for stream_name, stream_data in self.config["streams"].items():
            results[stream_name] = self._init_stream_timeseries(stream_name, stream_data, t_eval, num_steps)

        if self._hydraulics_enabled():
            self._hydraulic_network, self._tank_outlet_streams = self._build_hydraulic_network(
                processing_order
            )
            return self._run_dynamic_hydraulic(
                solver, processing_order, results, t_eval, num_steps, start_time, end_time
            )

        if self.has_recycles:
            # Timestep-by-timestep processing for recycle loops
            return self._run_dynamic_with_recycle(solver, processing_order, results, t_eval, num_steps, start_time, end_time)
        else:
            # Standard unit-by-unit processing for non-recycle flowsheets
            return self._run_dynamic_sequential(solver, processing_order, results, t_eval, num_steps, start_time, end_time)

    def _hydraulics_enabled(self) -> bool:
        """Return True when pressure-driven hydraulic network mode is enabled."""
        hyd = (self.config.get("simulation") or {}).get("hydraulics") or {}
        return bool(hyd.get("enabled", False))

    def _hydraulic_initial_states(self, processing_order) -> dict:
        """Forward-pass stream states at t=0 for hydraulic property resolution.

        Produces a snapshot ``{stream_name: {T, P, flowrate, z}}`` for every
        stream by running each non-tank, non-SolverUnit through its ``run``
        method starting from the feed streams.  Failures are tolerated: any
        unit whose ``run`` raises is skipped, and its outlet is left unset so
        the network builder can still proceed (it only needs provider
        properties on the *inlet* side of each hydraulic element).
        """
        from .units.solver_unit import SolverUnit

        states: dict[str, dict] = {}
        for name, stream in self.config["streams"].items():
            states[name] = deepcopy(stream)
        for unit_name in processing_order:
            cfg = self.config["units"][unit_name]
            unit = self.units[unit_name]
            if cfg["type"] == "Tank":
                total = max(1e-12, sum(unit.initial_n.values()))
                z = (
                    {c: n / total for c, n in unit.initial_n.items()}
                    if unit.initial_n
                    else next(
                        (s.get("z", {}) for s in self.config["streams"].values()),
                        {},
                    )
                )
                state = {
                    "T": unit.initial_T,
                    "P": unit.P,
                    "flowrate": unit.outflow if unit.outflow > 0 else unit.flow_in,
                    "z": z,
                }
                for out_name in self._get_unit_outlets(unit_name):
                    states[out_name] = deepcopy(state)
                continue
            if isinstance(unit, SolverUnit):
                continue
            inlet_names = self._get_unit_inlets(unit_name)
            if not inlet_names or not all(n in states for n in inlet_names):
                continue
            inlet_snapshot = self._get_merged_inlet(states, cfg)
            try:
                outlet = unit.run(inlet_snapshot)
            except Exception:  # noqa: BLE001 — skip; network build may still work
                continue
            for out_name in self._get_unit_outlets(unit_name):
                states[out_name] = outlet
        return states

    def _build_hydraulic_network(self, processing_order):
        """Assemble the pressure-flow network for hydraulic mode."""
        hyd_cfg = (self.config.get("simulation") or {}).get("hydraulics") or {}
        initial_states = self._hydraulic_initial_states(processing_order)
        return build_hydraulic_network(
            self.config,
            self.units,
            initial_states,
            hyd_cfg,
        )

    def _run_steady_hydraulic(self):
        """Steady-state simulation using the hydraulic network.

        The network is solved once; unit logic then evaluates T and composition
        at those network-determined pressures/flows.  Recycle loops keep the
        network solution fixed (it is already a steady state) and iterate only
        on the tear-stream temperature and composition.
        """
        from .units.solver_unit import SolverUnit

        logger.info("Running steady-state simulation with hydraulic network")
        processing_order = self._get_processing_order()
        self.has_couplings = any(
            isinstance(u.get("inputs"), dict) and u.get("inputs")
            for u in self.config.get("units", {}).values()
        )
        network, _ = self._build_hydraulic_network(processing_order)
        solution = network.solve()

        declared = set(self.config.get("streams", {}).keys())
        # A declared feed that feeds an element directly (rather than a Tank)
        # is a network boundary whose flow is solved, so let the network set it.
        element_inlets = {el.inlet for el in network.elements}
        results = {k: deepcopy(v) for k, v in self.config["streams"].items()}
        for name, pressure in solution.pressures.items():
            state = results.setdefault(name, {})
            state["P"] = pressure
        for name, flow in solution.stream_flows.items():
            if name not in declared or name in element_inlets:
                results.setdefault(name, {})["flowrate"] = flow

        default_stream = deepcopy(next(iter(self.config["streams"].values()), {}))
        for name in self.tear_streams:
            results.setdefault(name, deepcopy(default_stream))

        max_iter = 100 if self.tear_streams else 1
        tear_tolerance = 1e-6
        converged = not self.tear_streams
        error = 0.0
        for iteration in range(max_iter):
            old_tears = {
                name: {
                    "T": results[name].get("T"),
                    "z": dict(results[name].get("z", {})),
                }
                for name in self.tear_streams
                if name in results
            }

            for unit_name in processing_order:
                unit = self.units[unit_name]
                cfg = self.config["units"][unit_name]
                if isinstance(unit, SolverUnit):
                    logger.info(
                        f"Running standalone SolverUnit {unit_name} (steady hydraulic)"
                    )
                    engine_out = unit.run({})
                    self.engine_outputs[unit_name] = engine_out
                    results[unit_name] = engine_out
                    continue

                inlet = self._get_merged_inlet(results, cfg)
                outlet = unit.run(inlet)
                if isinstance(outlet, EngineOutput):
                    self.engine_outputs[unit_name] = outlet
                    continue
                for stream_name in self._get_unit_outlets(unit_name):
                    snapshot = deepcopy(outlet)
                    if stream_name in solution.pressures:
                        snapshot["P"] = solution.pressures[stream_name]
                    if stream_name in solution.stream_flows and (
                        stream_name not in declared
                        or stream_name in element_inlets
                    ):
                        snapshot["flowrate"] = solution.stream_flows[stream_name]
                    results[stream_name] = snapshot

            error = 0.0
            for name, old in old_tears.items():
                new = results.get(name, {})
                if old.get("T") is not None and new.get("T") is not None:
                    error = max(error, abs(new["T"] - old["T"]))
                for comp, value in old.get("z", {}).items():
                    if comp in new.get("z", {}):
                        error = max(error, abs(new["z"][comp] - value))
            if error < tear_tolerance:
                converged = True
                break
            logger.debug(
                f"Steady hydraulic iteration {iteration + 1}: tear error {error:.2e}"
            )

        if not converged:
            logger.warning(
                "Steady hydraulic recycle iteration did not converge after "
                f"{max_iter} iterations (tear error {error:.2e})"
            )

        # Enforce the network solution on every stream after unit logic.
        for name, pressure in solution.pressures.items():
            results.setdefault(name, {})["P"] = pressure
        for name, flow in solution.stream_flows.items():
            if name not in declared or name in element_inlets:
                results.setdefault(name, {})["flowrate"] = flow

        self.converged = bool(converged)
        self.results = results
        logger.info("Steady-state simulation with hydraulic network completed")
        return results

    def _run_dynamic_hydraulic(
        self, solver, processing_order, results, t_eval, num_steps, start_time, end_time
    ):
        """Dynamic engine using the solved hydraulic network for P and flow.

        The network determines all stream pressures and element flows at each
        timestep; the existing unit logic then computes T/composition and tank
        inventories from those flows.  ``Tank`` outlet flows are network
        determined — there is no ``outlet_flow`` fallback.
        """
        network = self._hydraulic_network
        from .units.solver_unit import SolverUnit

        logger.info("Running dynamic simulation with hydraulic network")
        # Collect component names for timeseries storage.
        components = set()
        for stream_data in self.config["streams"].values():
            z_cfg = stream_data.get("z")
            if isinstance(z_cfg, dict):
                components.update(z_cfg.keys())
        for stream_ts in results.values():
            z_ts = stream_ts.get("z")
            if isinstance(z_ts, dict):
                components.update(z_ts.keys())
        for unit_name in processing_order:
            if self.config["units"][unit_name].get("type") == "Tank":
                unit = self.units[unit_name]
                if hasattr(unit, "initial_n") and isinstance(unit.initial_n, dict):
                    components.update(unit.initial_n.keys())

        # Ensure every stream has a timeseries structure.
        for unit_name in processing_order:
            if isinstance(self.units[unit_name], SolverUnit):
                continue
            for outlet_name in self._get_unit_outlets(unit_name):
                if outlet_name not in results:
                    results[outlet_name] = {
                        "time": t_eval.tolist(),
                        "T": [_DEFAULT_T] * num_steps,
                        "P": [_DEFAULT_P] * num_steps,
                        "flowrate": [0.0] * num_steps,
                        "z": {comp: [0.0] * num_steps for comp in components},
                    }
        for stream_name in list(results):
            ts = results[stream_name]
            if not isinstance(ts, dict) or "T" not in ts:
                continue
            if "z" not in ts:
                ts["z"] = {}
            if "T" not in ts:
                ts["T"] = [_DEFAULT_T] * num_steps
            if "P" not in ts:
                ts["P"] = [_DEFAULT_P] * num_steps
            if "flowrate" not in ts:
                ts["flowrate"] = [0.0] * num_steps
            for comp in components:
                if comp not in ts["z"]:
                    ts["z"][comp] = [0.0] * num_steps

        # Tank states for integration.
        tank_states = {}
        for unit_name in processing_order:
            if self.config["units"][unit_name].get("type") == "Tank":
                unit = self.units[unit_name]
                tank_states[unit_name] = {
                    "n": {c: unit.initial_n.get(c, 0.0) for c in components},
                    "T": unit.initial_T,
                }

        # Standalone engine units run once.
        from .units.solver_unit import SolverUnit

        for unit_name in processing_order:
            unit = self.units[unit_name]
            if isinstance(unit, SolverUnit):
                logger.info(f"Running standalone SolverUnit {unit_name} (hydraulic dynamic)")
                result = unit.run({})
                self.engine_outputs[unit_name] = result
                results[unit_name] = result

        element_inlets = {el.inlet for el in network.elements}
        for step in range(num_steps):
            dt = t_eval[1] - t_eval[0] if num_steps > 1 else 1.0
            solution = network.solve()

            # Use the network solution as ground truth for P and flow.
            declared_streams = set(self.config.get("streams", {}).keys())
            for stream_name, pressure in solution.pressures.items():
                if stream_name in results:
                    results[stream_name]["P"][step] = pressure
            for stream_name, flow in solution.stream_flows.items():
                if stream_name in results and "flowrate" in results[stream_name]:
                    if stream_name not in declared_streams or stream_name in element_inlets:
                        results[stream_name]["flowrate"][step] = flow

            # Propagate previous-step T/composition on tear streams; they are
            # solved globally each step for P and flow but evolve stepwise for
            # T/z.
            if step > 0:
                for tear_stream in self.tear_streams:
                    if tear_stream not in results:
                        continue
                    tear_ts = results[tear_stream]
                    if "T" in tear_ts:
                        tear_ts["T"][step] = tear_ts["T"][step - 1]
                    for comp_ts in tear_ts.get("z", {}).values():
                        comp_ts[step] = comp_ts[step - 1]

            for unit_name in processing_order:
                unit = self.units[unit_name]
                cfg = self.config["units"][unit_name]
                if isinstance(unit, SolverUnit):
                    continue

                inlet_snapshot = self._get_inlet_snapshot(results, cfg, step)

                if cfg["type"] == "Tank":
                    outlet_stream_names = self._tank_outlet_streams[unit_name]
                    F_out = network.outlet_flow(outlet_stream_names)
                    outlet_snapshot, tank_states[unit_name] = self._integrate_tank_step(
                        unit, inlet_snapshot, tank_states[unit_name], dt, components,
                        F_out=F_out,
                    )
                    # Dynamic tank pressure (gas cushion) must become the next
                    # timestep's hydraulic boundary pressure.
                    if getattr(unit, "pressure_mode", "fixed") == "gas_cushion":
                        connected = self._get_unit_inlets(unit_name) + self._get_unit_outlets(unit_name)
                        network.set_boundary_pressure(
                            connected, tank_states[unit_name]["P"]
                        )
                else:
                    outlet_snapshot = unit.run(inlet_snapshot)

                targets = self._get_unit_outlets(unit_name)
                for stream_name in targets:
                    if stream_name not in results:
                        continue
                    self._store_snapshot_in_timeseries(
                        results, stream_name, outlet_snapshot, step, components
                    )

            # Enforce the network solution for P and flow after all unit logic.
            # Pressure is always network-determined; flow is network-determined for
            # internal streams but preserved for declared feed/boundary streams.
            declared_streams = set(self.config.get("streams", {}).keys())
            for stream_name, pressure in solution.pressures.items():
                if stream_name in results and "P" in results[stream_name]:
                    results[stream_name]["P"][step] = pressure
            for stream_name, flow in solution.stream_flows.items():
                if stream_name in results and "flowrate" in results[stream_name]:
                    if stream_name not in declared_streams or stream_name in element_inlets:
                        results[stream_name]["flowrate"][step] = flow

        self.results = results
        logger.info("Hydraulic dynamic simulation completed")
        return results

    def _init_stream_timeseries(self, stream_name, stream_data, t_eval, num_steps):
        """Initialize a stream's timeseries structure from its configuration."""
        stream_ts = {"time": t_eval.tolist()}
        for k, v in stream_data.items():
            if k == "z":
                if isinstance(v, dict):
                    stream_ts[k] = {
                        comp: [float(comp_val)] * num_steps
                        for comp, comp_val in v.items()
                    }
                else:
                    raise ValueError(
                        f"Stream '{stream_name}' property 'z' must be a dict of compositions."
                    )
            else:
                try:
                    stream_ts[k] = [float(v)] * num_steps
                except (ValueError, TypeError) as exc:
                    raise ValueError(
                        f"Stream '{stream_name}' property '{k}' must be numeric."
                    ) from exc
        return stream_ts

    @staticmethod
    def _store_dynamic_outlet(results: dict, cfg: dict, sol) -> None:
        """Store a unit's dynamic solution into the result streams.

        Handles the three outlet conventions supported by the framework:
        * ``out`` is a string -> single outlet stream.
        * ``out`` is a list of strings -> broadcast the same solution to each.
        * ``retentate_out`` / ``permeate_out`` -> split the solution by key.
        """
        if "out" in cfg:
            out_val = cfg["out"]
            if isinstance(out_val, list):
                for stream_name in out_val:
                    results[stream_name] = sol
            else:
                results[out_val] = sol
        else:
            for out_key in ["retentate_out", "permeate_out"]:
                if out_key in cfg and out_key in sol:
                    results[cfg[out_key]] = sol[out_key]

    def _run_dynamic_sequential(self, solver, processing_order, results, t_eval, num_steps, start_time, end_time):
        """Standard sequential dynamic simulation for non-recycle flowsheets."""
        from .units.solver_unit import SolverUnit

        # Process units in topological order
        for unit_name in processing_order:
            unit = self.units[unit_name]
            cfg = self.config["units"][unit_name]

            # Standalone engine units (no inlet/outlet streams) are run once and
            # their EngineOutput is collected rather than modelled per timestep.
            if isinstance(unit, SolverUnit):
                logger.info(f"Running standalone SolverUnit {unit_name} (dynamic)")
                result = unit.run({})
                self.engine_outputs[unit_name] = result
                results[unit_name] = result
                continue

            inlet_name = cfg["in"]
            if isinstance(inlet_name, list):
                inlet_stream_ts = self._merge_inlet_timeseries(inlet_name, results, num_steps, t_eval)
            else:
                inlet_stream_ts = results[inlet_name]

            if hasattr(unit, "run_dynamic"):
                logger.info(f"Simulating dynamic unit {unit_name}")
                sol = unit.run_dynamic(
                    inlet_stream_ts, (start_time, end_time), t_eval, solver
                )
                self._store_dynamic_outlet(results, cfg, sol)
            else:
                logger.debug(f"Processing static unit {unit_name} dynamically")
                sol = self._process_static_unit(
                    unit, inlet_stream_ts, t_eval, num_steps
                )
                self._store_dynamic_outlet(results, cfg, sol)

        self.results = results
        logger.info("Dynamic simulation completed")
        return results

    def _run_dynamic_with_recycle(self, solver, processing_order, results, t_eval, num_steps, start_time, end_time):
        """
        Dynamic simulation with recycle loops using timestep-by-timestep processing.
        
        For each timestep:
        1. Use previous timestep's recycle stream values
        2. Process all units in order for this single timestep
        3. Store results, which become inputs for next timestep
        
        The Tank unit's holdup naturally dampens oscillations and provides stability.
        """
        logger.info("Running dynamic simulation with recycle (timestep-by-timestep)")
        
        # For each unit, we need to track if it has run_dynamic or not
        # For dynamic units like Tank, we need special handling

        # Collect component names up-front so all stream timeseries are initialized consistently.
        components = set()
        for stream_data in self.config["streams"].values():
            z_cfg = stream_data.get("z")
            if isinstance(z_cfg, dict):
                components.update(z_cfg.keys())
        for stream_ts in results.values():
            z_ts = stream_ts.get("z")
            if isinstance(z_ts, dict):
                components.update(z_ts.keys())
        for unit_name in processing_order:
            if self.config["units"][unit_name].get("type") == "Tank":
                unit = self.units[unit_name]
                if hasattr(unit, "initial_n") and isinstance(unit.initial_n, dict):
                    components.update(unit.initial_n.keys())
        
        # Initialize all output streams in results
        for unit_name in processing_order:
            for outlet_name in self._get_unit_outlets(unit_name):
                if outlet_name not in results:
                    # Initialize with zeros/empty structure
                    results[outlet_name] = {
                        "time": t_eval.tolist(),
                        "T": [_DEFAULT_T] * num_steps,
                        "P": [_DEFAULT_P] * num_steps,
                        "flowrate": [0.0] * num_steps,
                        "z": {comp: [0.0] * num_steps for comp in components},
                    }
        
        # Ensure all streams have composition timeseries
        for stream_name in results:
            if "z" not in results[stream_name]:
                results[stream_name]["z"] = {}
            for comp in components:
                if comp not in results[stream_name]["z"]:
                    results[stream_name]["z"][comp] = [0.0] * num_steps
        
        # Store Tank states for dynamic integration
        tank_states = {}
        for unit_name in processing_order:
            if self.config["units"][unit_name]["type"] == "Tank":
                unit = self.units[unit_name]
                tank_states[unit_name] = {
                    "n": {c: unit.initial_n.get(c, 0.0) for c in components},
                    "T": unit.initial_T
                }

        # Standalone engine units have no inlet/outlet streams; run them once
        # and collect their EngineOutput instead of stepping them per timestep.
        from .units.solver_unit import SolverUnit
        for unit_name in processing_order:
            unit = self.units[unit_name]
            if isinstance(unit, SolverUnit):
                logger.info(f"Running standalone SolverUnit {unit_name} (dynamic)")
                result = unit.run({})
                self.engine_outputs[unit_name] = result
                results[unit_name] = result

        # Process timestep by timestep
        for step in range(num_steps):
            t = t_eval[step]
            dt = t_eval[1] - t_eval[0] if num_steps > 1 else 1.0

            if step % 5 == 0:
                logger.debug(f"Processing timestep {step}/{num_steps} (t={t:.2f})")

            # Propagate previous step's tear stream values so upstream units (e.g. tank_1)
            # see the most recently computed recycle values, not the zero initialisation.
            if step > 0:
                for tear_stream in self.tear_streams:
                    if tear_stream in results:
                        prev = step - 1
                        stream_ts = results[tear_stream]
                        for prop, values in stream_ts.items():
                            if prop == "time":
                                continue
                            if prop == "z":
                                for comp_ts in values.values():
                                    comp_ts[step] = comp_ts[prev]
                            elif isinstance(values, list) and step < len(values):
                                values[step] = values[prev]

            # Process each unit for this timestep
            for unit_name in processing_order:
                unit = self.units[unit_name]
                cfg = self.config["units"][unit_name]

                # SolverUnits already ran once above; skip timestep stepping.
                if isinstance(unit, SolverUnit):
                    continue

                # Get merged inlet snapshot for this timestep
                inlet_snapshot = self._get_inlet_snapshot(results, cfg, step)
                
                if cfg["type"] == "Tank":
                    # Special handling for Tank - integrate one step
                    outlet_snapshot, tank_states[unit_name] = self._integrate_tank_step(
                        unit, inlet_snapshot, tank_states[unit_name], dt, components
                    )
                else:
                    # Static unit - just run it
                    outlet_snapshot = unit.run(inlet_snapshot)
                
                # Store results for this timestep
                if "out" in cfg:
                    out_val = cfg["out"]
                    targets = out_val if isinstance(out_val, list) else [out_val]
                    for stream_name in targets:
                        self._store_snapshot_in_timeseries(results, stream_name, outlet_snapshot, step, components)
                else:
                    for out_key in ["retentate_out", "permeate_out"]:
                        if out_key in cfg and out_key in outlet_snapshot:
                            self._store_snapshot_in_timeseries(results, cfg[out_key], outlet_snapshot[out_key], step, components)
        
        self.results = results
        logger.info("Dynamic simulation with recycle completed")
        return results

    @staticmethod
    def _fill_row(
        arr: np.ndarray, idx: int, src_list: list[float], num_steps: int
    ) -> None:
        """Copy up to *num_steps* values from *src_list* into row *idx* of *arr*."""
        n: int = min(len(src_list), num_steps)
        if n:
            arr[idx, :n] = src_list[:n]

    def _merge_inlet_timeseries(
        self,
        inlet_names: list[str],
        results: dict[str, StreamTimeseries],
        num_steps: int,
        t_eval: "np.ndarray",
    ) -> MergedInletTimeseries:
        """Merge multiple inlet timeseries into one by flow-weighted averaging T/P/z and summing flowrate."""
        if not inlet_names:
            raise ValueError("inlet_names must not be empty")

        # Discover all component names across inlets
        all_comps: list[str] = sorted(
            {comp for name in inlet_names for comp in results.get(name, {}).get("z", {})}
        )
        n_inlets = len(inlet_names)

        # Build numpy arrays: shape (n_inlets, num_steps)
        flows = np.zeros((n_inlets, num_steps))
        T_arr = np.full((n_inlets, num_steps), _DEFAULT_T)
        P_arr = np.full((n_inlets, num_steps), _DEFAULT_P)
        z_arrs: dict[str, np.ndarray] = {
            comp: np.zeros((n_inlets, num_steps)) for comp in all_comps
        }

        for idx, name in enumerate(inlet_names):
            ts = results.get(name, {})
            self._fill_row(arr=flows, idx=idx, src_list=ts.get("flowrate", []), num_steps=num_steps)
            self._fill_row(arr=T_arr, idx=idx, src_list=ts.get("T", []), num_steps=num_steps)
            self._fill_row(arr=P_arr, idx=idx, src_list=ts.get("P", []), num_steps=num_steps)
            z_ts = ts.get("z", {})
            for comp in all_comps:
                self._fill_row(arr=z_arrs[comp], idx=idx, src_list=z_ts.get(comp, []), num_steps=num_steps)

        # Vectorized flow-weighted average
        total_flow = flows.sum(axis=0)                       # (num_steps,)
        safe_flow = np.where(total_flow > 0, total_flow, 1.0)

        merged_T = np.where(total_flow > 0, (flows * T_arr).sum(axis=0) / safe_flow, _DEFAULT_T)
        merged_P = np.where(total_flow > 0, (flows * P_arr).sum(axis=0) / safe_flow, _DEFAULT_P)

        merged_z = {}
        for comp in all_comps:
            merged_z[comp] = np.where(
                total_flow > 0, (flows * z_arrs[comp]).sum(axis=0) / safe_flow, 0.0
            ).tolist()

        return MergedInletTimeseries(
            time=t_eval.tolist(),
            T=merged_T.tolist(),
            P=merged_P.tolist(),
            flowrate=total_flow.tolist(),
            z=merged_z,
        )

    def _get_inlet_snapshot(self, results: dict, unit_cfg: dict, step: int) -> dict:
        """Get inlet stream snapshot for a specific timestep, handling multiple inlets."""
        inlets = unit_cfg.get("in")
        if isinstance(inlets, str):
            inlets = [inlets]

        snapshots = [self._extract_snapshot(results.get(name, {}), step) for name in inlets]
        if len(snapshots) == 1:
            return snapshots[0]
        return self._flow_weighted_merge_streams(snapshots)

    def _extract_snapshot(self, stream_ts, step):
        """Extract a single timestep snapshot from a timeseries."""
        snapshot = {}
        for prop, values in stream_ts.items():
            if prop == "time":
                continue
            if prop == "z":
                snapshot["z"] = {
                    comp: comp_ts[step] if step < len(comp_ts) else comp_ts[-1]
                    for comp, comp_ts in values.items()
                }
            else:
                if isinstance(values, list) and step < len(values):
                    snapshot[prop] = values[step]
                elif isinstance(values, list) and values:
                    snapshot[prop] = values[-1]
                else:
                    snapshot[prop] = values
        return snapshot

    def _tank_cp(self, unit, x: dict, T: float) -> float:
        """Mixture molar heat capacity [J/mol/K] for a tank state.

        Routes through the unit's attached thermo provider when available and
        falls back to ``TANK_CP_FALLBACK`` (75.3 J/mol/K, the same default as
        the Modelica writer) if the provider is unavailable, fails, or returns
        a non-positive / non-finite Cp (e.g. the IDAES provider returns 0.0
        when its property package cannot be loaded).
        """
        try:
            props = unit._get_thermo_properties(x, T, unit.P)
            cp = props.get("Cp", 0.0)
            if cp > 0:  # also False for NaN
                return float(cp)
        except Exception:  # noqa: BLE001 — Cp is best-effort; never block integration
            pass
        return TANK_CP_FALLBACK

    def _integrate_tank_step(self, unit, inlet_snapshot, state, dt, components, F_out=None):
        """
        Integrate Tank for one timestep using simple Euler method.

        Args:
            unit: Tank unit instance
            inlet_snapshot: Dict with T, P, flowrate, z for inlet
            state: Current Tank state {n: {comp: moles}, T: temperature}
            dt: Timestep size
            components: Set of component names
            F_out: Outlet flow [mol/s]. When provided (hydraulic network mode)
                the network determines the tank outflow; otherwise the Tank's
                configured ``outflow`` is used.

        Returns:
            tuple: (outlet_snapshot, new_state)
        """
        # Current state
        n = state["n"]
        T = state["T"]
        n_tot = max(1e-12, sum(n.values()))

        # Gas-cushion tanks carry a closed ideal-gas headspace; initialise the
        # gas inventory lazily from the current (initial) inventory so both the
        # driver-created state and the FMU template's {"n", "T"} state work.
        pressure_mode = getattr(unit, "pressure_mode", "fixed")
        if pressure_mode == "gas_cushion" and state.get("gas_moles") is None:
            state = dict(state)
            x0 = {c: n.get(c, 0.0) / n_tot for c in components}
            P_guess = float(state.get("P", unit.P))
            v_liq0 = n_tot * unit.molar_volume(x0, T, P_guess)
            state["gas_moles"] = gas_cushion_moles(
                unit.volume, v_liq0, P_guess, T
            )
            state["P"] = P_guess

        # Inlet properties
        F_in = inlet_snapshot.get("flowrate", 0.0)
        z_in = inlet_snapshot.get("z", {})
        T_in = inlet_snapshot.get("T", _DEFAULT_T)

        # Outlet flow: network-determined in hydraulic mode, else Tank param.
        if F_out is None:
            F_out = unit.outflow
        else:
            net = F_in - F_out
            if abs(net) > 1e-12:
                logger.debug(
                    f"Tank '{unit.name}' non-zero net flow {net:+.6g} mol/s "
                    f"(in {F_in:.6g}, out {F_out:.6g}) — accumulating/depleting inventory"
                )

        # Current compositions
        x = {c: n.get(c, 0.0) / n_tot for c in components}

        # Molar balances: dn/dt = F_in * z_in - F_out * x
        new_n = {}
        for comp in components:
            dn_dt = F_in * z_in.get(comp, 0.0) - F_out * x.get(comp, 0.0)
            new_n[comp] = max(0.0, n.get(comp, 0.0) + dn_dt * dt)

        # Well-mixed energy balance (constant Cp):
        #   n_tot * Cp * dT/dt = F_in * Cp * (T_in - T) + Q
        #   =>  dT/dt = (F_in * (T_in - T) + Q / Cp) / n_tot
        # Matches the Modelica writer (unit_equations.tank_eq).  For duty = 0
        # the Cp cancels and T relaxes toward T_in with time constant
        # n_tot / F_in, independent of F_out.
        if n_tot > 1e-10:
            cp = self._tank_cp(unit, x, T)  # J/mol/K
            dT_dt = (F_in * (T_in - T) + unit.duty / cp) / n_tot
            new_T = T + dT_dt * dt
        else:
            new_T = T_in

        # Sanity bound — warn instead of silently clamping so runaway energy
        # balances are visible in the logs.
        if new_T < 200 or new_T > 500:
            logger.warning(
                f"Tank '{unit.name}' temperature {new_T:.1f} K outside "
                f"[200, 500] K — clamping. Check energy balance parameters."
            )
            new_T = max(200.0, min(500.0, new_T))

        # New state
        new_state = {"n": new_n, "T": new_T}

        # Tank pressure. Fixed mode keeps the constant boundary pressure;
        # gas-cushion mode follows the inventory through the ideal-gas law.
        new_n_tot = max(1e-12, sum(new_n.values()))
        new_x = {c: new_n.get(c, 0.0) / new_n_tot for c in components}
        P_prev = float(state.get("P", unit.P))
        if pressure_mode == "gas_cushion":
            v_liq = new_n_tot * unit.molar_volume(new_x, new_T, P_prev)
            new_P = gas_cushion_pressure(
                unit.volume, v_liq, state["gas_moles"], new_T
            )
            unit.P = new_P
        else:
            new_P = unit.P
        new_state["P"] = new_P
        new_state["gas_moles"] = state.get("gas_moles")

        # Outlet snapshot
        outlet_snapshot = {
            "T": new_T,
            "P": new_P,
            "flowrate": F_out,
            "z": new_x,
        }

        return outlet_snapshot, new_state

    def _store_snapshot_in_timeseries(self, results, stream_name, snapshot, step, components):
        """Store a snapshot into the appropriate timestep of a timeseries."""
        if stream_name not in results:
            return
        
        for prop, value in snapshot.items():
            if prop == "z":
                for comp, comp_val in value.items():
                    if comp in results[stream_name]["z"]:
                        results[stream_name]["z"][comp][step] = comp_val
            else:
                if prop in results[stream_name]:
                    results[stream_name][prop][step] = value
