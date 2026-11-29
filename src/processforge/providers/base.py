"""AbstractProvider: base class for all Processforge provider implementations."""
from __future__ import annotations

from abc import ABC, abstractmethod
from typing import TYPE_CHECKING, Optional

if TYPE_CHECKING:
    from processforge.types import (
        EngineOutput,
        FlowsheetConfig,
        MaterialDef,
        ProviderConfig,
        RunContext,
        UnitConfig,
    )


class AbstractProvider(ABC):
    """
    Bridge between Processforge flowsheet declarations and calculation engines.

    A provider translates stream/unit resource definitions into calls against a
    specific backend (CoolProp, Cantera, OpenModelica FMU, etc.).

    Lifecycle
    ---------
    1. ``initialize(provider_config, flowsheet_config)`` — called once at
       flowsheet startup to load mechanisms, compile FMUs, etc.
    2. ``get_thermo_properties(stream)`` / ``compute_unit(...)`` — called per
       simulation step.
    3. ``teardown()`` — called after the simulation to release resources.

    Context manager protocol is supported so providers can be used with
    ``with`` statements::

        with provider:
            results = flowsheet.run()
    """

    @abstractmethod
    def initialize(
        self,
        provider_config: "ProviderConfig",
        flowsheet_config: "FlowsheetConfig",
    ) -> None:
        """Set up provider resources from the flowsheet configuration.

        Args:
            provider_config: Typed config for this provider (e.g.
                ``CanteraProviderConfig``).
            flowsheet_config: Typed representation of the full flowsheet config.
        """

    @abstractmethod
    def get_thermo_properties(self, stream: dict) -> dict:
        """Compute thermodynamic properties for a stream snapshot.

        Args:
            stream: ``{"T": float, "P": float, "z": {comp: frac}}``

        Returns:
            ``{"H": float [J/mol], "Cp": float [J/(mol·K)], "K_values": {comp: float}}``
        """

    @abstractmethod
    def compute_unit(
        self,
        unit_type: str,
        config: dict,
        inlet: dict,
    ) -> Optional[dict]:
        """Optionally compute a unit operation outlet.

        Return a fully populated outlet stream dict if this provider handles
        the given unit type, or ``None`` to fall through to the default
        sequential-modular unit logic.

        Args:
            unit_type: Unit class name (``"Pump"``, ``"CSTR"``, etc.).
            config:    Unit params dict (``self.params`` on the unit object).
            inlet:     Inlet stream ``{"T", "P", "flowrate", "z"}``.

        Returns:
            Outlet stream dict, or ``None`` to delegate to default logic.
        """

    @abstractmethod
    def teardown(self) -> None:
        """Release managed resources (FMU instances, Cantera solutions, etc.)."""

    def set_run_context(self, context: "RunContext") -> None:
        """Attach run-level orchestration metadata to this provider instance.

        Called by the framework before a flowsheet run begins. The default
        implementation is a no-op; providers that produce run-scoped artifacts
        (e.g. the containerized HTTP client) may override this to capture the
        context and forward it as needed.

        Args:
            context: Run identity and related metadata for this execution.
        """

    # ------------------------------------------------------------------
    # Simulation provider interface (optional — override for FEM/neutronics)
    # ------------------------------------------------------------------

    def run_simulation(
        self,
        unit_config: "UnitConfig",
        inlet: dict,
    ) -> "EngineOutput":
        """Run a provider-native standalone simulation (FEM, neutronics, etc.).

        Called by ``SolverUnit._run_impl()``. Receives a typed ``UnitConfig``
        (including ``sim_type`` and ``solver_config``) and the inlet stream
        state dict. Returns a typed :class:`~processforge.types.EngineOutput`.

        Providers that only handle stream-transforming units (CoolProp, Cantera)
        need not override — the default raises ``NotImplementedError`` so the
        error is clear if a ``SolverUnit`` is accidentally paired with them.

        Args:
            unit_config: Typed unit definition (sim_type, material, solver_config, …).
            inlet:       Current inlet stream state dict.

        Returns:
            A :class:`~processforge.types.EngineOutput` with status and
            standardized, unit-tagged fields/artifacts.
        """
        raise NotImplementedError(
            f"{type(self).__name__} does not implement run_simulation. "
            "Use SolverUnit only with providers that support standalone simulations "
            "(e.g. openmc)."
        )

    # ------------------------------------------------------------------
    # Engine version pinning / inline overrides (optional hooks)
    # ------------------------------------------------------------------

    def resolve_engine_version(self) -> "str | None":
        """Return the active runtime version of this provider's engine.

        Python-backed providers resolve the installed package version via
        ``importlib.metadata``; containerized providers (the HTTP client)
        resolve it from the worker's ``/health`` endpoint.  Returning ``None``
        means the version could not be resolved — fatal only when the
        flowsheet declares a version pin or a version-scoped override.

        The default returns ``None`` for engines without version metadata.
        """
        return None

    @classmethod
    def override_spec(cls) -> "object | None":
        """Return the inline-override contract for this provider's engine.

        Returns an :class:`~processforge.engine_config.OverrideSpec` (allowed
        provider-scoped keys, allowed unit-scoped keys, optional Pydantic
        model whose top-level fields form the unit allow-list and validate
        values) or ``None`` when the engine supports no inline overrides
        (the default).  Providers own their allow-lists so unknown override
        keys fail fast with an actionable error.
        """
        return None

    @classmethod
    def validate_material(
        cls,
        mat_name: str,
        mat_def: "MaterialDef",
        unit_cfg: "UnitConfig",
    ) -> list:
        """Return validation error strings for a material used by this provider.

        Called by the flowsheet validator for every unit backed by this provider.
        Returning an empty list means the material is valid for this provider.

        Override in each provider to enforce provider-specific required fields.
        For example, OpenMC requires nuclides.

        Args:
            mat_name: Key from the flowsheet ``materials`` section.
            mat_def:  Typed :class:`~processforge.types.MaterialDef` for this material.
            unit_cfg: Typed :class:`~processforge.types.UnitConfig` for the unit referencing it.

        Returns:
            List of human-readable error strings. Empty list = material is valid.
        """
        return []

    @classmethod
    def validate_unit_config(cls, unit_cfg: dict, flowsheet_config: dict) -> list:
        """Return validation error strings for a unit backed by this provider.

        Called by the flowsheet validator for every unit whose ``provider``
        resolves to this provider type. Returning an empty list means the unit
        configuration is valid for this provider.

        Override in providers that own unit-level config rules (e.g. OpenMC
        validates ``sim_type``/``solver_config``/``geometry_config``; FESTIM
        validates its full problem model). Messages must NOT include a unit
        prefix — the flowsheet validator adds ``"Unit '<name>': "``.

        Args:
            unit_cfg:         Raw unit dict from the flowsheet configuration.
            flowsheet_config: The full (schema-valid) flowsheet config dict,
                for cross-references such as ``materials`` and declared
                providers.

        Returns:
            List of human-readable error strings. Empty list = config is valid.
        """
        return []

    # ------------------------------------------------------------------
    # Context manager support
    # ------------------------------------------------------------------

    def __enter__(self) -> "AbstractProvider":
        return self

    def __exit__(self, exc_type, exc_val, exc_tb) -> bool:
        self.teardown()
        return False
