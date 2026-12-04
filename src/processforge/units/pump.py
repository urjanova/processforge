import copy

from loguru import logger

from ..eo.units.pump_eo import PumpEOMixin
from .base import BaseUnitMixin
from .hydraulics import (
    fit_pump_curve,
    normalize_efficiency,
    pump_curve_points_from_config,
    pump_power_and_temperature_rise,
    pump_pressure_rise,
    require_pump_properties,
    resolve_hydraulic_props,
    resolve_properties,
)
from .registry import register_unit


class Pump(BaseUnitMixin, PumpEOMixin):
    """
    Simple steady-state pump model.
    Adds a pressure rise ``delta_p`` (or the rise from a ``pump_curve``) to the
    inlet stream and computes the shaft power and the adiabatic-inefficiency
    temperature rise.

    The same pressure rise drives the outlet pressure, the shaft power and the
    temperature rise, so the unit model and the hydraulic network cannot
    disagree: when a ``pump_curve`` is configured the curve is evaluated at the
    actual molar flow and the curve rise is used everywhere (``delta_p`` is
    ignored, with a warning when both are set).

    All fluid properties come from the attached thermodynamic provider, or
    from explicit unit parameters when the provider cannot supply them:
    ``cp`` [J/mol/K] and ``molar_volume`` [m³/mol] (or ``density`` [kg/m³]
    together with ``molar_mass`` [kg/mol]). There are no hard-coded fluid
    defaults.

    ``efficiency`` is a fraction in (0, 1]; values greater than 1 are
    interpreted as percent (e.g. ``36`` -> ``0.36``) with a warning.
    """

    def __init__(self, name, delta_p=None, efficiency=0.8, **kwargs):
        self.name = name
        self.pump_curve = kwargs.get("pump_curve")
        # Preserve the historical default (1e5 Pa) while still being able to
        # tell whether the flowsheet explicitly specified ``delta_p``.
        self.delta_p = 1e5 if delta_p is None else delta_p
        if self.pump_curve is not None and delta_p is not None:
            logger.warning(
                f"Pump '{name}': both 'delta_p' and 'pump_curve' are set — the "
                f"curve governs the pressure rise; 'delta_p' ({delta_p} Pa) is "
                "ignored."
            )
        self.efficiency = efficiency
        self.params = {"delta_p": self.delta_p, "efficiency": efficiency, **kwargs}
        # Fitted (A, B, C) coefficients, resolved lazily on first use.
        self._curve = None

    def _curve_for(self, inlet):
        """Fit (and cache) the configured pump curve using the fluid density.

        Density only matters for head-based curves (``head`` in metres);
        ``delta_p``-based curves use the supplied pressures directly.
        """
        if self._curve is None:
            density = resolve_hydraulic_props(
                self,
                {
                    "z": inlet.get("z", {}),
                    "T": inlet.get("T", 298.15),
                    "P": inlet.get("P", 101325.0),
                },
            ).get("density")
            points = pump_curve_points_from_config(self.pump_curve, density)
            self._curve = fit_pump_curve(points)
        return self._curve

    def _run_impl(self, inlet):
        """
        Processes the inlet stream through the pump.

        Outlet pressure is the inlet pressure plus the pressure rise, taken
        from ``pump_curve`` when configured (evaluated at the actual flow) or
        from the fixed ``delta_p`` otherwise. Shaft power is
        ``F_mol · v_molar · ΔP / η`` and the lost work heats the fluid:
        ``dT = power · (1 − η) / (F_mol · Cp_molar)``. Molar volume and Cp are
        resolved from the provider or explicit unit parameters (see
        :func:`hydraulics.resolve_properties`).

        Args:
            inlet (dict): Inlet stream with T, P, z, flowrate

        Returns:
            dict: Outlet stream with updated 'P', 'T', 'power', and 'unit'.
        """
        outlet = copy.deepcopy(inlet)
        flow_mol = float(inlet.get("flowrate", 1.0))

        if self.pump_curve is not None:
            rise = pump_pressure_rise(flow_mol, None, self._curve_for(inlet))
        else:
            rise = self.delta_p
        outlet["P"] = inlet.get("P", 101325.0) + rise

        eff = normalize_efficiency(self.efficiency, self.name)

        provider = getattr(self, "_provider", None)
        props = resolve_properties(
            self.name,
            {
                "z": inlet.get("z", {}),
                "T": inlet.get("T"),
                "P": inlet.get("P", 101325.0),
            },
            self.params,
            getattr(provider, "get_thermo_properties", None) if provider is not None else None,
        )
        require_pump_properties(self.name, props)

        power, dT = pump_power_and_temperature_rise(
            flow_mol, props["molar_volume"], props["cp"], rise, eff
        )
        outlet["T"] = inlet["T"] + dT

        outlet["power"] = power
        outlet["unit"] = "Pump"
        return outlet


register_unit("Pump", Pump)
