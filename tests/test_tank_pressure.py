"""Tests for dynamic tank pressure models and hydraulic boundary feedback.

Covers the ``gas_cushion`` tank pressure mode:

* the ideal-gas headspace helpers in :mod:`processforge.units.tank`;
* ``Flowsheet._integrate_tank_step`` pressure updates for both pressure modes;
* :meth:`processforge.hydraulic_network.HydraulicNetwork.set_boundary_pressure`;
* an end-to-end dynamic hydraulic loop whose tank pressure evolves with its
  inventory.

No ``flowsheets/custom/`` fixtures are used — every config is built in-test.
"""
from __future__ import annotations

import math

import pytest
from loguru import logger

from processforge.flowsheet import Flowsheet
from processforge.hydraulic_network import HydraulicElement, HydraulicNetwork
from processforge.units.tank import (
    R_GAS,
    TANK_PRESSURE_MODES,
    Tank,
    gas_cushion_moles,
    gas_cushion_pressure,
)


class _FakeProvider:
    """Minimal thermo provider returning the properties the tank needs."""

    def __init__(self, molar_volume=1.8e-5, cp=75.3):
        self.molar_volume = molar_volume
        self.cp = cp

    def get_thermo_properties(self, state):
        return {
            "molar_volume": self.molar_volume,
            "density": 997.0,
            "molar_mass": 0.018,
            "Cp": self.cp,
            "H": 0.0,
        }


def _make_tank(**overrides):
    params = {
        "P": 1.0e6,
        "pressure_mode": "fixed",
        "volume": 2.0,
        "initial_n": {"Water": 1000.0},
        "initial_T": 300.0,
        "outlet_flow": 1.0,
        "duty": 0.0,
    }
    params.update(overrides)
    tank = Tank("tank", **params)
    tank._provider = _FakeProvider()
    return tank


def _make_flowsheet():
    """Flowsheet instance without running __init__ (helpers need no state)."""
    return Flowsheet.__new__(Flowsheet)


# ---------------------------------------------------------------------------
# Gas-cushion helpers
# ---------------------------------------------------------------------------


class TestGasCushionMath:
    def test_gas_moles_from_initial_headspace(self):
        n = gas_cushion_moles(volume=2.0, liquid_volume=0.018, P0=1.0e6, T0=300.0)
        expected = 1.0e6 * (2.0 - 0.018) / (R_GAS * 300.0)
        assert n == pytest.approx(expected, rel=1e-12)

    def test_rejects_full_tank(self):
        with pytest.raises(ValueError):
            gas_cushion_moles(volume=1.0, liquid_volume=1.0, P0=1e5, T0=300.0)

    def test_pressure_increases_when_liquid_expands(self):
        """More liquid -> smaller headspace -> higher pressure (closed gas)."""
        gas = gas_cushion_moles(2.0, 0.018, 1.0e6, 300.0)
        p_cold = gas_cushion_pressure(2.0, 0.018, gas, 300.0)
        p_more_liquid = gas_cushion_pressure(2.0, 0.020, gas, 300.0)
        assert p_cold == pytest.approx(1.0e6, rel=1e-12)
        assert p_more_liquid > p_cold

    def test_pressure_floors_headspace_with_warning(self):
        """A nearly full tank warns instead of returning an unbounded pressure."""
        records: list = []
        handler_id = logger.add(records.append, level="WARNING")
        try:
            p = gas_cushion_pressure(1.0, 1.0 - 1e-9, gas_moles=1.0, T=300.0)
        finally:
            logger.remove(handler_id)
        assert math.isfinite(p)
        assert any("nearly" in str(record) for record in records)


# ---------------------------------------------------------------------------
# Tank configuration
# ---------------------------------------------------------------------------


class TestTankPressureConfig:
    def test_default_mode_is_fixed(self):
        assert _make_tank().pressure_mode == "fixed"
        assert TANK_PRESSURE_MODES == {"fixed", "gas_cushion"}

    def test_invalid_mode_rejected(self):
        with pytest.raises(ValueError):
            _make_tank(pressure_mode="balloon")

    def test_gas_cushion_requires_volume(self):
        with pytest.raises(ValueError):
            _make_tank(pressure_mode="gas_cushion", volume=None)

    def test_molar_volume_falls_back_to_explicit_density(self):
        tank = Tank(
            "tank",
            P=1e5,
            density=997.0,
            molar_mass=0.018,
        )
        assert tank.molar_volume({"Water": 1.0}, 300.0, 1e5) == pytest.approx(0.018 / 997.0)


# ---------------------------------------------------------------------------
# One Euler step
# ---------------------------------------------------------------------------


class TestIntegrateTankStepPressure:
    def _step(self, tank, F_in=2.0, F_out=1.0, dt=1.0):
        fs = _make_flowsheet()
        return fs._integrate_tank_step(
            tank,
            {"T": 300.0, "P": tank.P, "flowrate": F_in, "z": {"Water": 1.0}},
            {"n": dict(tank.initial_n), "T": tank.initial_T},
            dt=dt,
            components={"Water"},
            F_out=F_out,
        )

    def test_fixed_mode_keeps_pressure(self):
        tank = _make_tank()
        outlet, state = self._step(tank)
        assert outlet["P"] == 1.0e6
        assert state["P"] == 1.0e6
        assert state["gas_moles"] is None

    def test_gas_cushion_pressure_follows_inventory(self):
        tank = _make_tank(pressure_mode="gas_cushion")
        inlet_outlet, state = self._step(tank, F_in=2.0, F_out=1.0)
        # 1 mol/s net inflow over 1 s: liquid volume grows by 1*v_m.
        n_after = 1001.0
        v_liq = n_after * 1.8e-5
        n_gas = 1.0e6 * (2.0 - 1000.0 * 1.8e-5) / (R_GAS * 300.0)
        expected = n_gas * R_GAS * 300.0 / (2.0 - v_liq)
        assert state["P"] == pytest.approx(expected, rel=1e-12)
        assert inlet_outlet["P"] == pytest.approx(expected, rel=1e-12)
        assert tank.P == pytest.approx(expected, rel=1e-12)
        assert state["gas_moles"] == pytest.approx(n_gas, rel=1e-12)

    def test_gas_cushion_pressure_falls_when_draining(self):
        tank = _make_tank(pressure_mode="gas_cushion")
        _, state = self._step(tank, F_in=0.0, F_out=1.0)
        assert state["P"] < 1.0e6

    def test_run_dynamic_gas_cushion_pressure_series(self):
        """``Tank.run_dynamic`` (solve_ivp path) also evolves the pressure."""
        tank = _make_tank(
            pressure_mode="gas_cushion",
            density=997.0,
            molar_mass=0.018,
            cp=75.3,
        )
        times = [0.0, 1.0, 2.0]
        inlet_ts = {
            "time": times,
            "T": [300.0] * 3,
            "P": [1.0e6] * 3,
            "flowrate": [2.0] * 3,
            "z": {"Water": [1.0] * 3},
        }
        outlet = tank.run_dynamic(inlet_ts, (0.0, 2.0), times, solver=None)
        P = outlet["P"]
        assert P[0] == pytest.approx(1.0e6, rel=1e-9)
        assert P[-1] > P[0]  # net inflow compresses the gas cushion


# ---------------------------------------------------------------------------
# Network boundary feedback
# ---------------------------------------------------------------------------


class TestBoundaryPressureUpdate:
    def test_set_boundary_pressure_changes_solution(self):
        valve = HydraulicElement(
            "v",
            "valve",
            "hi",
            "lo",
            {"cv": 2e-6, "opening": 1.0, "valve_function": "linear", "alpha": 100.0},
        )
        net = HydraulicNetwork(
            elements=[valve],
            fixed_pressures={"hi": 2e5, "lo": 1e5},
            free_nodes=[],
        )
        flow_before = net.solve().flow("v")
        updated = net.set_boundary_pressure(["hi"], 3e5)
        assert updated == {"hi"}
        flow_after = net.solve().flow("v")
        # F = Cv*f*sqrt(dp): sqrt(2) higher pressure drop -> sqrt(2) more flow.
        assert flow_after == pytest.approx(flow_before * math.sqrt(2.0), rel=1e-6)

    def test_unknown_streams_are_ignored(self):
        valve = HydraulicElement(
            "v",
            "valve",
            "hi",
            "lo",
            {"cv": 2e-6, "opening": 1.0, "valve_function": "linear", "alpha": 100.0},
        )
        net = HydraulicNetwork(
            elements=[valve],
            fixed_pressures={"hi": 2e5, "lo": 1e5},
            free_nodes=[],
        )
        assert net.set_boundary_pressure(["not_a_boundary"], 1.0) == set()


# ---------------------------------------------------------------------------
# End-to-end: evolving tank pressure feeds the next hydraulic solve
# ---------------------------------------------------------------------------


def _gas_cushion_loop_config():
    """Two tanks joined by a valve and a pump; the high-pressure tank cushions."""
    return {
        "metadata": {"name": "gas-cushion-loop"},
        "streams": {},
        "units": {
            "hp_tank": {
                "type": "Tank",
                "in": ["pump_out"],
                "out": ["hp_out"],
                "outlet_flow": 1.0,
                "initial_n": {"Water": 100.0},
                "initial_T": 300.0,
                "P": 2.0e5,
                "pressure_mode": "gas_cushion",
                "volume": 1.0,
                "density": 997.0,
                "molar_mass": 0.018,
                "cp": 75.3,
            },
            "hp_valve": {
                "type": "Valve",
                "in": "hp_out",
                "out": "lp_in",
                "Cv": 0.01,
                "valve_opening": 0.5,
                "valve_function": "linear",
            },
            "lp_tank": {
                "type": "Tank",
                "in": ["lp_in"],
                "out": ["lp_out"],
                "outlet_flow": 1.0,
                "initial_n": {"Water": 500.0},
                "initial_T": 300.0,
                "P": 1.0e5,
                "cp": 75.3,
            },
            "pump": {
                "type": "Pump",
                "in": "lp_out",
                "out": "pump_out",
                "efficiency": 0.8,
                "molar_volume": 1.8e-5,
                "cp": 75.3,
                "pump_curve": {
                    "flow": [0.0, 1.0, 2.0],
                    "delta_p": [160000.0, 120000.0, 80000.0],
                },
            },
        },
        "simulation": {
            "mode": "dynamic",
            "t0": 0.0,
            "tf": 5.0,
            "dt": 1.0,
            "hydraulics": {"enabled": True, "tol": 1e-8, "max_iter": 200, "flow_scale": 1.0},
        },
    }


class TestGasCushionDynamicLoop:
    def test_hp_tank_pressure_evolves_with_inventory(self):
        """The low-pressure tank drains into the high-pressure one (or vice
        versa); its pressure must move, and the fixed tank must not."""
        results = Flowsheet(_gas_cushion_loop_config()).run()
        hp_P = results["hp_out"]["P"]
        lp_P = results["lp_out"]["P"]
        assert hp_P[0] == pytest.approx(2.0e5, rel=1e-9)
        assert hp_P[-1] != pytest.approx(hp_P[0], rel=1e-12)
        # The fixed-pressure tank stays put.
        assert lp_P[-1] == pytest.approx(1.0e5, rel=1e-12)
        # Pressure is finite and physical.
        assert all(math.isfinite(p) and p > 0.0 for p in hp_P)
