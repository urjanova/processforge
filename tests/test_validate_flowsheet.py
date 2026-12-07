"""Tests for flowsheet stream-connectivity and provider-reference validation."""
import json
from pathlib import Path

import pytest
from loguru import logger

from processforge.utils.validate_flowsheet import (
    _check_provider_references,
    _validate_config_impl,
    check_stream_connectivity,
    validate_flowsheet_dict,
)


_REPO_ROOT = Path(__file__).resolve().parents[1]
_TDS_FLOWSHEET = _REPO_ROOT / "flowsheets" / "festim" / "tds_tungsten.json"


@pytest.fixture
def log_output():
    """Capture loguru output into a list of strings."""
    messages: list[str] = []
    handler_id = logger.add(lambda m: messages.append(str(m)), format="{message}")
    yield messages
    logger.remove(handler_id)



def _tds_config_without_coolprop():
    """Load the FESTIM TDS flowsheet and remove its coolprop provider.

    This reproduces the no-coolprop case where thermo references must be
    explicit — the case that used to reject stream-less SolverUnits.
    """
    config = json.loads(_TDS_FLOWSHEET.read_text(encoding="utf-8"))
    config["providers"].pop("coolprop", None)
    return config


def _closed_loop(initial_n=True):
    """A feed-less loop: tank -> pipe -> pump -> pipe -> tank."""
    tank = {
        "type": "Tank",
        "in": "after_pipe_2",
        "out": "tank_out",
    }
    if initial_n:
        tank["initial_n"] = {"Water": 1.0}
    return {
        "streams": {},
        "units": {
            "tank_1": tank,
            "pipe_1": {
                "type": "Pipes",
                "in": "tank_out",
                "out": "after_pipe_1",
            },
            "pump_1": {
                "type": "Pump",
                "in": "after_pipe_1",
                "out": "after_pump",
            },
            "pipe_2": {
                "type": "Pipes",
                "in": "after_pump",
                "out": "after_pipe_2",
            },
        },
    }


def test_feedless_dynamic_closed_loop_is_connected():
    config = _closed_loop()
    config["simulation"] = {"mode": "dynamic"}

    # Returns None on success; raises ValueError on any failure.
    assert check_stream_connectivity(config) is None


def test_feedless_dynamic_loop_without_initial_n_is_unreachable():
    config = _closed_loop(initial_n=False)
    config["simulation"] = {"mode": "dynamic"}

    with pytest.raises(ValueError, match="Unreachable units detected"):
        check_stream_connectivity(config)


def test_feedless_steady_loop_is_unreachable():
    config = _closed_loop()
    config["simulation"] = {"mode": "steady"}

    with pytest.raises(ValueError, match="Unreachable units detected"):
        check_stream_connectivity(config)


def test_disconnected_island_is_still_reported():
    config = {
        "streams": {"feed": {}},
        "simulation": {"mode": "dynamic"},
        "units": {
            "pump_1": {"type": "Pump", "in": "feed", "out": "after_pump"},
            "pipe_1": {"type": "Pipes", "in": "loop_a", "out": "loop_b"},
            "pump_2": {"type": "Pump", "in": "loop_b", "out": "loop_a"},
        },
    }

    with pytest.raises(ValueError, match="Unreachable units detected") as excinfo:
        check_stream_connectivity(config)

    message = str(excinfo.value)
    assert "pipe_1" in message
    assert "pump_2" in message
    assert "pump_1" not in message


def test_feed_based_flowsheet_still_passes():
    config = {
        "streams": {"feed": {}},
        "simulation": {"mode": "steady"},
        "units": {
            "pump_1": {"type": "Pump", "in": "feed", "out": "after_pump"},
            "pipe_1": {"type": "Pipes", "in": "after_pump", "out": "after_pipe"},
            "valve_1": {"type": "Valve", "in": "after_pipe", "out": "product"},
        },
    }

    assert check_stream_connectivity(config) is None


# ---------------------------------------------------------------------------
# Provider references — thermo_provider requirement
# ---------------------------------------------------------------------------


def test_solver_unit_without_outlets_does_not_require_thermo_provider():
    config = _tds_config_without_coolprop()
    assert "coolprop" not in config["providers"]
    assert "thermo_provider" not in config["units"]["tds_solver"]

    # The full pipeline (schema + all semantic checks) must accept the flowsheet.
    assert _validate_config_impl(config, "tds_tungsten.json") is config


def test_stream_producing_unit_still_requires_thermo_provider():
    config = _tds_config_without_coolprop()
    config["units"]["tds_solver"]["out"] = "tds_out"

    with pytest.raises(ValueError, match="omits 'thermo_provider'"):
        _check_provider_references(config)


def test_declared_stream_still_requires_thermo_provider():
    config = _tds_config_without_coolprop()
    config["streams"]["feed"] = {"components": {"H2": 1.0}}

    with pytest.raises(ValueError, match="Stream 'feed' omits 'thermo_provider'"):
        _check_provider_references(config)


def test_unknown_explicit_thermo_provider_is_still_rejected():
    config = _tds_config_without_coolprop()
    config["units"]["tds_solver"]["thermo_provider"] = "mystery"

    with pytest.raises(ValueError, match="references thermo_provider 'mystery'"):
        _check_provider_references(config)


def test_schema_error_reports_full_path(log_output):
    """A $ref-nested schema failure must name the owning unit, not just the entry."""
    config = json.loads(_TDS_FLOWSHEET.read_text(encoding="utf-8"))
    config["units"]["tds_solver"]["festim_overrides"] = [
        {"values": {"atol": 1e-12}, "versions": ">=2.0,<2.1"}
    ]

    with pytest.raises(SystemExit):
        validate_flowsheet_dict(config, "bare-versions.json")

    path_lines = [m for m in log_output if "Path:" in m]
    assert len(path_lines) == 1
    assert "units → tds_solver → festim_overrides → 0 → versions" in path_lines[0]
    assert "is not of type 'array'" in "".join(log_output)
