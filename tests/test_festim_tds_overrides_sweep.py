"""Hermetic tests for FESTIM inline overrides, version pinning, and sweeps.

Exercises the real :mod:`processforge` entry points against the shared fake
``festim`` package (``tests/_festim_fakes.py``), so no FESTIM worker, provider
URL, or installed FESTIM runtime is required.

Coverage:

* static override validation (unknown keys, bad targets) via
  :func:`processforge.engine_config.validate_engine_overrides`;
* fail-fast handling of an unsatisfiable ``engine_version`` pin;
* override application + provenance / effective-settings recorded in the run
  manifest;
* an intent-vs-override parameter sweep whose observables are read from the
  *built* FESTIM model (``_FESTIM_CTRL``) and the persisted manifest;
* effective-config hash equivalence for flat vs. scoped override syntax.
"""

from __future__ import annotations

import copy
import json
from pathlib import Path
from typing import Any

import pytest

from _festim_fakes import _FESTIM_CTRL
from processforge import engine_config as ec
from processforge.cli.persist import flowsheet_hash
from processforge.engine_config import (
    prepare_engine_config,
    validate_engine_overrides,
)
from processforge.providers import manager as provider_manager
from processforge.providers import registry
from processforge.runner import EngineOverrideError, run_flowsheet

TDS_FLOWSHEET = (
    Path(__file__).resolve().parents[1] / "flowsheets" / "festim" / "tds_tungsten.json"
)
FESTIM_VERSION = "2.0.0"

TRAP1_N = 135.99814960153805
TRAP2_N = 41.84558449278094
EP1 = 0.87
EP2 = 1.0

BASELINE_MESH_VERTICES = 200 + 300 + 200
FINE_MESH_VERTICES = 300 + 400 + 250


# ---------------------------------------------------------------------------
# Fixtures / helpers
# ---------------------------------------------------------------------------


@pytest.fixture
def local_festim(monkeypatch):
    """Make FESTIM behave like a locally-installed engine with a known version."""
    monkeypatch.setattr(registry, "is_containerized", lambda _t: False)
    monkeypatch.setattr(provider_manager, "is_containerized", lambda _t: False)
    monkeypatch.setattr("processforge.runner.is_containerized", lambda _t: False)
    monkeypatch.setattr(
        ec,
        "resolve_engine_version",
        lambda engine: FESTIM_VERSION if engine == "festim" else None,
    )


def _make_config(
    *,
    trap1_n: float | None = None,
    trap2_n: float | None = None,
    ep1: float | None = None,
    ep2: float | None = None,
    festim_overrides: Any = None,
    engine_version: str | None = ">=2.0",
) -> dict[str, Any]:
    """Load the shipped TDS flowsheet and apply in-memory mutations.

    A fresh dict is deserialised on every call, so the swapped-in file is never
    mutated and sweep cases stay independent.
    """
    config = json.loads(TDS_FLOWSHEET.read_text())
    # The TDS unit's implicit thermo provider is CoolProp; declare it so the
    # flowsheet validator accepts the config (TDS itself runs on FESTIM).
    config["providers"]["coolprop"] = {"type": "coolprop"}
    unit = config["units"]["tds_solver"]
    solver = unit["solver_config"]

    if trap1_n is not None:
        solver["implicit_species"][0]["n"] = trap1_n
    if trap2_n is not None:
        solver["implicit_species"][1]["n"] = trap2_n
    if ep1 is not None:
        solver["reactions"][0]["E_p"] = ep1
    if ep2 is not None:
        solver["reactions"][1]["E_p"] = ep2
    if festim_overrides is not None:
        unit["festim_overrides"] = copy.deepcopy(festim_overrides)
    if engine_version is not None:
        config["providers"]["festim"]["engine_version"] = engine_version
    return config


def _run(config: dict[str, Any], outputs_dir: Path):
    """Run a flowsheet and return ``(result, built_model_record, manifest)``."""
    _FESTIM_CTRL.reset(sensitivity=True)
    result = run_flowsheet(config, outputs_dir=str(outputs_dir), no_plot=True)
    assert result.status == "converged"
    built = _FESTIM_CTRL.last()
    assert built is not None, "the fake FESTIM backend was never invoked"
    manifest = json.loads(Path(result.manifest_path).read_text())
    return result, built, manifest


# ---------------------------------------------------------------------------
# 1. Static validation
# ---------------------------------------------------------------------------


def test_static_validation_rejects_unknown_keys_and_bad_targets() -> None:
    errors = validate_engine_overrides(
        _make_config(festim_overrides={"nonexistent_festim_param": 123})
    )
    assert any(
        "unknown unit-scope override key 'nonexistent_festim_param'" in e
        for e in errors
    ), errors

    errors = validate_engine_overrides(
        _make_config(
            festim_overrides=[
                {"targets": ["wrong_unit_name"], "values": {"atol": 1e-12}}
            ]
        )
    )
    assert any(
        "incompatible override target 'wrong_unit_name'" in e for e in errors
    ), errors


# ---------------------------------------------------------------------------
# 2. Version-pin fail-fast
# ---------------------------------------------------------------------------


def test_unsatisfied_engine_version_pin_fails_fast(
    local_festim, fake_festim, tmp_path, monkeypatch
) -> None:
    monkeypatch.setenv("PROCESSFORGE_OUTPUT_DIR", str(tmp_path / "out"))
    config = _make_config(
        engine_version="==999.0.0",
        festim_overrides={"atol": 1e-12},
    )

    _FESTIM_CTRL.reset()
    with pytest.raises(
        EngineOverrideError,
        match=r"version pin '==999\.0\.0' is not satisfied",
    ):
        run_flowsheet(config, no_plot=True)

    # The pin must be rejected before any FESTIM model is built.
    assert _FESTIM_CTRL.calls == []


# ---------------------------------------------------------------------------
# 3. Override application, provenance & effective settings
# ---------------------------------------------------------------------------


def test_overrides_update_effective_settings_and_provenance(
    local_festim, fake_festim, tmp_path, monkeypatch
) -> None:
    monkeypatch.setenv("PROCESSFORGE_OUTPUT_DIR", str(tmp_path / "out"))
    flowsheet_before = TDS_FLOWSHEET.read_text()

    config = _make_config(
        festim_overrides=[
            {
                "values": {
                    "atol": 1e-12,
                    "rtol": 1e-11,
                    "stepsize": {
                        "initial_value": 0.25,
                        "growth_factor": 1.05,
                        "cutback_factor": 0.85,
                        "target_nb_iterations": 5,
                        "max_stepsize": {
                            "type": "after_t",
                            "after_t": 450,
                            "value": 0.25,
                        },
                        "milestones": [400, 450, 500],
                    },
                }
            },
            # Version-gated block that must be skipped against resolved 2.0.0.
            {"versions": ["<1.0.0"], "values": {"atol": 1e-20}},
        ]
    )

    result, built, manifest = _run(config, tmp_path / "out")

    # The shipped flowsheet is only mutated in memory.
    assert TDS_FLOWSHEET.read_text() == flowsheet_before

    # -- Built FESTIM model carried the effective numerical settings. --
    assert built["atol"] == 1e-12
    assert built["rtol"] == 1e-11
    assert built["step_initial"] == pytest.approx(0.25)

    prov = manifest["provenance"]
    effective_unit = prov["effective_config"]["units"]["tds_solver"]
    solver = effective_unit["solver_config"]

    # -- Effective config: override merged, control block stripped. --
    assert solver["atol"] == 1e-12
    assert solver["rtol"] == 1e-11
    assert solver["stepsize"]["initial_value"] == 0.25
    assert solver["atol"] != 1e-20  # version-gated (<1.0.0) block skipped
    assert "festim_overrides" not in effective_unit

    # -- Override audit trail. --
    applied = prov["applied_overrides"]
    assert len(applied) == 1
    assert applied[0]["source"] == "festim_overrides"
    assert applied[0]["values"]["atol"] == 1e-12

    # -- Pinned + resolved versions. --
    festim_versions = prov["engine_versions"]["providers"]["festim"]
    assert festim_versions["pinned_version"] == ">=2.0"
    assert festim_versions["resolved_version"] == FESTIM_VERSION

    # -- Explicit effective settings are nested (solver / time_stepping). --
    effective_settings = prov["effective_settings"]["tds_solver"]
    assert effective_settings["solver"]["atol"] == 1e-12
    assert effective_settings["solver"]["rtol"] == 1e-11
    assert effective_settings["time_stepping"]["stepsize"][
        "initial_value"
    ] == pytest.approx(0.25)

    assert manifest["run_id"] == result.run_id


# ---------------------------------------------------------------------------
# 4. Parameter sweep: intent vs. festim_overrides abstraction
# ---------------------------------------------------------------------------


SWEEP_POINTS = [
    pytest.param(
        {
            "name": "baseline",
            "trap1_n": TRAP1_N,
            "trap2_n": TRAP2_N,
            "ep1": EP1,
            "ep2": EP2,
            "festim_overrides": None,
            "expect": {
                "trap_densities": [TRAP1_N, TRAP2_N],
                "detrapping_energies": [EP1, EP2],
                "num_vertices": BASELINE_MESH_VERTICES,
                "atol": 1e-10,
                "rtol": 1e-10,
                "max_iterations": 30,
                "step_initial": 0.5,
                "milestones": [400, 450, 500],
                "overrides_applied": 0,
            },
        },
        id="baseline",
    ),
    pytest.param(
        {
            "name": "intent_double_trap1_density",
            "trap1_n": 2 * TRAP1_N,  # physical intent, not an override
            "trap2_n": TRAP2_N,
            "ep1": EP1,
            "ep2": EP2,
            "festim_overrides": None,
            "expect": {
                "trap_densities": [2 * TRAP1_N, TRAP2_N],
                "detrapping_energies": [EP1, EP2],
                "num_vertices": BASELINE_MESH_VERTICES,
                "atol": 1e-10,
                "rtol": 1e-10,
                "max_iterations": 30,
                "step_initial": 0.5,
                "milestones": [400, 450, 500],
                "overrides_applied": 0,
            },
        },
        id="intent_double_trap1_density",
    ),
    pytest.param(
        {
            "name": "intent_higher_detrapping_energy",
            "trap1_n": TRAP1_N,
            "trap2_n": TRAP2_N,
            "ep1": 0.95,  # physical intent, not an override
            "ep2": 1.05,
            "festim_overrides": None,
            "expect": {
                "trap_densities": [TRAP1_N, TRAP2_N],
                "detrapping_energies": [0.95, 1.05],
                "num_vertices": BASELINE_MESH_VERTICES,
                "atol": 1e-10,
                "rtol": 1e-10,
                "max_iterations": 30,
                "step_initial": 0.5,
                "milestones": [400, 450, 500],
                "overrides_applied": 0,
            },
        },
        id="intent_higher_detrapping_energy",
    ),
    pytest.param(
        {
            "name": "override_finer_mesh_and_tighter_tol",
            "trap1_n": TRAP1_N,
            "trap2_n": TRAP2_N,
            "ep1": EP1,
            "ep2": EP2,
            "festim_overrides": {
                "atol": 1e-12,
                "rtol": 1e-12,
                "mesh": {
                    "segments": [
                        {"start": 0.0, "stop": 30e-9, "num": 300},
                        {"start": 30e-9, "stop": 3e-6, "num": 400},
                        {"start": 3e-6, "stop": 20e-6, "num": 250},
                    ]
                },
            },
            "expect": {
                "trap_densities": [TRAP1_N, TRAP2_N],
                "detrapping_energies": [EP1, EP2],
                "num_vertices": FINE_MESH_VERTICES,
                "atol": 1e-12,
                "rtol": 1e-12,
                "max_iterations": 30,
                "step_initial": 0.5,
                "milestones": [400, 450, 500],
                "overrides_applied": 1,
            },
        },
        id="override_finer_mesh_and_tighter_tol",
    ),
    pytest.param(
        {
            "name": "version_gated_skip",
            "trap1_n": TRAP1_N,
            "trap2_n": TRAP2_N,
            "ep1": EP1,
            "ep2": EP2,
            "festim_overrides": [{"versions": ["<1.0.0"], "values": {"atol": 1e-20}}],
            "expect": {
                "trap_densities": [TRAP1_N, TRAP2_N],
                "detrapping_energies": [EP1, EP2],
                "num_vertices": BASELINE_MESH_VERTICES,
                "atol": 1e-10,
                "rtol": 1e-10,
                "max_iterations": 30,
                "step_initial": 0.5,
                "milestones": [400, 450, 500],
                "overrides_applied": 0,
            },
        },
        id="version_gated_skip",
    ),
]


@pytest.mark.parametrize("point", SWEEP_POINTS)
def test_sweep_point_carries_intent_and_overrides(
    point, local_festim, fake_festim, tmp_path, monkeypatch
) -> None:
    outputs = tmp_path / point["name"]
    monkeypatch.setenv("PROCESSFORGE_OUTPUT_DIR", str(outputs))

    config = _make_config(
        trap1_n=point["trap1_n"],
        trap2_n=point["trap2_n"],
        ep1=point["ep1"],
        ep2=point["ep2"],
        festim_overrides=point["festim_overrides"],
    )
    result, built, manifest = _run(config, outputs)
    expect = point["expect"]

    # -- Built FESTIM model reflects intent + effective override values. --
    assert built["trap_densities"] == pytest.approx(expect["trap_densities"])
    assert built["detrapping_energies"] == pytest.approx(expect["detrapping_energies"])
    assert built["num_vertices"] == expect["num_vertices"]
    assert built["atol"] == expect["atol"]
    assert built["rtol"] == expect["rtol"]
    assert built["max_iterations"] == expect["max_iterations"]
    assert built["step_initial"] == pytest.approx(expect["step_initial"])
    assert list(built["milestones"]) == list(expect["milestones"])

    # -- Surrogate observable exported into the manifest. --
    flux_fields = [
        field
        for field in manifest["units"]["tds_solver"]["fields"]
        if field["name"] == "H flux surface 1"
    ]
    assert flux_fields, "surface-flux field missing from the manifest"
    assert float(flux_fields[0]["quantity"]["value"][0]) == pytest.approx(
        built["peak_flux"]
    )

    # -- Effective config: intent preserved, overrides merged + stripped. --
    prov = manifest["provenance"]
    effective_unit = prov["effective_config"]["units"]["tds_solver"]
    solver = effective_unit["solver_config"]
    assert solver["implicit_species"][0]["n"] == pytest.approx(point["trap1_n"])
    assert solver["reactions"][0]["E_p"] == pytest.approx(point["ep1"])
    assert solver["atol"] == expect["atol"]
    assert solver["rtol"] == expect["rtol"]
    assert "festim_overrides" not in effective_unit

    applied = prov["applied_overrides"]
    assert len(applied) == expect["overrides_applied"]
    if applied:
        assert applied[0]["source"] == "festim_overrides"

    # -- Provenance + run isolation. --
    assert manifest["run_id"] == result.run_id
    festim_versions = prov["engine_versions"]["providers"]["festim"]
    assert festim_versions["pinned_version"] == ">=2.0"
    assert festim_versions["resolved_version"] == FESTIM_VERSION

    assert Path(result.archive_path).resolve().is_relative_to(outputs.resolve())
    assert Path(result.manifest_path).resolve().is_relative_to(outputs.resolve())


def test_surrogate_responds_to_intent_but_not_solver_only_overrides(
    local_festim, fake_festim, tmp_path
) -> None:
    def peak(config: dict[str, Any], name: str) -> float:
        _, built, _ = _run(config, tmp_path / name)
        return built["peak_flux"]

    baseline = peak(_make_config(), "baseline")
    double_trap = peak(_make_config(trap1_n=2 * TRAP1_N), "double_trap")
    higher_ep = peak(_make_config(ep1=0.95, ep2=1.05), "higher_ep")
    finer_mesh = peak(
        _make_config(
            festim_overrides={
                "mesh": {
                    "segments": [
                        {"start": 0.0, "stop": 30e-9, "num": 300},
                        {"start": 30e-9, "stop": 3e-6, "num": 400},
                        {"start": 3e-6, "stop": 20e-6, "num": 250},
                    ]
                }
            }
        ),
        "finer_mesh",
    )
    solver_only = peak(
        _make_config(festim_overrides={"atol": 1e-12, "rtol": 1e-12}),
        "solver_only",
    )

    assert double_trap > baseline, (
        "doubling trap density should raise the TDS peak: "
        f"{double_trap:.6f} vs {baseline:.6f}"
    )
    assert higher_ep < baseline, (
        "higher detrapping energy should lower the TDS peak: "
        f"{higher_ep:.6f} vs {baseline:.6f}"
    )
    assert finer_mesh > baseline, (
        "refining the mesh should raise the TDS peak toward the fine limit: "
        f"{finer_mesh:.6f} vs {baseline:.6f}"
    )
    assert solver_only == pytest.approx(baseline), (
        "solver-only overrides must not change the physical peak: "
        f"{solver_only:.6f} vs {baseline:.6f}"
    )


# ---------------------------------------------------------------------------
# 5. Declarative separation: flat vs. scoped syntax, same effective semantics
# ---------------------------------------------------------------------------


def test_flat_and_scoped_overrides_with_same_values_share_effective_hash(
    local_festim,
) -> None:
    flat = _make_config(festim_overrides={"atol": 1e-11, "rtol": 1e-11})
    scoped = _make_config(
        festim_overrides=[
            {
                "targets": ["tds_solver"],
                "values": {"atol": 1e-11, "rtol": 1e-11},
            }
        ]
    )

    effective_flat, shared_flat = prepare_engine_config(flat)
    effective_scoped, shared_scoped = prepare_engine_config(scoped)

    assert "festim_overrides" not in effective_flat["units"]["tds_solver"]
    assert effective_flat["units"]["tds_solver"]["solver_config"]["atol"] == 1e-11
    assert [a["source"] for a in shared_flat.applied_overrides] == ["festim_overrides"]
    assert [a["source"] for a in shared_scoped.applied_overrides] == [
        "festim_overrides"
    ]

    # Different syntax, identical effective config -> identical hash.
    assert flowsheet_hash(effective_flat) == flowsheet_hash(effective_scoped)

    # Negative control: different effective values must hash differently.
    different = _make_config(festim_overrides={"atol": 1e-13, "rtol": 1e-11})
    effective_different, _ = prepare_engine_config(different)
    assert flowsheet_hash(effective_different) != flowsheet_hash(effective_flat)
