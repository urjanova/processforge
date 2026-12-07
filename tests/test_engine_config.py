"""Tests for inline engine overrides, version pinning, and provenance.

Covers the contract implemented in :mod:`processforge.engine_config`:

* schema acceptance/rejection of ``engine_version`` + override blocks,
* static pre-run validation (unknown keys, incompatible targets/aliases),
* runtime preparation (version resolution, override application, audit trail),
* provenance recorded on :class:`~processforge.types.RunInfo` and the Zarr
  ``run_info`` group,
* container-client version probing against the configured URL.
"""
from __future__ import annotations

import json
import urllib.request
from pathlib import Path
from types import SimpleNamespace

import pytest
import zarr
from pydantic import ValidationError

from processforge import engine_config as ec
from processforge._schema import load_flowsheet_schema
from processforge.cli.common import build_run_metadata
from processforge.engine_config import (
    EngineConfigError,
    SharedPreparation,
    prepare_engine_config,
    validate_engine_overrides,
)
from processforge.provenance import build_run_info
from processforge.providers import registry
from processforge.providers.container_client import ContainerProviderClient
from processforge.providers.manager import build_provider_map
from processforge.providers.engine_version import version_matches
from processforge.result import save_results_zarr, summarize_zarr_store
from processforge.state import StateManager
from processforge.types import (
    CrossSectionsStatus,
    FlowsheetConfig,
    RunInfo,
    UnitConfig,
)

from jsonschema import validate as jsonschema_validate

RESOLVED_OPENMC = "0.15.3"


# ---------------------------------------------------------------------------
# Fixtures / helpers
# ---------------------------------------------------------------------------


@pytest.fixture
def local_openmc(monkeypatch):
    """Make OpenMC behave like a locally-installed engine with a known version."""
    monkeypatch.setattr(registry, "is_containerized", lambda _t: False)
    monkeypatch.setattr(
        ec,
        "resolve_engine_version",
        lambda engine: RESOLVED_OPENMC if engine == "openmc" else None,
    )


def _config(**provider_extra) -> dict:
    return {
        "metadata": {"name": "engine-config-test", "version": "1.0"},
        "providers": {
            "openmc": {
                "type": "openmc",
                "url": "http://worker:9001",
                **provider_extra,
            }
        },
        "streams": {},
        "units": {
            "solver": {
                "type": "SolverUnit",
                "provider": "openmc",
                "sim_type": "eigenvalue_reactor",
                "solver_config": {"batches": 20},
            }
        },
        "simulation": {"mode": "steady"},
    }


def _assert_schema_valid(config: dict) -> None:
    jsonschema_validate(instance=config, schema=load_flowsheet_schema())


# ---------------------------------------------------------------------------
# Schema
# ---------------------------------------------------------------------------


def test_schema_accepts_flat_provider_override():
    config = _config(overrides={"output_dir": "outputs/openmc-alternate"})
    _assert_schema_valid(config)


def test_schema_accepts_scoped_unit_override():
    config = _config()
    config["units"]["solver"]["openmc_overrides"] = [
        {
            "values": {"batches": 100},
            "versions": [">=0.15", "<1.0"],
            "targets": ["unit:solver", "engine:openmc"],
        }
    ]
    _assert_schema_valid(config)


def test_schema_accepts_engine_version_alias():
    config = _config(engine_version="0.15.3")
    config["units"]["solver"]["version"] = ">=0.15"
    _assert_schema_valid(config)


def test_schema_rejects_malformed_scoped_entry():
    config = _config()
    config["units"]["solver"]["openmc_overrides"] = [{"values": "not-a-map"}]
    with pytest.raises(Exception):
        _assert_schema_valid(config)


def test_schema_rejects_entry_with_unknown_key():
    config = _config()
    config["units"]["solver"]["openmc_overrides"] = [
        {"values": {"batches": 5}, "bogus": True}
    ]
    with pytest.raises(Exception):
        _assert_schema_valid(config)


def test_schema_rejects_entry_missing_values():
    config = _config()
    config["units"]["solver"]["openmc_overrides"] = [{"versions": [">=0.15"]}]
    with pytest.raises(Exception):
        _assert_schema_valid(config)


def test_schema_rejects_empty_override_block():
    with pytest.raises(Exception):
        _assert_schema_valid(_config(overrides={}))


# ---------------------------------------------------------------------------
# Static validation
# ---------------------------------------------------------------------------


def test_static_validation_accepts_valid_blocks():
    config = _config(engine_version=">=0.15", overrides={"output_dir": "out"})
    config["units"]["solver"]["openmc_overrides"] = {"batches": 50}
    assert validate_engine_overrides(config) == []


def test_static_validation_unknown_provider_key():
    errors = validate_engine_overrides(_config(overrides={"nope": 1}))
    assert any("unknown provider-scope override key 'nope'" in e for e in errors)


def test_static_validation_unknown_unit_key():
    config = _config()
    config["units"]["solver"]["overrides"] = {"nope": 1}
    errors = validate_engine_overrides(config)
    assert any("unknown unit-scope override key 'nope'" in e for e in errors)


@pytest.mark.parametrize(
    ("reserved", "flat_value"),
    [
        ("values", {"batches": 100}),
        ("versions", [">=0.15"]),
        ("targets", ["unit:solver"]),
    ],
)
def test_static_validation_rejects_reserved_flat_map_keys(reserved, flat_value):
    """A flat-map dict using scoped-entry keys must be wrapped in a list."""
    errors = validate_engine_overrides(_config(overrides={reserved: flat_value}))
    assert any(
        "flat-map shorthand" in e and reserved in e for e in errors
    )


def test_prepare_rejects_reserved_flat_map_keys():
    """The runtime path rejects the same malformed shorthand."""
    with pytest.raises(EngineConfigError, match="flat-map shorthand"):
        prepare_engine_config(_config(overrides={"values": {"batches": 100}}))


@pytest.mark.parametrize(
    ("field", "value"),
    [("versions", ">=0.15"), ("targets", "unit:solver")],
)
def test_prepare_rejects_bare_string_scopes(field, value):
    """Scoped-entry fields must be lists; bare strings are no longer normalized."""
    config = _config()
    config["units"]["solver"]["openmc_overrides"] = [
        {"values": {"batches": 5}, field: value}
    ]

    with pytest.raises(
        EngineConfigError, match=f"'{field}' must be a list of strings"
    ):
        prepare_engine_config(config)


def test_static_validation_deployment_key_rejected():
    errors = validate_engine_overrides(_config(overrides={"url": "http://evil"}))
    assert any("deployment key" in e for e in errors)


def test_static_validation_mismatched_engine_alias():
    errors = validate_engine_overrides(_config(festim_overrides={"output_dir": "x"}))
    assert any("incompatible override target" in e for e in errors)


def test_static_validation_generic_and_engine_blocks_conflict():
    config = _config(
        overrides={"output_dir": "a"}, openmc_overrides={"output_dir": "b"}
    )
    errors = validate_engine_overrides(config)
    assert any("use one override block per owner" in e for e in errors)


def test_static_validation_conflicting_pins():
    errors = validate_engine_overrides(
        _config(engine_version="0.15", version="0.16")
    )
    assert any("conflicting pins" in e for e in errors)


def test_static_validation_invalid_specifier():
    errors = validate_engine_overrides(_config(engine_version="not-a-version"))
    assert any("invalid PEP 440 version pin" in e for e in errors)


def test_static_validation_unknown_target():
    config = _config()
    config["units"]["solver"]["openmc_overrides"] = [
        {"values": {"batches": 5}, "targets": ["unit:missing"]}
    ]
    errors = validate_engine_overrides(config)
    assert any("references unknown unit" in e for e in errors)


def test_static_validation_incompatible_target_scope():
    config = _config()
    config["providers"]["openmc"]["overrides"] = [
        {"values": {"output_dir": "x"}, "targets": ["unit:solver"]}
    ]
    errors = validate_engine_overrides(config)
    assert any("incompatible with provider scope" in e for e in errors)


def test_static_validation_rejects_cross_engine_target():
    config = _config()
    config["providers"]["idaes"] = {"type": "idaes"}
    config["units"]["other"] = {
        "type": "SolverUnit",
        "provider": "idaes",
        "sim_type": "steady",
        "solver_config": {},
    }
    config["units"]["solver"]["openmc_overrides"] = [
        {"values": {"batches": 5}, "targets": ["unit:other"]}
    ]
    errors = validate_engine_overrides(config)
    assert any("incompatible override target" in e for e in errors)


def test_static_validation_rejects_override_without_provider():
    config = _config()
    config["providers"] = {}
    config["units"]["solver"]["openmc_overrides"] = {"batches": 5}
    errors = validate_engine_overrides(config)
    assert any("no provider could be resolved" in e for e in errors)


def test_static_validation_engine_without_unit_overrides():
    """Cantera declares no override contract at all — both scopes must fail fast.

    IDAES and CoolProp *do* support unit-scoped overrides (hydraulic
    unit-block keys, ``unit_merge_target='block'``), so this check pins the
    negative case on an engine that explicitly declares no contract.
    """
    config = {
        "metadata": {"name": "t", "version": "1.0"},
        "providers": {"cantera": {"type": "cantera"}},
        "streams": {},
        "units": {
            "heater": {
                "type": "SolverUnit",
                "provider": "cantera",
                "sim_type": "steady",
                "solver_config": {},
                "overrides": {"mechanism": "gri30.yaml"},
            }
        },
        "simulation": {"mode": "steady"},
    }
    errors = validate_engine_overrides(config)
    assert any("does not support inline overrides" in e for e in errors)


# ---------------------------------------------------------------------------
# Preparation
# ---------------------------------------------------------------------------


def test_prepare_resolves_versions_for_providers_and_units(local_openmc):
    effective, shared = prepare_engine_config(_config())

    assert shared.engine_versions["providers"]["openmc"] == {
        "engine": "openmc",
        "pinned_version": None,
        "resolved_version": RESOLVED_OPENMC,
    }
    assert shared.engine_versions["units"]["solver"] == {
        "engine": "openmc",
        "pinned_version": None,
        "resolved_version": RESOLVED_OPENMC,
    }
    assert shared.applied_overrides == []
    # The input config is not mutated.
    assert "overrides" not in effective["providers"]["openmc"]
    assert effective["providers"]["openmc"]["url"] == "http://worker:9001"


def test_prepare_applies_provider_scope_override(local_openmc):
    original = _config(overrides={"output_dir": "outputs/alt"})
    effective, shared = prepare_engine_config(original)

    assert effective["providers"]["openmc"]["output_dir"] == "outputs/alt"
    assert "overrides" not in effective["providers"]["openmc"]
    # Input untouched.
    assert "output_dir" not in original["providers"]["openmc"]
    assert shared.applied_overrides == [
        {
            "scope": "provider",
            "owner": "openmc",
            "declared_by": "openmc",
            "engine": "openmc",
            "source": "overrides",
            "values": {"output_dir": "outputs/alt"},
            "versions": [],
            "targets": [],
        }
    ]


def test_prepare_applies_unit_scope_override(local_openmc):
    config = _config()
    config["units"]["solver"]["openmc_overrides"] = {"batches": 100}
    effective, shared = prepare_engine_config(config)

    assert effective["units"]["solver"]["solver_config"] == {"batches": 100}
    assert "openmc_overrides" not in effective["units"]["solver"]
    assert shared.applied_overrides[0]["scope"] == "unit"
    assert shared.applied_overrides[0]["owner"] == "solver"
    assert shared.applied_overrides[0]["values"] == {"batches": 100}


def test_prepare_deep_merges_partial_unit_override(local_openmc):
    config = _config()
    config["units"]["solver"]["solver_config"] = {"batches": 20, "inactive": 5}
    config["units"]["solver"]["openmc_overrides"] = {"batches": 40}
    effective, _ = prepare_engine_config(config)

    assert effective["units"]["solver"]["solver_config"] == {
        "batches": 40,
        "inactive": 5,
    }


def test_prepare_skips_version_scoped_entry_when_unmatched(local_openmc):
    config = _config()
    config["units"]["solver"]["openmc_overrides"] = [
        {"values": {"batches": 5}, "versions": [">=0.16"]}
    ]
    effective, shared = prepare_engine_config(config)

    assert effective["units"]["solver"]["solver_config"] == {"batches": 20}
    assert shared.applied_overrides == []


def test_prepare_applies_version_scoped_entry_when_matched(local_openmc):
    config = _config()
    config["units"]["solver"]["openmc_overrides"] = [
        {"values": {"batches": 50}, "versions": [">=0.15,<0.16"]}
    ]
    effective, _ = prepare_engine_config(config)

    assert effective["units"]["solver"]["solver_config"] == {"batches": 50}


def test_prepare_applies_entry_to_targeted_unit(local_openmc):
    config = _config()
    config["units"]["other"] = {
        "type": "SolverUnit",
        "provider": "openmc",
        "sim_type": "eigenvalue_reactor",
        "solver_config": {"batches": 10},
    }
    config["units"]["solver"]["openmc_overrides"] = [
        {"values": {"batches": 50}, "targets": ["unit:other"]}
    ]
    effective, shared = prepare_engine_config(config)

    assert effective["units"]["other"]["solver_config"] == {"batches": 50}
    assert effective["units"]["solver"]["solver_config"] == {"batches": 20}
    assert [a["owner"] for a in shared.applied_overrides] == ["other"]


def test_prepare_later_entry_wins(local_openmc):
    config = _config()
    config["units"]["solver"]["openmc_overrides"] = [
        {"values": {"batches": 30}},
        {"values": {"batches": 60}},
    ]
    effective, _ = prepare_engine_config(config)

    assert effective["units"]["solver"]["solver_config"] == {"batches": 60}


def test_prepare_satisfied_pin_is_recorded_and_retained(local_openmc):
    config = _config(engine_version="0.15.3")
    config["units"]["solver"]["version"] = ">=0.15"
    effective, shared = prepare_engine_config(config)

    assert effective["providers"]["openmc"]["engine_version"] == "0.15.3"
    assert "version" not in effective["providers"]["openmc"]
    assert effective["units"]["solver"]["engine_version"] == ">=0.15"
    assert "version" not in effective["units"]["solver"]
    assert shared.engine_versions["providers"]["openmc"]["pinned_version"] == "0.15.3"


def test_prepare_rejects_unsatisfied_pin(local_openmc):
    with pytest.raises(EngineConfigError, match="version pin '0.16.0' is not satisfied"):
        prepare_engine_config(_config(engine_version="0.16.0"))


@pytest.mark.parametrize(
    ("resolved", "spec", "matches"),
    [
        ("git-tag", "git-tag", True),
        ("git-tag", "==git-tag", True),
        ("git-tag", "===git-tag", True),
        ("git-tag", "!=other-tag", True),
        ("git-tag", "!=git-tag", False),
        ("git-tag", ">=1.0", False),
        ("git-tag", "!=1.0,!=2.0", False),
    ],
)
def test_non_pep440_fallback_only_accepts_string_pins(resolved, spec, matches):
    assert version_matches(resolved, spec) is matches


def test_prepare_rejects_unit_pin_against_unit_provider(local_openmc):
    config = _config()
    config["units"]["solver"]["engine_version"] = "9.9.9"
    with pytest.raises(EngineConfigError, match="Unit 'solver'.*9.9.9"):
        prepare_engine_config(config)


def test_prepare_rejects_unknown_key(local_openmc):
    with pytest.raises(EngineConfigError, match="unknown provider-scope override key"):
        prepare_engine_config(_config(overrides={"nope": 1}))


def test_prepare_rejects_override_keys_that_break_engine_model(local_openmc):
    config = _config()
    config["units"]["solver"]["openmc_overrides"] = {"batches": "many"}
    with pytest.raises(EngineConfigError, match="OpenMCSetting"):
        prepare_engine_config(config)


def test_prepare_rejects_unit_with_pin_but_no_provider(local_openmc):
    config = _config()
    config["providers"] = {}
    config["units"]["solver"]["engine_version"] = "0.15.3"
    with pytest.raises(
        EngineConfigError, match="no provider could be resolved"
    ):
        prepare_engine_config(config)


def test_prepare_returns_source_config_unchanged(local_openmc):
    config = _config(overrides={"output_dir": "alt"})
    snapshot = json.loads(json.dumps(config))
    prepare_engine_config(config)
    assert config == snapshot


# ---------------------------------------------------------------------------
# Shared preparation / provider map reuse
# ---------------------------------------------------------------------------


def test_build_provider_map_reuses_prepared_instance():
    class _FakeProvider:
        def __init__(self):
            self.init_calls = 0
            self.seen_config = None

        def initialize(self, cfg, flowsheet_config):
            self.init_calls += 1
            self.seen_config = cfg

        def teardown(self):
            pass

    fake = _FakeProvider()
    shared = SharedPreparation(provider_instances={"openmc": fake})
    flowsheet_cfg = FlowsheetConfig.from_dict(_config())

    provider_map = build_provider_map(
        flowsheet_cfg.providers, flowsheet_cfg, shared=shared
    )

    assert provider_map["openmc"] is fake
    assert fake.init_calls == 1


def test_unit_config_normalises_version_alias():
    uc = UnitConfig.from_dict(
        {"type": "SolverUnit", "provider": "openmc", "version": "0.15.3"}
    )
    assert uc.engine_version == "0.15.3"
    assert uc.version is None


def test_unit_config_parses_override_blocks():
    uc = UnitConfig.from_dict(
        {
            "type": "SolverUnit",
            "provider": "openmc",
            "openmc_overrides": [
                {"values": {"batches": 30}, "versions": [">=0.15"]}
            ],
        }
    )
    assert uc.overrides == [
        {
            "values": {"batches": 30},
            "versions": [">=0.15"],
            "targets": [],
        }
    ]
    assert "openmc_overrides" not in uc.extra


# ---------------------------------------------------------------------------
# Container client version resolution
# ---------------------------------------------------------------------------


def test_configure_url_is_used_for_version_probe(monkeypatch):
    seen: list[str] = []

    class _Resp:
        def __enter__(self):
            return self

        def __exit__(self, *exc):
            return False

        def read(self):
            return json.dumps(
                {"status": "ready", "engine_version": RESOLVED_OPENMC}
            ).encode()

    def _urlopen(req, timeout=0):
        seen.append(req.full_url)
        return _Resp()

    monkeypatch.setattr(urllib.request, "urlopen", _urlopen)

    client = ContainerProviderClient("openmc")
    client.configure_url("http://worker.local:1234/")
    assert client.resolve_engine_version() == RESOLVED_OPENMC
    assert seen == ["http://worker.local:1234/health"]

    # The payload is cached — resolving twice probes once.
    seen.clear()
    assert client.resolve_engine_version() == RESOLVED_OPENMC
    assert seen == []


# ---------------------------------------------------------------------------
# Provenance
# ---------------------------------------------------------------------------


def test_build_run_info_records_engine_provenance():
    engine_versions = {
        "providers": {
            "openmc": {
                "engine": "openmc",
                "pinned_version": "0.15.3",
                "resolved_version": "0.15.3",
            }
        },
        "units": {
            "solver": {
                "engine": "openmc",
                "pinned_version": None,
                "resolved_version": "0.15.3",
            }
        },
    }
    applied = [
        {
            "scope": "unit",
            "owner": "solver",
            "declared_by": "solver",
            "engine": "openmc",
            "source": "openmc_overrides",
            "values": {"batches": 100},
            "versions": [],
            "targets": [],
        }
    ]
    effective = {"simulation": {"mode": "steady"}, "units": {}}

    info = build_run_info(
        {"simulation": {"mode": "steady"}},
        engine_versions=engine_versions,
        effective_config=effective,
        applied_overrides=applied,
    )

    assert isinstance(info, RunInfo)
    assert info.engine_versions == engine_versions
    assert info.effective_config == effective
    assert info.applied_overrides == applied


def test_run_info_is_persisted_in_zarr(tmp_path):
    engine_versions = {
        "providers": {
            "openmc": {
                "engine": "openmc",
                "pinned_version": None,
                "resolved_version": RESOLVED_OPENMC,
            }
        },
        "units": {},
    }
    effective = {"simulation": {"mode": "steady"}, "units": {}}
    info = build_run_info(
        {"simulation": {"mode": "steady"}},
        engine_versions=engine_versions,
        effective_config=effective,
        applied_overrides=[{"scope": "provider", "owner": "openmc"}],
        cross_sections={
            "openmc_solver": {
                "resolved_path": "/data/cross_sections.xml",
                "status": "set",
                "source": "provider_config",
            }
        },
    )

    path = tmp_path / "results.zarr"
    save_results_zarr(
        {"feed": {"T": 300.0, "P": 101325.0, "flowrate": 1.0, "z": {"H2O": 1.0}}},
        str(path),
        info,
    )

    root = zarr.open_group(store=zarr.storage.LocalStore(str(path)), mode="r")
    attrs = root["run_info"].attrs
    assert json.loads(attrs["engine_versions"]) == engine_versions
    assert json.loads(attrs["effective_config"]) == effective
    assert json.loads(attrs["applied_overrides"]) == [
        {"scope": "provider", "owner": "openmc"}
    ]
    assert json.loads(attrs["cross_sections"]) == {
        "openmc_solver": {
            "env_var": "OPENMC_CROSS_SECTIONS",
            "resolved_path": "/data/cross_sections.xml",
            "status": "set",
            "source": "provider_config",
        }
    }


def test_run_info_zarr_records_empty_provenance(tmp_path):
    """Empty provenance payloads are persisted, not silently omitted.

    A run without applied overrides must still expose ``applied_overrides: []``
    (and empty ``engine_versions``) in both the stored attributes and the
    rehydrated schema, so consumers can distinguish "no overrides" from
    "provenance not recorded".
    """
    info = build_run_info({"simulation": {"mode": "steady"}})

    path = tmp_path / "results.zarr"
    save_results_zarr({"feed": {"T": 300.0}}, str(path), info)

    root = zarr.open_group(store=zarr.storage.LocalStore(str(path)), mode="r")
    attrs = root["run_info"].attrs
    assert json.loads(attrs["engine_versions"]) == {}
    assert json.loads(attrs["applied_overrides"]) == []
    assert json.loads(attrs["cross_sections"]) == {}
    assert json.loads(attrs["effective_settings"]) == {}

    prov = summarize_zarr_store(str(path))["schema"]["provenance"]
    assert prov["engine_versions"] == {}
    assert prov["applied_overrides"] == []
    assert prov["cross_sections"] == {}
    assert prov["effective_settings"] == {}
    assert "effective_config" in prov


def test_run_info_zarr_records_effective_settings(tmp_path):
    """Per-unit effective engine settings are persisted and rehydrated."""
    effective_settings = {
        "tds_solver": {
            "mesh": {"num_vertices": 700, "bounds": [0.0, 2e-05]},
            "time_stepping": {
                "transient": True,
                "final_time": 500,
                "stepsize": {"initial_value": 0.5, "milestones": [400, 450, 500]},
            },
            "solver": {
                "atol": 1e-8,
                "rtol": 1e-10,
                "max_iterations": 50,
                "element_degree": 1,
                "convergence_criterion": "residual",
            },
        }
    }
    info = build_run_info(
        {"simulation": {"mode": "steady"}},
        effective_settings=effective_settings,
    )
    assert info.effective_settings == effective_settings

    path = tmp_path / "results.zarr"
    save_results_zarr({"feed": {"T": 300.0}}, str(path), info)

    root = zarr.open_group(store=zarr.storage.LocalStore(str(path)), mode="r")
    assert json.loads(root["run_info"].attrs["effective_settings"]) == (
        effective_settings
    )
    prov = summarize_zarr_store(str(path))["schema"]["provenance"]
    assert prov["effective_settings"] == effective_settings


def test_build_run_metadata_records_engine_versions():
    engine_versions = {
        "providers": {
            "openmc": {
                "engine": "openmc",
                "pinned_version": None,
                "resolved_version": RESOLVED_OPENMC,
            }
        },
        "units": {},
    }
    metadata = build_run_metadata(
        {"simulation": {"mode": "steady"}},
        1e-6,
        50,
        "scipy",
        engine_versions=engine_versions,
    )
    assert metadata["engine_versions"] == engine_versions


def test_state_reports_engine_version_drift():
    manager = StateManager("/tmp/_test_engine_versions.pfstate")
    saved = {
        "metadata": {
            "engine_versions": {
                "providers": {
                    "openmc": {
                        "engine": "openmc",
                        "pinned_version": None,
                        "resolved_version": "0.14.0",
                    }
                },
                "units": {},
            }
        }
    }
    current = {
        "engine_versions": {
            "providers": {
                "openmc": {
                    "engine": "openmc",
                    "pinned_version": None,
                    "resolved_version": RESOLVED_OPENMC,
                }
            },
            "units": {},
        }
    }

    mismatches = manager.validate_metadata(current, saved)
    assert len(mismatches) == 1
    assert mismatches[0].startswith("engine_versions:")


def test_state_reports_cross_section_drift():
    manager = StateManager("/tmp/_test_cross_sections.pfstate")
    saved = {
        "metadata": {
            "cross_sections": {
                "openmc_solver": {
                    "env_var": "OPENMC_CROSS_SECTIONS",
                    "resolved_path": "/data/old/cross_sections.xml",
                    "status": "set",
                    "source": "env",
                }
            }
        }
    }
    current = {
        "cross_sections": {
            "openmc_solver": {
                "env_var": "OPENMC_CROSS_SECTIONS",
                "resolved_path": "/data/new/cross_sections.xml",
                "status": "set",
                "source": "env",
            }
        }
    }

    mismatches = manager.validate_metadata(current, saved)
    assert len(mismatches) == 1
    assert mismatches[0].startswith("cross_sections:")


def test_state_reports_asymmetric_cross_sections():
    """A checkpoint without cross-section provenance is not provably compatible."""
    manager = StateManager("/tmp/_test_cross_sections_asym.pfstate")
    current = {
        "cross_sections": {
            "openmc_solver": {
                "env_var": "OPENMC_CROSS_SECTIONS",
                "resolved_path": "/data/cross_sections.xml",
                "status": "set",
                "source": "env",
            }
        }
    }

    mismatches = manager.validate_metadata(current, {"metadata": {}})
    assert len(mismatches) == 1
    assert mismatches[0].startswith("cross_sections:")


def test_resolve_cross_sections_meta_from_config(tmp_path):
    from processforge.runner import _resolve_cross_sections_meta

    xs_file = tmp_path / "cross_sections.xml"
    xs_file.write_text("<cross_sections/>", encoding="utf-8")
    config = {
        "providers": {"openmc": {"type": "openmc"}},
        "units": {
            "openmc_solver": {
                "type": "SolverUnit",
                "provider": "openmc",
                "solver_config": {"cross_sections": str(xs_file)},
            }
        },
    }

    meta = _resolve_cross_sections_meta(config)
    assert meta["openmc_solver"].status == "set"
    assert meta["openmc_solver"].source == "solver_config"
    assert meta["openmc_solver"].resolved_path == str(xs_file)


def test_resolve_cross_sections_meta_uses_intent_without_probe(tmp_path):
    """Pre-run resolution must not rely on the host seeing a container file."""
    from processforge.runner import _resolve_cross_sections_meta

    missing = tmp_path / "only-in-container" / "cross_sections.xml"
    config = {
        "providers": {"openmc": {"type": "openmc"}},
        "units": {
            "openmc_solver": {
                "type": "SolverUnit",
                "provider": "openmc",
                "solver_config": {"cross_sections": str(missing)},
            }
        },
    }

    meta = _resolve_cross_sections_meta(config)
    assert meta["openmc_solver"].status == "set"
    assert meta["openmc_solver"].resolved_path == str(missing)


def test_resolve_cross_sections_meta_ignores_non_openmc_units():
    from processforge.runner import _resolve_cross_sections_meta

    config = {
        "providers": {"festim": {"type": "festim"}},
        "units": {
            "tds_solver": {
                "type": "SolverUnit",
                "provider": "festim",
                "solver_config": {},
            }
        },
    }
    assert _resolve_cross_sections_meta(config) == {}


# ---------------------------------------------------------------------------
# Repository sample
# ---------------------------------------------------------------------------


def test_repository_override_sample_applies(monkeypatch):
    """The shipped IDAES sample demonstrates a valid provider-scope override."""
    sample = (
        Path(__file__).resolve().parents[1]
        / "flowsheets"
        / "closed-loop-chain-overrides.json"
    )
    with open(sample, "r", encoding="utf-8") as f:
        config = json.load(f)

    _assert_schema_valid(config)
    assert validate_engine_overrides(config) == []

    # No IDAES installation is needed for preparation — version resolution is
    # the only engine-dependent step and it is stubbed here.
    monkeypatch.setattr(
        ec,
        "resolve_engine_version",
        lambda engine: "2.9.0" if engine == "idaes" else None,
    )
    effective, shared = prepare_engine_config(config)

    assert effective["providers"]["idaes"]["package"] == "ideal_pure_thermo"
    assert "overrides" not in effective["providers"]["idaes"]
    assert shared.engine_versions["providers"]["idaes"] == {
        "engine": "idaes",
        "pinned_version": ">=2.0",
        "resolved_version": "2.9.0",
    }
    assert len(shared.applied_overrides) == 1
    record = shared.applied_overrides[0]
    assert record["source"] == "overrides"
    assert record["targets"] == ["provider:idaes"]
    assert record["versions"] == [">=2.0"]
    assert record["values"] == {"package": "ideal_pure_thermo"}

    # Preparation never mutates the shipped sample.
    assert "overrides" in config["providers"]["idaes"]


# ---------------------------------------------------------------------------
# Cross-section status model + run metadata
# ---------------------------------------------------------------------------


def test_cross_sections_status_model_validates_literals():
    status = CrossSectionsStatus(
        resolved_path="/data/cross_sections.xml",
        status="set",
        source="solver_config",
    )
    assert status.env_var == "OPENMC_CROSS_SECTIONS"
    assert status.resolved_path == "/data/cross_sections.xml"

    with pytest.raises(ValidationError):
        CrossSectionsStatus(status="bogus")
    with pytest.raises(ValidationError):
        CrossSectionsStatus(status="set", source="bogus")
    with pytest.raises(ValidationError):
        CrossSectionsStatus(env_var="SOME_OTHER_VAR")


def test_build_run_info_records_cross_sections():
    cross_sections = {
        "openmc_solver": {
            "resolved_path": "/data/cross_sections.xml",
            "status": "set",
            "source": "provider_config",
        }
    }
    info = build_run_info(
        {"simulation": {"mode": "steady"}}, cross_sections=cross_sections
    )
    assert isinstance(info, RunInfo)
    assert info.cross_sections["openmc_solver"].status == "set"
    assert info.cross_sections["openmc_solver"].resolved_path == "/data/cross_sections.xml"
    assert info.cross_sections["openmc_solver"].source == "provider_config"


def test_build_run_metadata_records_cross_sections():
    cross_sections = {
        "openmc_solver": CrossSectionsStatus(
            resolved_path="/data/cross_sections.xml",
            status="set",
            source="provider_config",
        )
    }
    metadata = build_run_metadata(
        {"simulation": {"mode": "steady"}},
        1e-6,
        50,
        "scipy",
        cross_sections=cross_sections,
    )
    assert metadata["cross_sections"]["openmc_solver"]["status"] == "set"
    assert (
        metadata["cross_sections"]["openmc_solver"]["resolved_path"]
        == "/data/cross_sections.xml"
    )


def test_build_run_metadata_omits_empty_cross_sections():
    metadata = build_run_metadata(
        {"simulation": {"mode": "steady"}}, 1e-6, 50, "scipy"
    )
    assert "cross_sections" not in metadata


def test_collect_cross_sections_from_engine_outputs():
    from processforge.runner import _collect_cross_sections
    from processforge.types import EngineOutput

    out = EngineOutput(
        engine="openmc",
        sim_type="eigenvalue_reactor",
        diagnostics={
            "cross_sections": {
                "resolved_path": "/data/cross_sections.xml",
                "status": "set",
                "source": "solver_config",
            }
        },
    )
    fs = SimpleNamespace(engine_outputs={"openmc_solver": out})
    collected = _collect_cross_sections(fs)

    assert collected["openmc_solver"].status == "set"
    assert collected["openmc_solver"].source == "solver_config"


def test_collect_cross_sections_ignores_non_openmc_outputs():
    from processforge.runner import _collect_cross_sections
    from processforge.types import EngineOutput

    out = EngineOutput(
        engine="festim",
        sim_type="hydrogen_transport_tds",
        diagnostics={"festim": {"nuclear_data_version": "1.0"}},
    )
    fs = SimpleNamespace(engine_outputs={"tds_solver": out})
    assert _collect_cross_sections(fs) == {}


# ---------------------------------------------------------------------------
# MSRE reference case: separated intent + pin + inline override
# ---------------------------------------------------------------------------


def _load_repo_flowsheet(*parts: str) -> dict:
    path = Path(__file__).resolve().parents[1].joinpath(*parts)
    with open(path, "r", encoding="utf-8") as f:
        return json.load(f)


def test_msre_flowsheet_passes_static_override_validation():
    config = _load_repo_flowsheet(
        "flowsheets", "openmc", "msre_eigenvalue.json"
    )
    _assert_schema_valid(config)
    assert validate_engine_overrides(config) == []


def test_msre_flowsheet_prepares_with_pin_and_override(local_openmc):
    config = _load_repo_flowsheet(
        "flowsheets", "openmc", "msre_eigenvalue.json"
    )

    effective, shared = prepare_engine_config(config)

    # Core intent is preserved in materials + geometry_config.
    assert effective["units"]["openmc_solver"]["geometry_config"]["core_material"] == "salt"
    assert effective["materials"]["salt"]["id"] == 3

    # The provider pin is resolved and recorded.
    assert shared.engine_versions["providers"]["openmc"] == {
        "engine": "openmc",
        "pinned_version": "0.15.3",
        "resolved_version": RESOLVED_OPENMC,
    }

    # The version-scoped openmc_overrides entry patched solver_config.
    assert effective["units"]["openmc_solver"]["solver_config"]["batches"] == 30
    assert "openmc_overrides" not in effective["units"]["openmc_solver"]
    assert shared.applied_overrides[0]["source"] == "openmc_overrides"
    assert shared.applied_overrides[0]["versions"] == [">=0.15,<0.16"]

    # Cross-section path (intent) survives in the effective provider config.
    assert (
        effective["providers"]["openmc"]["cross_sections"]
        == "${OPENMC_DATA_ROOT}/cross_sections/cross_sections.xml"
    )


def test_msre_flowsheet_rejects_unsatisfied_pin(monkeypatch):
    """A container version that does not satisfy the flowsheet pin fails fast."""
    monkeypatch.setattr(registry, "is_containerized", lambda _t: False)
    monkeypatch.setattr(
        ec, "resolve_engine_version", lambda engine: "0.14.0"
    )
    config = _load_repo_flowsheet(
        "flowsheets", "openmc", "msre_eigenvalue.json"
    )
    with pytest.raises(EngineConfigError, match="version pin '0.15.3' is not satisfied"):
        prepare_engine_config(config)


# ---------------------------------------------------------------------------
# FESTIM override validation + version pinning parity
# ---------------------------------------------------------------------------


@pytest.fixture
def local_festim(monkeypatch):
    """Make FESTIM behave like a locally-installed engine with a known version."""
    monkeypatch.setattr(registry, "is_containerized", lambda _t: False)
    monkeypatch.setattr(
        ec,
        "resolve_engine_version",
        lambda engine: "2.0.0" if engine == "festim" else None,
    )


def _festim_config(**provider_extra) -> dict:
    base = _load_repo_flowsheet(
        "flowsheets", "festim", "tds_tungsten.json"
    )
    solver_cfg = json.loads(
        json.dumps(base["units"]["tds_solver"]["solver_config"])
    )
    return {
        "metadata": {"name": "festim-engine-config-test", "version": "1.0"},
        "providers": {
            "festim": {
                "type": "festim",
                "url": "http://worker:9002",
                **provider_extra,
            }
        },
        "streams": {},
        "units": {
            "tds_solver": {
                "type": "SolverUnit",
                "provider": "festim",
                "sim_type": "hydrogen_transport_tds",
                "solver_config": solver_cfg,
            }
        },
        "simulation": {"mode": "steady"},
    }


def test_festim_static_validation_unknown_provider_key():
    errors = validate_engine_overrides(_festim_config(overrides={"nope": 1}))
    assert any("unknown provider-scope override key 'nope'" in e for e in errors)


def test_festim_static_validation_unknown_unit_key():
    config = _festim_config()
    config["units"]["tds_solver"]["overrides"] = {"nope": 1}
    errors = validate_engine_overrides(config)
    assert any("unknown unit-scope override key 'nope'" in e for e in errors)


def test_festim_static_validation_mismatched_engine_alias():
    errors = validate_engine_overrides(
        _festim_config(openmc_overrides={"output_dir": "x"})
    )
    assert any("incompatible override target" in e for e in errors)


def test_festim_prepare_applies_unit_scope_override(local_festim):
    config = _festim_config()
    config["units"]["tds_solver"]["festim_overrides"] = {"atol": 1e-8}
    effective, shared = prepare_engine_config(config)

    assert effective["units"]["tds_solver"]["solver_config"]["atol"] == 1e-8
    assert "festim_overrides" not in effective["units"]["tds_solver"]
    assert shared.applied_overrides[0]["source"] == "festim_overrides"


def test_festim_prepare_applies_version_scoped_entry(local_festim):
    config = _festim_config()
    config["units"]["tds_solver"]["festim_overrides"] = [
        {"values": {"atol": 1e-9}, "versions": [">=2.0"]}
    ]
    effective, _ = prepare_engine_config(config)
    assert effective["units"]["tds_solver"]["solver_config"]["atol"] == 1e-9


def test_festim_prepare_skips_unmatched_version_scoped_entry(local_festim):
    config = _festim_config()
    config["units"]["tds_solver"]["festim_overrides"] = [
        {"values": {"atol": 1e-9}, "versions": [">=3.0"]}
    ]
    effective, shared = prepare_engine_config(config)
    assert effective["units"]["tds_solver"]["solver_config"]["atol"] == 1e-10
    assert shared.applied_overrides == []


def test_festim_prepare_satisfied_pin_is_recorded(local_festim):
    config = _festim_config(engine_version="2.0")
    effective, shared = prepare_engine_config(config)

    assert effective["providers"]["festim"]["engine_version"] == "2.0"
    assert shared.engine_versions["providers"]["festim"] == {
        "engine": "festim",
        "pinned_version": "2.0",
        "resolved_version": "2.0.0",
    }


def test_festim_prepare_rejects_unsatisfied_pin(local_festim):
    with pytest.raises(EngineConfigError, match="version pin '3.0' is not satisfied"):
        prepare_engine_config(_festim_config(engine_version="3.0"))


def test_festim_unit_level_pin_is_recorded(local_festim):
    """A unit-level ``engine_version`` pin is validated and recorded too."""
    config = _festim_config()
    config["units"]["tds_solver"]["engine_version"] = ">=2.0"
    effective, shared = prepare_engine_config(config)

    assert shared.engine_versions["units"]["tds_solver"] == {
        "engine": "festim",
        "pinned_version": ">=2.0",
        "resolved_version": "2.0.0",
    }
    # The pin is kept in the effective unit config (part of the intent).
    assert effective["units"]["tds_solver"]["engine_version"] == ">=2.0"


def test_festim_unit_level_pin_rejects_unsatisfied(local_festim):
    config = _festim_config()
    config["units"]["tds_solver"]["engine_version"] = ">=3.0"
    with pytest.raises(EngineConfigError, match="tds_solver.*version pin '>=3.0'"):
        prepare_engine_config(config)
