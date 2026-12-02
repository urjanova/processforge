"""Tests for CoolProp / IDAES inline overrides, version pins, and provenance.

These are the *Python-backed* engines: their versions resolve through
``importlib.metadata`` (:mod:`processforge.providers.engine_version`) instead
of a container ``/health`` endpoint.  The tests pin the explicit contract:

* **Version discovery** — ``resolve_engine_version`` uses the explicit
  distribution-name mapping (``CoolProp`` / ``idaes-pse``) with the documented
  module-attribute fallback; engines without a mapping resolve to ``None``.
* **Pin validation** — provider-level and unit-level ``engine_version`` pins
  are validated *before execution* and recorded in run provenance.
* **Override validation** — ``coolprop_overrides`` / ``idaes_overrides`` are
  validated against each provider's explicit allow-list; unknown keys fail
  fast with an actionable error; version-gated entries apply or skip.
* **Effective configuration** — CoolProp/IDAES units store their
  configuration as top-level unit-block keys, so unit overrides merge into
  the block itself (``unit_merge_target="block"``), and control keys are
  stripped from the effective configuration.
* **Run metadata** — the mixed CoolProp/IDAES flowsheet
  (``flowsheets/idaes/hydraulic-chain-mixed-overrides.json``) runs end-to-end
  and its manifest records pinned/resolved versions and the effective
  settings for each provider used in the run.
"""
from __future__ import annotations

import copy
import json
import sys
import types
from importlib.metadata import PackageNotFoundError
from pathlib import Path

import pytest

from processforge import engine_config as ec
from processforge.engine_config import (
    EngineConfigError,
    prepare_engine_config,
    validate_engine_overrides,
)
from processforge.providers import registry
from processforge.providers.engine_version import (
    _ENGINE_DISTRIBUTIONS,
    resolve_engine_version,
)

RESOLVED_COOLPROP = "7.2.0"
RESOLVED_IDAES = "2.13.0"

MIXED_FLOWSHEET = (
    Path(__file__).resolve().parents[1]
    / "flowsheets"
    / "idaes"
    / "hydraulic-chain-mixed-overrides.json"
)


# ---------------------------------------------------------------------------
# Helpers / fixtures
# ---------------------------------------------------------------------------


def _stub_local_versions(monkeypatch):
    """Stub both engines as locally installed with known versions."""
    monkeypatch.setattr(registry, "is_containerized", lambda _t: False)
    monkeypatch.setattr(
        ec,
        "resolve_engine_version",
        lambda engine: {
            "coolprop": RESOLVED_COOLPROP,
            "idaes": RESOLVED_IDAES,
        }.get(engine),
    )


def _install_fake_idaes(monkeypatch):
    """Install a minimal fake ``idaes`` package into ``sys.modules``.

    Mirrors the fixture in ``test_idaes_provider.py`` so the tests are
    hermetic — no real IDAES installation is required.
    """
    mock_idaes = types.ModuleType("idaes")
    mock_idaes.__version__ = RESOLVED_IDAES
    monkeypatch.setitem(sys.modules, "idaes", mock_idaes)
    mock_core = types.ModuleType("idaes.core")
    mock_core.PureComponentPhaseBlock = object
    monkeypatch.setitem(sys.modules, "idaes.core", mock_core)
    for name in [
        "idaes.models",
        "idaes.models.properties",
        "idaes.models.properties.modular_properties",
    ]:
        monkeypatch.setitem(sys.modules, name, types.ModuleType(name))

    class _FakeInit:
        def get_k_value(self, comp, T, P):
            return 1.1

        def get_enthalpy(self, comp, T, P):
            return 1000.0

        def get_cp(self, comp, T, P):
            return 75.0

    sys.modules[
        "idaes.models.properties.modular_properties"
    ].ModularPropertiesInitializer = _FakeInit  # type: ignore
    return mock_idaes


@pytest.fixture
def mixed_config():
    """The shipped mixed-provider flowsheet as a dict."""
    return json.loads(MIXED_FLOWSHEET.read_text())


def _mixed_base(**provider_extra) -> dict:
    """Fresh copy of the shipped mixed flowsheet (no pins/overrides)."""
    cfg = json.loads(MIXED_FLOWSHEET.read_text())
    # Strip the shipped pins/overrides so each test composes its own scenario.
    for block in cfg["providers"].values():
        block.pop("engine_version", None)
        block.pop("version", None)
        for key in list(block):
            if ec.is_override_key(key):
                del block[key]
    for block in cfg["units"].values():
        block.pop("engine_version", None)
        block.pop("version", None)
        for key in list(block):
            if ec.is_override_key(key):
                del block[key]
    cfg["providers"]["coolprop"].update(provider_extra)
    return cfg


# ---------------------------------------------------------------------------
# 1. Version discovery (importlib.metadata)
# ---------------------------------------------------------------------------


class TestVersionDiscovery:
    def test_explicit_distribution_mapping(self):
        """The mapping from engine to PyPI distribution is explicit."""
        assert _ENGINE_DISTRIBUTIONS["coolprop"] == "CoolProp"
        assert _ENGINE_DISTRIBUTIONS["idaes"] == "idaes-pse"

    def test_resolves_installed_coolprop(self):
        resolved = resolve_engine_version("coolprop")
        assert resolved is not None
        assert resolved == RESOLVED_COOLPROP or resolved.count(".") >= 1

    def test_resolves_installed_idaes(self):
        resolved = resolve_engine_version("idaes")
        assert resolved is not None

    def test_module_attr_fallback_when_metadata_missing(self, monkeypatch):
        """Documented fallback: distribution metadata missing → module attr."""
        from processforge.providers import engine_version as ev

        def _raise(name):
            raise PackageNotFoundError(name)

        monkeypatch.setattr(ev, "_dist_version", _raise)
        fake = types.ModuleType("idaes")
        fake.__version__ = "9.9.9-fallback"
        monkeypatch.setitem(sys.modules, "idaes", fake)
        assert ev.resolve_engine_version("idaes") == "9.9.9-fallback"

    def test_unknown_engine_resolves_to_none(self):
        """No implicit definition: engines without a mapping resolve to None."""
        assert resolve_engine_version("no-such-engine") is None


# ---------------------------------------------------------------------------
# 2. Explicit override specs
# ---------------------------------------------------------------------------


class TestOverrideSpecs:
    def test_coolprop_declares_explicit_spec(self):
        from processforge.providers.coolprop_provider import CoolPropProvider

        spec = CoolPropProvider.override_spec()
        assert spec is not None
        assert spec.engine == "coolprop"
        # No provider-scope keys: CoolPropProviderConfig has only `type`.
        assert spec.provider_keys == set()
        # Unit-scope allow-list is explicit and non-empty.
        assert spec.allowed_unit_keys() >= {"delta_p", "efficiency"}
        # Hydraulic units store config as top-level block keys.
        assert spec.unit_merge_target == "block"

    def test_idaes_declares_explicit_spec(self):
        from processforge.providers.idaes_provider import IdaesProvider

        spec = IdaesProvider.override_spec()
        assert spec.engine == "idaes"
        assert spec.provider_keys == {"package"}
        assert spec.allowed_unit_keys() >= {"delta_p", "pressure_ratio"}
        assert spec.unit_merge_target == "block"


# ---------------------------------------------------------------------------
# 3. Pin validation (fail fast before execution)
# ---------------------------------------------------------------------------


class TestPinValidation:
    def test_provider_pins_satisfied_and_recorded(self, monkeypatch):
        _stub_local_versions(monkeypatch)
        config = _mixed_base()
        config["providers"]["coolprop"]["engine_version"] = ">=6.4"
        config["providers"]["idaes"]["engine_version"] = ">=2.0"

        effective, shared = prepare_engine_config(config)

        assert shared.engine_versions["providers"]["coolprop"] == {
            "engine": "coolprop",
            "pinned_version": ">=6.4",
            "resolved_version": RESOLVED_COOLPROP,
        }
        assert shared.engine_versions["providers"]["idaes"] == {
            "engine": "idaes",
            "pinned_version": ">=2.0",
            "resolved_version": RESOLVED_IDAES,
        }
        # The canonical pin is kept in the effective configuration.
        assert effective["providers"]["coolprop"]["engine_version"] == ">=6.4"

    def test_provider_pin_unsatisfied_fails_fast(self, monkeypatch):
        _stub_local_versions(monkeypatch)
        config = _mixed_base()
        config["providers"]["coolprop"]["engine_version"] = ">=99.0"

        with pytest.raises(EngineConfigError, match="coolprop.*>=99.0"):
            prepare_engine_config(config)

    def test_unit_pin_satisfied_and_recorded(self, monkeypatch):
        _stub_local_versions(monkeypatch)
        config = _mixed_base()
        config["units"]["pump_1"]["engine_version"] = ">=2.0"
        config["units"]["pump_2"]["engine_version"] = ">=6.4"

        _eff, shared = prepare_engine_config(config)

        assert shared.engine_versions["units"]["pump_1"] == {
            "engine": "idaes",
            "pinned_version": ">=2.0",
            "resolved_version": RESOLVED_IDAES,
        }
        assert shared.engine_versions["units"]["pump_2"] == {
            "engine": "coolprop",
            "pinned_version": ">=6.4",
            "resolved_version": RESOLVED_COOLPROP,
        }

    def test_unit_pin_unsatisfied_fails_fast(self, monkeypatch):
        _stub_local_versions(monkeypatch)
        config = _mixed_base()
        config["units"]["pump_1"]["engine_version"] = ">=99.0"

        with pytest.raises(EngineConfigError, match="pump_1.*>=99.0"):
            prepare_engine_config(config)

    def test_provider_defence_in_depth_pin(self, monkeypatch):
        """Each provider re-checks the pin against the installed version."""
        from processforge.providers.coolprop_provider import CoolPropProvider
        from processforge.providers.idaes_provider import IdaesProvider

        coolprop = CoolPropProvider()
        idaes = IdaesProvider()

        # Satisfied pins resolve (pinned, resolved) tuples.
        pin, resolved = coolprop._resolve_and_check_pin(None)
        assert pin is None and resolved is not None

        pin, resolved = idaes._resolve_and_check_pin(">=0.1")
        assert pin == ">=0.1" and resolved is not None

        # Unsatisfied pin raises EngineConfigError.
        with pytest.raises(EngineConfigError, match="version pin"):
            coolprop._resolve_and_check_pin(">=99.0")
        with pytest.raises(EngineConfigError, match="version pin"):
            idaes._resolve_and_check_pin(">=99.0")


# ---------------------------------------------------------------------------
# 4. Override validation
# ---------------------------------------------------------------------------


class TestOverrideValidation:
    def test_coolprop_unit_override_unknown_key_fails_fast(self):
        config = _mixed_base()
        config["units"]["pump_2"]["coolprop_overrides"] = [
            {"values": {"bogus_key": 1}}
        ]
        errors = validate_engine_overrides(config)
        assert any(
            "unknown unit-scope override key 'bogus_key'" in e
            and "coolprop" in e
            for e in errors
        )

    def test_idaes_unit_override_unknown_key_fails_fast(self):
        config = _mixed_base()
        config["units"]["pump_1"]["idaes_overrides"] = [
            {"values": {"bogus_key": 1}}
        ]
        errors = validate_engine_overrides(config)
        assert any(
            "unknown unit-scope override key 'bogus_key'" in e
            and "idaes" in e
            for e in errors
        )

    def test_coolprop_provider_scope_has_no_keys(self):
        """CoolProp declares no provider-scope keys — fail fast, no silence."""
        config = _mixed_base()
        config["providers"]["coolprop"]["coolprop_overrides"] = [
            {"values": {"whatever": 1}}
        ]
        errors = validate_engine_overrides(config)
        assert any(
            "unknown provider-scope override key 'whatever'" in e for e in errors
        )

    def test_mixed_overrides_prepare_and_apply(self, monkeypatch):
        _stub_local_versions(monkeypatch)
        config = _mixed_base()
        config["providers"]["idaes"]["engine_version"] = ">=2.0"
        config["providers"]["idaes"]["idaes_overrides"] = [
            {"values": {"package": "ideal_pure_thermo"}, "versions": [">=2.0"]}
        ]
        config["units"]["pump_1"]["idaes_overrides"] = [
            {"values": {"delta_p": 200000.0}, "versions": [">=2.0"]}
        ]
        config["units"]["pump_2"]["coolprop_overrides"] = [
            {"values": {"efficiency": 0.85}, "versions": [">=6.4"]}
        ]

        effective, shared = prepare_engine_config(config)

        # Provider-scope: the merged package is in the effective config and
        # the control block is stripped.
        assert effective["providers"]["idaes"]["package"] == "ideal_pure_thermo"
        assert not any(
            ec.is_override_key(k) for k in effective["providers"]["idaes"]
        )
        # Unit-scope (block target): merged into the top-level unit block,
        # *not* solver_config.
        assert effective["units"]["pump_1"]["delta_p"] == 200000.0
        assert "solver_config" not in effective["units"]["pump_1"]
        assert effective["units"]["pump_2"]["efficiency"] == 0.85
        assert not any(
            ec.is_override_key(k) for k in effective["units"]["pump_1"]
        )
        assert not any(
            ec.is_override_key(k) for k in effective["units"]["pump_2"]
        )
        # Pins are kept in the effective config (part of the intent).
        assert effective["providers"]["idaes"]["engine_version"] == ">=2.0"

        # Audit trail records every applied entry.
        audit = {
            (rec["scope"], rec["owner"]): rec for rec in shared.applied_overrides
        }
        assert audit[("provider", "idaes")]["values"] == {
            "package": "ideal_pure_thermo"
        }
        assert audit[("unit", "pump_1")]["values"] == {"delta_p": 200000.0}
        assert audit[("unit", "pump_2")]["values"] == {"efficiency": 0.85}

    def test_version_gated_skip_leaves_intent_untouched(self, monkeypatch):
        _stub_local_versions(monkeypatch)
        config = _mixed_base()
        config["units"]["pump_1"]["idaes_overrides"] = [
            {"values": {"delta_p": 999999.0}, "versions": [">=99.0"]}
        ]

        effective, shared = prepare_engine_config(config)

        # The gate does not match RESOLVED_IDAES — no override applied.
        assert effective["units"]["pump_1"]["delta_p"] == 100000.0
        assert shared.applied_overrides == []

    def test_preparation_does_not_mutate_input(self, monkeypatch):
        _stub_local_versions(monkeypatch)
        config = _mixed_base()
        config["units"]["pump_1"]["idaes_overrides"] = [
            {"values": {"delta_p": 200000.0}}
        ]
        snapshot = copy.deepcopy(config)

        prepare_engine_config(config)

        assert config == snapshot, "prepare_engine_config mutated its input"


# ---------------------------------------------------------------------------
# 5. Shipped mixed flowsheet — static + preparation contract
# ---------------------------------------------------------------------------


class TestShippedMixedFlowsheet:
    def test_schema_and_static_validation(self):
        from processforge._schema import load_flowsheet_schema
        from jsonschema import validate as jsonschema_validate
        from processforge.utils.validate_flowsheet import validate_flowsheet_dict

        cfg = json.loads(MIXED_FLOWSHEET.read_text())
        jsonschema_validate(cfg, load_flowsheet_schema())
        assert validate_flowsheet_dict(cfg, "hydraulic-chain-mixed-overrides")
        assert validate_engine_overrides(cfg) == []

    def test_preparation_records_full_provenance(self, monkeypatch):
        _stub_local_versions(monkeypatch)
        cfg = json.loads(MIXED_FLOWSHEET.read_text())

        effective, shared = prepare_engine_config(cfg)

        # Pinned/resolved versions for each provider used in the run.
        assert shared.engine_versions["providers"]["coolprop"] == {
            "engine": "coolprop",
            "pinned_version": ">=6.4",
            "resolved_version": RESOLVED_COOLPROP,
        }
        assert shared.engine_versions["providers"]["idaes"] == {
            "engine": "idaes",
            "pinned_version": ">=2.0",
            "resolved_version": RESOLVED_IDAES,
        }
        # Effective settings: merged provider/unit config, control keys gone.
        assert effective["providers"]["idaes"]["package"] == "ideal_pure_thermo"
        assert effective["units"]["pump_1"]["delta_p"] == 200000.0
        assert effective["units"]["pump_2"]["efficiency"] == 0.85
        for block in list(effective["providers"].values()) + list(
            effective["units"].values()
        ):
            assert not any(ec.is_override_key(k) for k in block)
        # Audit trail: three applied entries (provider + two unit scopes).
        assert len(shared.applied_overrides) == 3


# ---------------------------------------------------------------------------
# 6. Mixed flowsheet end-to-end run with isolated run metadata
# ---------------------------------------------------------------------------


def test_mixed_flowsheet_run_records_pinned_resolved_metadata(
    tmp_path, monkeypatch
):
    """End-to-end mixed CoolProp/IDAES run with isolated run metadata.

    The fake ``idaes`` package keeps the run hermetic; versions are stubbed
    deterministically.  Each run's manifest must record:

    * pinned + resolved versions for *both* providers,
    * the effective (post-override) provider and unit settings,
    * the applied-override audit trail.
    """
    from processforge.runner import run_flowsheet

    _install_fake_idaes(monkeypatch)
    _stub_local_versions(monkeypatch)

    out_dir = tmp_path / "mixed_run"
    monkeypatch.setenv("PROCESSFORGE_OUTPUT_DIR", str(out_dir))

    cfg = json.loads(MIXED_FLOWSHEET.read_text())
    result = run_flowsheet(cfg, no_plot=True)
    assert result.status == "converged", "mixed flowsheet failed to converge"

    manifest = json.loads(Path(result.manifest_path).read_text())
    prov = manifest["provenance"]

    # -- Pinned/resolved versions for each provider used in the run. --
    assert prov["engine_versions"]["providers"]["coolprop"] == {
        "engine": "coolprop",
        "pinned_version": ">=6.4",
        "resolved_version": RESOLVED_COOLPROP,
    }
    assert prov["engine_versions"]["providers"]["idaes"] == {
        "engine": "idaes",
        "pinned_version": ">=2.0",
        "resolved_version": RESOLVED_IDAES,
    }
    assert prov["engine_versions"]["units"]["pump_1"]["resolved_version"] == (
        RESOLVED_IDAES
    )
    assert prov["engine_versions"]["units"]["pump_2"]["resolved_version"] == (
        RESOLVED_COOLPROP
    )

    # -- Effective settings: merged provider/unit config, blocks stripped. --
    eff = prov["effective_config"]
    assert eff["providers"]["idaes"]["package"] == "ideal_pure_thermo"
    assert eff["units"]["pump_1"]["delta_p"] == 200000.0
    assert eff["units"]["pump_2"]["efficiency"] == 0.85
    for block in list(eff["providers"].values()) + list(eff["units"].values()):
        assert not any(ec.is_override_key(k) for k in block)

    # -- Applied-override audit trail. --
    audit = {(r["scope"], r["owner"]): r for r in prov["applied_overrides"]}
    assert audit[("provider", "idaes")]["values"] == {
        "package": "ideal_pure_thermo"
    }
    assert audit[("unit", "pump_1")]["values"] == {"delta_p": 200000.0}
    assert audit[("unit", "pump_2")]["values"] == {"efficiency": 0.85}

    # -- Isolation: outputs live under this run's directory. --
    out_resolved = out_dir.resolve()
    assert Path(result.archive_path).resolve().is_relative_to(out_resolved)
    assert Path(result.manifest_path).resolve().is_relative_to(out_resolved)


def test_mixed_flowsheet_re_run_without_overrides_uses_declared_intent(
    tmp_path, monkeypatch
):
    """Removing the override blocks restores the declared intent exactly."""
    from processforge.runner import run_flowsheet

    _install_fake_idaes(monkeypatch)
    _stub_local_versions(monkeypatch)

    out_dir = tmp_path / "mixed_plain"
    monkeypatch.setenv("PROCESSFORGE_OUTPUT_DIR", str(out_dir))

    cfg = _mixed_base(engine_version=None)
    cfg["providers"]["coolprop"]["engine_version"] = ">=6.4"
    cfg["providers"]["idaes"]["engine_version"] = ">=2.0"

    result = run_flowsheet(cfg, no_plot=True)
    assert result.status == "converged"

    manifest = json.loads(Path(result.manifest_path).read_text())
    eff = manifest["provenance"]["effective_config"]
    assert eff["units"]["pump_1"]["delta_p"] == 100000.0
    assert eff["units"]["pump_2"]["efficiency"] == 0.8
    # No override blocks anywhere; the flowsheet declares no `package`, so
    # the effective config records exactly the declared intent (the IDAES
    # default lives in IdaesProviderConfig, not in the flowsheet).
    assert "package" not in eff["providers"]["idaes"]
    for block in list(eff["providers"].values()) + list(eff["units"].values()):
        assert not any(ec.is_override_key(k) for k in block)
    assert manifest["provenance"]["applied_overrides"] == []
