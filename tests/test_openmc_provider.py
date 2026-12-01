"""Tests for the OpenMC provider using a fake ``openmc`` module.

The provider only imports ``openmc`` lazily (inside ``initialize`` /
``run_simulation``), so a stub registered in ``sys.modules`` is enough to
exercise the full build → run → extract pipeline without the real package.
"""

import json
import os
import pathlib
import sys
import types
import copy
from types import SimpleNamespace

import pandas as pd
import pytest
from pydantic import ValidationError

from processforge.providers.openmc import OpenMCProvider
from processforge.schemas.openmc.openmc_model import (
    OpenMCSetting,
    ReactorCoreGeometryConfig,
)
from processforge.types import MaterialDef, OpenMCProviderConfig, UnitConfig


# ---------------------------------------------------------------------------
# Fake openmc module
# ---------------------------------------------------------------------------


class _RunControl:
    result = None
    raise_msg = None
    sp_keff = None
    sp_tallies = None
    calls = []
    # Radii passed to ``openmc.ZCylinder`` during the most recent build — the
    # first entry is the core radius (build_helpers builds the core shell
    # first). Reset between runs by the sweep loop and the fake_openmc fixture.
    cylinders = []


_CTRL = _RunControl()


class _FakeMaterial:
    def __init__(self, material_id, name, **kwargs):
        self.id = material_id
        self.name = name
        self.temperature = None
        self.depletable = False
        self.density = None
        self.density_units = None
        self._nuclides = []
        self._elements = []

    def set_density(self, units, density):
        self.density_units = units
        self.density = density

    def add_nuclide(self, name, percent, percent_type="ao"):
        self._nuclides.append((name, percent, percent_type))

    def add_element(self, element, percent, percent_type="ao"):
        self._elements.append((element, percent, percent_type))


class _FakeMaterials:
    def __init__(self, materials=None):
        self._materials = list(materials or [])


class _FakeRegularMesh:
    pass


class _FakeMeshFilter:
    def __init__(self, mesh):
        self.mesh = mesh


class _FakeTally:
    def __init__(self, tally_id, name=None):
        self.id = tally_id
        self.name = name
        self.filters = []
        self.scores = ["flux"]
        self.nuclides = None
        self.estimator = "tracklength"

    def get_pandas_dataframe(self, scores=None):
        return pd.DataFrame({"mean": [10.0, 20.0], "std. dev.": [1.0, 3.0]})


class _FakeTallies:
    def __init__(self, tallies=None):
        self._tallies = list(tallies or [])


class _FakePoint:
    def __init__(self, xyz):
        self.xyz = xyz


class _FakeIsotropic:
    pass


class _FakeWatt:
    pass


class _FakeDiscrete:
    def __init__(self, values, probabilities):
        self.values = values
        self.probabilities = probabilities


class _FakeIndependentSource:
    pass


class _FakeSettings:
    pass


class _FakeSphere:
    def __init__(self, r=None, boundary_type=None):
        self.r = r
        self.boundary_type = boundary_type

    def __neg__(self):
        return self

    def __pos__(self):
        return self


class _FakeRegion:
    def __init__(self, surf=None, neg=False):
        self.surf = surf
        self.neg = neg

    def __or__(self, other):
        return _FakeRegion()

    def __and__(self, other):
        return _FakeRegion()

    def __pos__(self):
        return self

    def __neg__(self):
        return self


class _FakeSurface:
    def __init__(self, *args, **kwargs):
        pass

    def __pos__(self):
        return _FakeRegion(self)

    def __neg__(self):
        return _FakeRegion(self, neg=True)


class _FakeZCylinder(_FakeSurface):
    """Dedicated fake for ``openmc.ZCylinder`` so the core radius is captured.

    ``build_reactor_core`` calls ``ZCylinder(r=core_radius, ...)`` first, so the
    first recorded radius is the salt core radius and the rest are the
    concentric shell outer radii.
    """

    def __init__(self, *args, **kwargs):
        super().__init__(*args, **kwargs)
        r = kwargs.get("r")
        if r is None and args:
            r = args[0]
        self.r = r
        _CTRL.cylinders.append(r)


class _FakeCell:
    def __init__(self, fill=None, region=None):
        self.fill = fill
        self.region = region


class _FakeGeometry:
    def __init__(self, cells=None):
        self._cells = list(cells or [])


class _FakeStatePoint:
    def __init__(self, path, tallies=None, keff=None):
        self.path = path
        self._tallies = dict(
            tallies if tallies is not None else (_CTRL.sp_tallies or {})
        )
        self.keff = keff if keff is not None else _CTRL.sp_keff

    def get_tally(self, id):
        try:
            return self._tallies[id]
        except KeyError as exc:
            raise KeyError(f"tally {id} not found in statepoint") from exc


class _FakeModel:
    def __init__(self, geometry, materials, settings, tallies=None):
        self.geometry = geometry
        self.materials = materials
        self.settings = settings
        self.tallies = tallies
        # Snapshot the ZCylinder radii captured during the just-completed
        # ``build_reactor_core`` call and clear the shared buffer so the next
        # model build (the EO solver dispatches the unit twice per run) starts
        # fresh. Each ``model.run`` records only its own build's radii.
        self._radii = list(_CTRL.cylinders)
        _CTRL.cylinders.clear()

    def run(self, cwd, export_model_xml=False, **kwargs):
        _CTRL.calls.append(
            {
                "cwd": str(cwd),
                "export_model_xml": export_model_xml,
                "xs_env": os.environ.get("OPENMC_CROSS_SECTIONS"),
                "run_mode": getattr(self.settings, "run_mode", None),
                # Effective solver/geometry values the provider actually built
                # with — proves parameter behaviour, not just metadata.
                "batches": getattr(self.settings, "batches", None),
                "inactive": getattr(self.settings, "inactive", None),
                "particles": getattr(self.settings, "particles", None),
                "radii": list(self._radii),
            }
        )
        if _CTRL.raise_msg:
            raise RuntimeError(_CTRL.raise_msg)
        if _CTRL.result is None:
            return None
        return pathlib.Path(_CTRL.result)


def make_fake_openmc() -> types.ModuleType:
    mod = types.ModuleType("openmc")
    mod.Material = _FakeMaterial
    mod.Materials = _FakeMaterials
    mod.RegularMesh = _FakeRegularMesh
    mod.MeshFilter = _FakeMeshFilter
    mod.Tally = _FakeTally
    mod.Tallies = _FakeTallies
    mod.IndependentSource = _FakeIndependentSource
    mod.Settings = _FakeSettings
    mod.Sphere = _FakeSphere
    mod.ZCylinder = _FakeZCylinder
    mod.XPlane = _FakeSurface
    mod.YPlane = _FakeSurface
    mod.ZPlane = _FakeSurface
    mod.Union = _FakeRegion
    mod.Intersection = _FakeRegion
    mod.Cell = _FakeCell
    mod.Geometry = _FakeGeometry
    mod.StatePoint = _FakeStatePoint
    mod.stats = SimpleNamespace(
        Point=_FakePoint,
        Isotropic=_FakeIsotropic,
        Watt=_FakeWatt,
        Discrete=_FakeDiscrete,
    )
    mod.model = SimpleNamespace(Model=_FakeModel)
    return mod


@pytest.fixture
def fake_openmc(monkeypatch):
    fake = make_fake_openmc()
    monkeypatch.setitem(sys.modules, "openmc", fake)
    _CTRL.calls.clear()
    _CTRL.cylinders.clear()
    _CTRL.result = None
    _CTRL.raise_msg = None
    _CTRL.sp_keff = None
    _CTRL.sp_tallies = None
    return fake


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _mat(id_, name, **overrides):
    base = {
        "id": id_,
        "density": 2.2,
        "density_units": "g/cm3",
        "nuclides": [{"name": "Li7", "percent": 1.0, "percent_type": "ao"}],
    }
    base.update(overrides)
    return MaterialDef.from_dict(base)


def _point_geometry(material="salt", **overrides):
    geo = {
        "source_point": {"xyz": [0.0, 0.0, 0.0]},
        "sphere_radius": 200.0,
        "sphere_material": material,
    }
    geo.update(overrides)
    return geo


def _unit_config(sim_type="eigenvalue_csg", **sc_overrides):
    sc = {
        "batches": 20,
        "inactive": 5,
        "particles": 1000,
        "mesh_tallies": [
            {
                "tally_id": 1,
                "name": "flux",
                "lower_left": [-1, -1, -1],
                "upper_right": [1, 1, 1],
                "dimension": [2, 2, 2],
                "scores": ["flux"],
            }
        ],
    }
    sc.update(sc_overrides)
    return UnitConfig.from_dict(
        {
            "type": "SolverUnit",
            "sim_type": sim_type,
            "solver_config": sc,
            "geometry_config": _point_geometry(),
        }
    )


def _unit_config_reactor(**sc_overrides):
    sc = {"batches": 20, "inactive": 5, "particles": 1000}
    sc.update(sc_overrides)
    geo = {
        "type": "reactor_core",
        "core_radius": 72.5,
        "core_height": 160.0,
        "reflector_thickness": 50.0,
        "core_material": "salt",
        "reflector_material": "graphite",
        "vessel_material": "inconel",
        "source_point": {"xyz": [0.0, 0.0, 0.0]},
    }
    return UnitConfig.from_dict(
        {
            "type": "SolverUnit",
            "sim_type": "eigenvalue_reactor",
            "solver_config": sc,
            "geometry_config": geo,
        }
    )


def _default_materials():
    return {
        "salt": _mat(3, "salt"),
        "graphite": _mat(1, "graphite"),
        "inconel": _mat(4, "inconel"),
    }


def _init_provider(tmp_path, materials, cross_sections=None):
    provider = OpenMCProvider()
    cfg = OpenMCProviderConfig(
        output_dir=str(tmp_path / "openmc_run"), cross_sections=cross_sections
    )
    flowsheet = SimpleNamespace(materials=materials)
    provider.initialize(cfg, flowsheet)
    return provider


# ---------------------------------------------------------------------------
# run_simulation behaviour
# ---------------------------------------------------------------------------


def test_run_eigenvalue_extracts_keff_and_tallies(tmp_path, fake_openmc):
    provider = _init_provider(tmp_path, _default_materials())
    _CTRL.result = str(tmp_path / "openmc_run" / "statepoint.7.h5")
    _CTRL.sp_keff = SimpleNamespace(n=1.02, s=0.004)
    _CTRL.sp_tallies = {1: _FakeTally(1, "flux")}

    result = provider.run_simulation(_unit_config(), {})

    assert result.status == "completed"
    assert result.field_value("k_eff") == pytest.approx(1.02)
    assert result.get_field("k_eff").quantity.std_dev == pytest.approx(0.004)
    # Fake mesh exposes no geometry -> cell volume falls back to 1.0, so the
    # volume-weighted integral is the sum of the per-cell means (10 + 20 = 30)
    # and the mean is 15.0.
    assert result.field_value("tally_1_flux_mean") == pytest.approx(15.0)
    assert result.field_value("tally_1_flux_integrated") == pytest.approx(30.0)
    assert result.diagnostics["run_dir"] == str((tmp_path / "openmc_run").resolve())
    assert result.diagnostics["statepoint_path"].endswith("statepoint.7.h5")


def test_statepoint_path_comes_from_model_run_return(tmp_path, fake_openmc):
    """A stale batches count must not break statepoint discovery."""
    provider = _init_provider(tmp_path, _default_materials())
    _CTRL.result = str(tmp_path / "openmc_run" / "statepoint.7.h5")
    result = provider.run_simulation(_unit_config(batches=999), {})

    assert result.status == "completed"
    assert result.diagnostics["statepoint_path"].endswith("statepoint.7.h5")


def test_cwd_never_changes(tmp_path, fake_openmc):
    provider = _init_provider(tmp_path, _default_materials())
    _CTRL.result = str(tmp_path / "openmc_run" / "statepoint.20.h5")
    cwd_before = pathlib.Path.cwd()

    provider.run_simulation(_unit_config(), {})

    assert pathlib.Path.cwd() == cwd_before
    assert _CTRL.calls[0]["cwd"] == str(tmp_path / "openmc_run")
    assert _CTRL.calls[0]["export_model_xml"] is False


def test_model_run_uses_configured_run_mode(tmp_path, fake_openmc):
    provider = _init_provider(tmp_path, _default_materials())
    _CTRL.result = str(tmp_path / "openmc_run" / "statepoint.20.h5")

    provider.run_simulation(_unit_config("fixed_source_point"), {})

    assert _CTRL.calls[-1]["run_mode"] == "fixed source"

    provider.run_simulation(_unit_config("eigenvalue_csg"), {})

    assert _CTRL.calls[-1]["run_mode"] == "eigenvalue"


def test_cross_sections_env_set_during_run_and_restored(tmp_path, fake_openmc):
    xs_file = tmp_path / "cross_sections.xml"
    xs_file.write_text("<cross_sections/>")
    provider = _init_provider(tmp_path, _default_materials())
    _CTRL.result = str(tmp_path / "openmc_run" / "statepoint.20.h5")

    prior = os.environ.get("OPENMC_CROSS_SECTIONS")
    provider.run_simulation(_unit_config(cross_sections=str(xs_file)), {})

    assert _CTRL.calls[0]["xs_env"] == str(xs_file)
    assert os.environ.get("OPENMC_CROSS_SECTIONS") == prior


def test_run_exception_returns_failed_result(tmp_path, fake_openmc):
    provider = _init_provider(tmp_path, _default_materials())
    _CTRL.raise_msg = "boom: no cross sections loaded"

    prior = os.environ.get("OPENMC_CROSS_SECTIONS")
    xs_file = tmp_path / "custom" / "xs.xml"
    xs_file.parent.mkdir(parents=True)
    xs_file.write_text("<cross_sections/>")
    result = provider.run_simulation(_unit_config(cross_sections=str(xs_file)), {})

    assert result.status == "failed"
    assert "boom" in result.diagnostics["error"]
    assert result.diagnostics["run_dir"] == str((tmp_path / "openmc_run").resolve())
    assert os.environ.get("OPENMC_CROSS_SECTIONS") == prior


def test_run_exception_is_classified(tmp_path, fake_openmc):
    """A nuclear-data run failure must be classified with source='provider'."""
    from processforge.providers.errors import NUCLEAR_DATA

    provider = _init_provider(tmp_path, _default_materials())
    _CTRL.raise_msg = (
        "Nuclear data library does not contain cross sections for Ni58 at or near "
        "400.000000 K. Available temperatures are 300 K."
    )
    result = provider.run_simulation(_unit_config(), {})

    assert result.status == "failed"
    assert result.error is not None
    assert result.error.category == NUCLEAR_DATA
    assert result.error.source == "provider"
    assert result.diagnostics["error_category"] == NUCLEAR_DATA
    assert "temperature" in result.error.hint.lower()


def test_run_without_statepoint_returns_failed(tmp_path, fake_openmc):
    provider = _init_provider(tmp_path, _default_materials())
    result = provider.run_simulation(_unit_config(), {})

    assert result.status == "failed"
    assert "no statepoint" in result.diagnostics["error"]


def test_missing_tally_recorded_as_warning(tmp_path, fake_openmc):
    provider = _init_provider(tmp_path, _default_materials())
    _CTRL.result = str(tmp_path / "openmc_run" / "statepoint.20.h5")

    # Statepoint exposes no tallies — extraction should degrade with a warning.
    result = provider.run_simulation(
        _unit_config(
            mesh_tallies=[
                {
                    "tally_id": 7,
                    "name": "ghost",
                    "lower_left": [-1, -1, -1],
                    "upper_right": [1, 1, 1],
                    "dimension": [2, 2, 2],
                    "scores": ["flux"],
                }
            ]
        ),
        {},
    )

    assert result.status == "completed"
    assert any("tally id=7" in w for w in result.diagnostics["tally_warnings"])


# ---------------------------------------------------------------------------
# initialize validation
# ---------------------------------------------------------------------------


def test_initialize_rejects_duplicate_material_ids(tmp_path, fake_openmc):
    materials = {
        "salt_a": _mat(3, "salt_a"),
        "salt_b": _mat(3, "salt_b"),
    }
    with pytest.raises(ValueError, match="id=3"):
        _init_provider(tmp_path, materials)


def test_initialize_rejects_missing_cross_sections(tmp_path, fake_openmc):
    missing = str(tmp_path / "does_not_exist" / "cross_sections.xml")
    with pytest.raises(RuntimeError, match="cross-sections file not found"):
        _init_provider(tmp_path, _default_materials(), cross_sections=missing)


# ---------------------------------------------------------------------------
# validate_material
# ---------------------------------------------------------------------------


def test_validate_material_accepts_valid(tmp_path):
    errors = OpenMCProvider.validate_material(
        "salt", _mat(3, "salt", density_units="sum"), None
    )
    assert errors == []


def test_validate_material_requires_density_unless_sum(tmp_path):
    errors = OpenMCProvider.validate_material(
        "salt", _mat(3, "salt", density=None), None
    )
    assert any("density" in e for e in errors)


def test_validate_material_rejects_invalid_density_units(tmp_path):
    errors = OpenMCProvider.validate_material(
        "salt", _mat(3, "salt", density_units="lightyears"), None
    )
    assert any("density_units" in e for e in errors)


def test_validate_material_rejects_no_components(tmp_path):
    errors = OpenMCProvider.validate_material(
        "salt", _mat(3, "salt", nuclides=[], elements=[]), None
    )
    assert any("nuclides or elements" in e for e in errors)


def test_validate_material_rejects_malformed_nuclides(tmp_path):
    mdef = _mat(3, "salt", nuclides=[{"percent": 1.0}])
    errors = OpenMCProvider.validate_material("salt", mdef, None)
    assert any("missing 'name'" in e for e in errors)


def test_validate_material_rejects_bad_percent_type(tmp_path):
    mdef = _mat(
        3, "salt", nuclides=[{"name": "Li7", "percent": 1.0, "percent_type": "wt"}]
    )
    errors = OpenMCProvider.validate_material("salt", mdef, None)
    assert any("percent_type" in e for e in errors)


def test_validate_material_rejects_non_dict_element(tmp_path):
    mdef = _mat(3, "salt", elements=["not-a-dict"])
    errors = OpenMCProvider.validate_material("salt", mdef, None)
    assert any("elements[0]" in e for e in errors)


# ---------------------------------------------------------------------------
# OpenMCSetting schema validation
# ---------------------------------------------------------------------------


def test_openmc_setting_minimal_defaults():
    cfg = OpenMCSetting()
    assert cfg.batches == 20
    assert cfg.inactive == 5
    assert cfg.particles == 1000
    assert cfg.run_mode.value == "eigenvalue"


def test_openmc_setting_rejects_invalid_run_mode():
    with pytest.raises(ValidationError):
        OpenMCSetting(run_mode="fixed_source_with_underscores")


def test_openmc_setting_accepts_enum_string_coercion():
    cfg = OpenMCSetting(run_mode="fixed source")
    assert cfg.run_mode.value == "fixed source"


def test_openmc_setting_resolution_preset_overrides():
    cfg = OpenMCSetting(resolution="high")
    assert cfg.batches == 50
    assert cfg.inactive == 10
    assert cfg.particles == 100000


def test_openmc_setting_rejects_inconsistent_mesh_dims():
    with pytest.raises(ValidationError):
        OpenMCSetting(
            mesh_tallies=[
                {
                    "tally_id": 1,
                    "lower_left": [0, 0, 0],
                    "upper_right": [1, 1],
                    "dimension": [2, 2, 2],
                    "scores": ["flux"],
                }
            ]
        )


def test_openmc_setting_rejects_duplicate_tally_ids():
    tally = {
        "tally_id": 1,
        "lower_left": [0, 0, 0],
        "upper_right": [1, 1, 1],
        "dimension": [2, 2, 2],
        "scores": ["flux"],
    }
    with pytest.raises(ValidationError):
        OpenMCSetting(mesh_tallies=[tally, dict(tally)])


def test_openmc_setting_rejects_empty_scores():
    with pytest.raises(ValidationError):
        OpenMCSetting(
            mesh_tallies=[
                {
                    "tally_id": 1,
                    "lower_left": [0, 0, 0],
                    "upper_right": [1, 1, 1],
                    "dimension": [2, 2, 2],
                    "scores": [],
                }
            ]
        )


# ---------------------------------------------------------------------------
# ReactorCoreGeometryConfig validation
# ---------------------------------------------------------------------------


def test_reactor_core_geometry_rejects_unknown_material():
    with pytest.raises(ValidationError):
        ReactorCoreGeometryConfig.model_validate(
            {
                "core_radius": 72.5,
                "core_height": 160.0,
                "core_material": "nope",
                "reflector_material": "graphite",
                "vessel_material": "inconel",
            },
            context={"materials": {"graphite", "inconel"}},
        )


def test_reactor_core_geometry_accepts_valid():
    cfg = ReactorCoreGeometryConfig.model_validate(
        {
            "core_radius": 72.5,
            "core_height": 160.0,
            "core_material": "salt",
            "reflector_material": "graphite",
            "vessel_material": "inconel",
        },
        context={"materials": {"salt", "graphite", "inconel"}},
    )
    assert cfg.core_material == "salt"


def test_run_reactor_core_builds_and_runs(tmp_path, fake_openmc):
    """The approximate reactor geometry builds and runs in eigenvalue mode."""
    provider = _init_provider(tmp_path, _default_materials())
    _CTRL.result = str(tmp_path / "openmc_run" / "statepoint.20.h5")
    _CTRL.sp_keff = SimpleNamespace(n=1.01, s=0.003)

    result = provider.run_simulation(_unit_config_reactor(), {})

    assert result.status == "completed"
    assert result.field_value("k_eff") == pytest.approx(1.01)
    assert _CTRL.calls[-1]["run_mode"] == "eigenvalue"


# ---------------------------------------------------------------------------
# Cross-section provenance in run metadata
# ---------------------------------------------------------------------------


def test_run_records_cross_sections_status_set(tmp_path, fake_openmc):
    """A configured cross-section file is recorded as ``set`` with its source."""
    xs_file = tmp_path / "cross_sections.xml"
    xs_file.write_text("<cross_sections/>")
    provider = _init_provider(tmp_path, _default_materials())
    _CTRL.result = str(tmp_path / "openmc_run" / "statepoint.20.h5")

    result = provider.run_simulation(_unit_config(cross_sections=str(xs_file)), {})

    assert result.status == "completed"
    xs = result.diagnostics["cross_sections"]
    assert xs["status"] == "set"
    assert xs["source"] == "solver_config"
    assert xs["resolved_path"] == str(xs_file)
    assert xs["env_var"] == "OPENMC_CROSS_SECTIONS"


def test_run_records_provider_config_source(tmp_path, fake_openmc):
    """Provider-level cross_sections are attributed to 'provider_config'."""
    xs_file = tmp_path / "cross_sections.xml"
    xs_file.write_text("<cross_sections/>")
    provider = _init_provider(tmp_path, _default_materials(), cross_sections=str(xs_file))
    _CTRL.result = str(tmp_path / "openmc_run" / "statepoint.20.h5")

    result = provider.run_simulation(_unit_config(), {})

    assert result.status == "completed"
    xs = result.diagnostics["cross_sections"]
    assert xs["status"] == "set"
    assert xs["source"] == "provider_config"
    assert xs["resolved_path"] == str(xs_file)


def test_run_records_cross_sections_status_unset(tmp_path, fake_openmc, monkeypatch):
    """No cross-section configuration anywhere is recorded as ``unset``."""
    monkeypatch.delenv("OPENMC_CROSS_SECTIONS", raising=False)
    provider = _init_provider(tmp_path, _default_materials())
    _CTRL.result = str(tmp_path / "openmc_run" / "statepoint.20.h5")

    result = provider.run_simulation(_unit_config(), {})

    assert result.status == "completed"
    xs = result.diagnostics["cross_sections"]
    assert xs["status"] == "unset"
    assert xs["source"] == "none"
    assert xs["resolved_path"] is None


def test_run_missing_cross_sections_returns_failed_with_status(tmp_path, fake_openmc):
    """A configured-but-missing file fails the run and records ``not_found``."""
    missing = tmp_path / "nope" / "cross_sections.xml"
    provider = _init_provider(tmp_path, _default_materials())

    result = provider.run_simulation(
        _unit_config(cross_sections=str(missing)), {}
    )

    assert result.status == "failed"
    xs = result.diagnostics["cross_sections"]
    assert xs["status"] == "not_found"
    assert xs["source"] == "solver_config"
    assert xs["resolved_path"] == str(missing)
    assert result.diagnostics["error_category"] == "cross_sections"


def test_initialize_records_provider_cross_sections_meta(tmp_path, fake_openmc):
    """initialize() records provider-level cross-section provenance."""
    xs_file = tmp_path / "cross_sections.xml"
    xs_file.write_text("<cross_sections/>")
    provider = _init_provider(tmp_path, _default_materials(), cross_sections=str(xs_file))

    assert provider._cross_sections_meta.status == "set"
    assert provider._cross_sections_meta.source == "provider_config"


# ---------------------------------------------------------------------------
# End-to-end: MSRE reference flowsheet through run_flowsheet
# ---------------------------------------------------------------------------


def test_run_flowsheet_msre_records_pin_and_cross_sections(
    tmp_path, monkeypatch, fake_openmc
):
    """The MSRE reference case records the full contract in run metadata.

    Runs the shipped ``flowsheets/openmc/msre_eigenvalue.json`` end to end
    (fake ``openmc`` backend, stubbed version resolution) and asserts the
    persisted run metadata carries:

    * the flowsheet's ``pinned_version`` and the resolved OpenMC version,
    * the *effective* merged config (``openmc_overrides`` applied),
    * the per-unit cross-section path/status.
    """
    from processforge import engine_config as ec
    from processforge.providers import manager as provider_manager
    from processforge.providers import registry
    from processforge.runner import run_flowsheet

    # Run the flowsheet through the local (in-process) provider path: the
    # fake ``openmc`` module stands in for the container runtime and the
    # version resolution is stubbed to the Dockerfile-pinned 0.15.3.
    monkeypatch.setattr(registry, "is_containerized", lambda _t: False)
    monkeypatch.setattr(provider_manager, "is_containerized", lambda _t: False)
    monkeypatch.setattr(
        "processforge.runner.is_containerized", lambda _t: False
    )
    monkeypatch.setattr(
        ec,
        "resolve_engine_version",
        lambda engine: "0.15.3" if engine == "openmc" else None,
    )

    # A real cross-section file so the provider resolves status="set".
    xs_dir = tmp_path / "xsdata" / "cross_sections"
    xs_dir.mkdir(parents=True)
    xs_file = xs_dir / "cross_sections.xml"
    xs_file.write_text("<cross_sections/>")
    monkeypatch.setenv("OPENMC_DATA_ROOT", str(tmp_path / "xsdata"))
    monkeypatch.setenv("PROCESSFORGE_OUTPUT_DIR", str(tmp_path / "out"))

    flowsheet = (
        pathlib.Path(__file__).resolve().parents[1]
        / "flowsheets"
        / "openmc"
        / "msre_eigenvalue.json"
    )
    with open(flowsheet, "r", encoding="utf-8") as f:
        config = json.load(f)

    # The runner requires every unit to resolve a thermo provider; inject the
    # built-in CoolProp (test-only — the shipped flowsheet stays scoped to the
    # override/version-pin contract).
    config["providers"]["coolprop"] = {"type": "coolprop"}

    _CTRL.result = str(tmp_path / "out" / "statepoint.20.h5")
    _CTRL.sp_keff = SimpleNamespace(n=1.01, s=0.003)
    _CTRL.sp_tallies = {1: _FakeTally(1, "flux")}

    result = run_flowsheet(config, no_plot=True)

    assert result.status == "converged"

    manifest = json.loads(pathlib.Path(result.manifest_path).read_text())
    prov = manifest["provenance"]

    # Flowsheet pin + resolved container version.
    assert (
        prov["engine_versions"]["providers"]["openmc"]["pinned_version"]
        == "0.15.3"
    )
    assert (
        prov["engine_versions"]["providers"]["openmc"]["resolved_version"]
        == "0.15.3"
    )

    # Effective merged config: the openmc_overrides entry patched batches.
    assert (
        prov["effective_config"]["units"]["openmc_solver"]["solver_config"]["batches"]
        == 30
    )
    assert "openmc_overrides" not in prov["effective_config"]["units"]["openmc_solver"]

    # Cross-section path/status recorded per unit.
    xs_meta = prov["cross_sections"]["openmc_solver"]
    assert xs_meta["status"] == "set"
    assert xs_meta["source"] == "provider_config"
    assert xs_meta["resolved_path"] == str(xs_file)
    assert xs_meta["env_var"] == "OPENMC_CROSS_SECTIONS"


# ---------------------------------------------------------------------------
# End-to-end: MSRE parameter sweep with isolated run metadata
# ---------------------------------------------------------------------------


def test_msre_parameter_sweep_isolates_run_metadata(
    tmp_path, monkeypatch, fake_openmc
):
    """MSRE parameter sweep in memory with isolated run metadata per point.

    Varies intent fields (particles, core_radius, batches) alongside inline
    ``openmc_overrides`` values and version gates. Each sweep point runs
    end-to-end with a distinct output directory.  Asserts per-point
    correctness and cross-point isolation (no run_id / hash / config leak).
    """
    from processforge import engine_config as ec
    from processforge.providers import manager as provider_manager
    from processforge.providers import registry
    from processforge.runner import run_flowsheet

    # -- Same backend stubbing as the single-point MSRE test above --
    monkeypatch.setattr(registry, "is_containerized", lambda _t: False)
    monkeypatch.setattr(provider_manager, "is_containerized", lambda _t: False)
    monkeypatch.setattr(
        "processforge.runner.is_containerized", lambda _t: False
    )
    monkeypatch.setattr(
        ec,
        "resolve_engine_version",
        lambda engine: "0.15.3" if engine == "openmc" else None,
    )

    xs_dir = tmp_path / "xsdata" / "cross_sections"
    xs_dir.mkdir(parents=True)
    xs_file = xs_dir / "cross_sections.xml"
    xs_file.write_text("<cross_sections/>")
    monkeypatch.setenv("OPENMC_DATA_ROOT", str(tmp_path / "xsdata"))

    flowsheet = (
        pathlib.Path(__file__).resolve().parents[1]
        / "flowsheets"
        / "openmc"
        / "msre_eigenvalue.json"
    )
    with open(flowsheet, "r", encoding="utf-8") as f:
        base = json.load(f)

    # Snapshot the shipped flowsheet directory before the sweep — proves the
    # parameter sweep created no extra flowsheet JSON files (acceptance: the
    # sweep runs in memory without writing per-point flowsheet files).
    flowsheets_root = pathlib.Path(__file__).resolve().parents[1] / "flowsheets"
    before_flowsheet_files = {
        str(p.relative_to(flowsheets_root))
        for p in flowsheets_root.rglob("*.json")
    }

    sweep_points = [
        {
            "name": "baseline",
            "setup": lambda unit: None,
            "expect": {
                "batches": 30,
                "particles": 20000,
                "core_radius": 72.5,
                "overrides_applied": 1,
                "override_values": {"batches": 30},
            },
        },
        {
            "name": "intent+override",
            "setup": lambda unit: (
                # intent mutations
                unit["solver_config"].__setitem__("particles", 40000),
                unit["geometry_config"].__setitem__("core_radius", 80.0),
                # override mutation
                unit["openmc_overrides"][0]["values"].__setitem__("batches", 50),
            ),
            "expect": {
                "batches": 50,
                "particles": 40000,
                "core_radius": 80.0,
                "overrides_applied": 1,
                "override_values": {"batches": 50},
            },
        },
        {
            "name": "version-gated-skip",
            "setup": lambda unit: (
                unit["solver_config"].__setitem__("batches", 20),
                unit["openmc_overrides"][0].__setitem__(
                    "versions", [">=0.20"]
                ),
            ),
            "expect": {
                "batches": 20,
                "particles": 20000,
                "core_radius": 72.5,
                "overrides_applied": 0,
            },
        },
        {
            "name": "no-override",
            "setup": lambda unit: (
                unit["solver_config"].__setitem__("batches", 25),
                unit.pop("openmc_overrides", None),
            ),
            "expect": {
                "batches": 25,
                "particles": 20000,
                "core_radius": 72.5,
                "overrides_applied": 0,
            },
        },
    ]

    point_results = []
    for i, point in enumerate(sweep_points):
        sweep_dir = tmp_path / f"sweep_{i}"
        monkeypatch.setenv("PROCESSFORGE_OUTPUT_DIR", str(sweep_dir))

        config = copy.deepcopy(base)
        config["providers"]["coolprop"] = {"type": "coolprop"}

        unit = config["units"]["openmc_solver"]
        point["setup"](unit)

        # Reset fake OpenMC run control for this point.
        _CTRL.calls.clear()
        _CTRL.cylinders.clear()
        _CTRL.result = str(sweep_dir / "statepoint.20.h5")
        _CTRL.raise_msg = None
        _CTRL.sp_keff = SimpleNamespace(n=1.01, s=0.003)
        _CTRL.sp_tallies = {1: _FakeTally(1, "flux")}

        result = run_flowsheet(config, no_plot=True)
        assert result.status == "converged", (
            f"sweep point {point['name']} failed to converge"
        )

        manifest = json.loads(
            pathlib.Path(result.manifest_path).read_text()
        )
        point_results.append((result, manifest))

        prov = manifest["provenance"]
        eff_unit = prov["effective_config"]["units"]["openmc_solver"]

        # solver_config carries the effective merged values.
        assert (
            eff_unit["solver_config"]["batches"]
            == point["expect"]["batches"]
        )
        assert (
            eff_unit["solver_config"]["particles"]
            == point["expect"]["particles"]
        )
        assert (
            eff_unit["geometry_config"]["core_radius"]
            == point["expect"]["core_radius"]
        )
        # Override block stripped after merge.
        assert "openmc_overrides" not in eff_unit

        # Pin + resolved version recorded.
        openmc_ver = prov["engine_versions"]["providers"]["openmc"]
        assert openmc_ver["pinned_version"] == "0.15.3"
        assert openmc_ver["resolved_version"] == "0.15.3"

        # Override audit trail.
        applied = prov["applied_overrides"]
        assert len(applied) == point["expect"]["overrides_applied"]
        if point["expect"]["overrides_applied"] > 0:
            assert applied[0]["source"] == "openmc_overrides"
            assert applied[0]["values"] == point["expect"]["override_values"]

        # Cross-section provenance.
        xs_meta = prov["cross_sections"]["openmc_solver"]
        assert xs_meta["status"] == "set"
        assert xs_meta["source"] == "provider_config"
        assert xs_meta["resolved_path"] == str(xs_file)
        assert xs_meta["env_var"] == "OPENMC_CROSS_SECTIONS"

        # ----------------------------------------------------------------
        # Provider build-time behaviour + output/path isolation per point.
        # ----------------------------------------------------------------
        # The EO solver dispatches the SolverUnit twice per run (once during
        # _build_units and once during assemble_from_solution); both dispatches
        # share the same provider instance, so they must share the same cwd
        # and effective values. At least one call must have happened.
        assert len(_CTRL.calls) >= 1, (
            f"sweep point {point['name']} did not invoke the provider"
        )
        expected_run_dir = (sweep_dir / "openmc" / "msre_run").resolve()

        # Every provider dispatch in this point ran in this sweep's run dir.
        for j, call in enumerate(_CTRL.calls):
            assert pathlib.Path(call["cwd"]).resolve() == expected_run_dir, (
                f"sweep point {point['name']} call #{j} ran in "
                f"{call['cwd']}, expected {expected_run_dir}"
            )
            # The provider actually built the model with the effective solver
            # values — proves parameter behaviour, not just metadata.
            assert call["batches"] == point["expect"]["batches"], (
                f"sweep point {point['name']} call #{j} built with "
                f"batches={call['batches']}, "
                f"expected {point['expect']['batches']}"
            )
            assert call["particles"] == point["expect"]["particles"], (
                f"sweep point {point['name']} call #{j} built with "
                f"particles={call['particles']}, "
                f"expected {point['expect']['particles']}"
            )
            # Reactor-core geometry: 5 shells (core + reflector + vessel + gap +
            # structure); the first ZCylinder radius is the salt core radius.
            assert len(call["radii"]) == 5, (
                f"sweep point {point['name']} call #{j} built "
                f"{len(call['radii'])} shells, expected 5"
            )
            assert call["radii"][0] == pytest.approx(
                point["expect"]["core_radius"]
            ), (
                f"sweep point {point['name']} call #{j} core radius="
                f"{call['radii'][0]}, "
                f"expected {point['expect']['core_radius']}"
            )

        # The persisted archive + manifest live under this sweep's output root.
        sweep_dir_resolved = sweep_dir.resolve()
        assert pathlib.Path(result.archive_path).resolve().is_relative_to(
            sweep_dir_resolved
        ), (
            f"sweep point {point['name']} archive_path "
            f"{result.archive_path} escaped {sweep_dir_resolved}"
        )
        assert pathlib.Path(result.manifest_path).resolve().is_relative_to(
            sweep_dir_resolved
        ), (
            f"sweep point {point['name']} manifest_path "
            f"{result.manifest_path} escaped {sweep_dir_resolved}"
        )
        # The manifest's run_id matches the returned RunResult.
        assert manifest["run_id"] == result.run_id, (
            f"sweep point {point['name']} manifest run_id "
            f"{manifest['run_id']} != result.run_id {result.run_id}"
        )

    # ------------------------------------------------------------------
    # Cross-point isolation assertions
    # ------------------------------------------------------------------
    run_ids = [r[0].run_id for r in point_results]
    assert len(set(run_ids)) == len(run_ids), "run_ids leaked across points"

    hashes = [r[0].flowsheet_hash for r in point_results]
    assert len(set(hashes)) == len(hashes), (
        "flowsheet_hash leaked across points"
    )

    # Each sweep point persisted to its own archive path (no reuse).
    archive_paths = [r[0].archive_path for r in point_results]
    assert len(set(archive_paths)) == len(archive_paths), (
        "archive_path leaked across points"
    )

    # The in-memory base flowsheet dict was not mutated by any sweep point —
    # deep-copy + the runner's own JSON round-trip keep points isolated.
    assert "openmc_overrides" in base["units"]["openmc_solver"], (
        "base flowsheet lost its openmc_overrides block (mutated by a sweep point)"
    )
    assert base["units"]["openmc_solver"]["solver_config"]["particles"] == 20000, (
        "base flowsheet solver_config.particles was mutated by a sweep point"
    )
    assert (
        base["units"]["openmc_solver"]["geometry_config"]["core_radius"] == 72.5
    ), "base flowsheet core_radius was mutated by a sweep point"

    # The shipped flowsheet directory is unchanged — no per-point flowsheet
    # JSON was written by the sweep.
    after_flowsheet_files = {
        str(p.relative_to(flowsheets_root))
        for p in flowsheets_root.rglob("*.json")
    }
    assert before_flowsheet_files == after_flowsheet_files, (
        "sweep wrote/removed flowsheet JSON files under flowsheets/"
    )

    # Point 0 still carries its baseline values.
    p0_eff = point_results[0][1]["provenance"]["effective_config"]["units"][
        "openmc_solver"
    ]
    assert p0_eff["solver_config"]["batches"] == 30
    assert p0_eff["solver_config"]["particles"] == 20000
    assert p0_eff["geometry_config"]["core_radius"] == 72.5
