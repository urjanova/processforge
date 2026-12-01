"""Tests for the FESTIM provider (in-process architecture).

These tests validate:
- The provider registers correctly.
- The provider satisfies the AbstractProvider contract.
- Material validation catches missing/invalid D_0/E_D.
- FestimProviderConfig parses from dict correctly.
- The strategy registry and dispatch work correctly.
- The strategy builds a ``HydrogenTransportProblem`` from the typed
  ``FestimModel`` (via a ``fake_festim`` module injected into ``sys.modules``).
- ``run_simulation`` runs the problem in the resolved run directory and
  extracts scalars + time-series from the exports.

Surrogate TDS Observable (test-only)
------------------------------------
The fake ``HydrogenTransportProblem`` can optionally emit a deterministic,
synthetic TDS response when ``_FESTIM_CTRL.sensitivity`` is enabled.  This is
*not* a physical desorption model — it is a deliberately simplified algebraic
surrogate used only inside the test suite to prove that the parameter sweep
actually varies the *built* FESTIM model and that the intent /
``festim_overrides`` separation is observable in the outputs.

Definition (all quantities read from the built ``HydrogenTransportProblem``)::

    trap_density       = Σ n_i        # n_i of each implicit (empty-trap) species
                                      # appearing as a reaction reactant [mol/m³]
    detrapping_energy  = mean(E_p)    # mean detrapping barrier of reactions that
                                      # have a product [eV]
    detrapping_factor  = 1.0 / (1.0 + detrapping_energy)   # ∈ (0, 1]
    mesh_factor        = num_vertices / (num_vertices + 700.0)  # → 1.0 as mesh refines
    peak_flux          = trap_density × detrapping_factor × mesh_factor

``peak_flux`` is written to every scalar export and
``data = [0.5, 0.75, 1.0] × peak_flux`` to every time-series export, so the
sweep test can assert *relative* sensitivity:

* higher trap density            → higher ``peak_flux``  (monotonic)
* higher detrapping energy       → lower  ``peak_flux``  (anti-monotonic)
* finer mesh                     → higher ``peak_flux``  (toward the fine limit)
* solver/stepsize-only override  → same   ``peak_flux``  (physics unchanged)

When ``_FESTIM_CTRL.sensitivity`` is ``False`` (default) the fake backend
emits the constant ``12.34`` values used by every other provider test.
"""

from __future__ import annotations

import importlib
import json
import sys
import types
import copy
from pathlib import Path
from types import SimpleNamespace

import pytest
from loguru import logger

from processforge.providers.base import AbstractProvider
from processforge.providers.registry import _PROVIDERS
from processforge.types import MaterialDef

# Ensure the festim provider module is imported (self-registers on import)
importlib.import_module("processforge.providers.festim")


# ---------------------------------------------------------------------------
# fake_festim — minimal stand-in for the `festim` package
# ---------------------------------------------------------------------------


class _FakeMesh1D:
    def __init__(self, vertices):
        self.vertices = vertices


class _FakeMaterial:
    def __init__(
        self,
        D_0,
        E_D,
        K_S_0=None,
        E_K_S=None,
        thermal_conductivity=None,
        density=None,
        heat_capacity=None,
        name=None,
        solubility_law="none",
    ):
        self.D_0 = D_0
        self.E_D = E_D
        self.K_S_0 = K_S_0
        self.E_K_S = E_K_S
        self.thermal_conductivity = thermal_conductivity
        self.density = density
        self.heat_capacity = heat_capacity
        self.name = name
        self.solubility_law = solubility_law


class _FakeSpecies:
    def __init__(self, name, mobile=True):
        self.name = name
        self.mobile = mobile

    def __str__(self):
        return self.name


class _FakeImplicitSpecies:
    def __init__(self, n, others=None, name=None):
        self.n = n
        self.others = others
        self.name = name


class _FakeVolumeSubdomain1D:
    def __init__(self, id, borders, material):
        self.id = id
        self.borders = borders
        self.material = material


class _FakeSurfaceSubdomain1D:
    def __init__(self, id, x):
        self.id = id
        self.x = x


class _FakeReaction:
    def __init__(self, reactant, k_0, E_k, volume, product=None, p_0=None, E_p=None):
        self.reactant = reactant
        self.k_0 = k_0
        self.E_k = E_k
        self.volume = volume
        self.product = product
        self.p_0 = p_0
        self.E_p = E_p


class _FakeParticleSource:
    def __init__(self, value, volume, species):
        self.value = value
        self.volume = volume
        self.species = species


class _FakeInitialConcentration:
    def __init__(self, value, volume, species):
        self.value = value
        self.volume = volume
        self.species = species


class _FakeFixedConcentrationBC:
    def __init__(self, subdomain, value, species):
        self.subdomain = subdomain
        self.value = value
        self.species = species


class _FakeParticleFluxBC:
    def __init__(self, subdomain, value, species):
        self.subdomain = subdomain
        self.value = value
        self.species = species


class _FakeSievertsBC:
    def __init__(self, subdomain, S_0, E_S, pressure, species):
        self.subdomain = subdomain
        self.S_0 = S_0
        self.E_S = E_S
        self.pressure = pressure
        self.species = species


class _FakeHenrysBC:
    def __init__(self, subdomain, H_0, E_H, pressure, species):
        self.subdomain = subdomain
        self.H_0 = H_0
        self.E_H = E_H
        self.pressure = pressure
        self.species = species


class _FakeSurfaceFlux:
    def __init__(self, field, surface, filename=None):
        self.field = field
        self.surface = surface
        self.filename = filename
        self.t = []
        self.data = []
        self.value = None

    @property
    def title(self):
        return f"{self.field.name} flux surface {self.surface.id}"


class _FakeTotalVolume:
    def __init__(self, field, volume, filename=None):
        self.field = field
        self.volume = volume
        self.filename = filename
        self.t = []
        self.data = []
        self.value = None

    @property
    def title(self):
        return f"Total {self.field.name} volume {self.volume.id}"


class _FakeProfile1DExport:
    def __init__(self, field, subdomain=None, times=None):
        self.field = field
        self.subdomain = subdomain
        self.times = times
        self.t = []
        self.data = []
        self.x = [0.0, 1.0]


class _FakeStepsize:
    def __init__(
        self,
        initial_value,
        growth_factor=None,
        cutback_factor=None,
        target_nb_iterations=None,
        max_stepsize=None,
        milestones=None,
    ):
        self.initial_value = initial_value
        self.growth_factor = growth_factor
        self.cutback_factor = cutback_factor
        self.target_nb_iterations = target_nb_iterations
        self.max_stepsize = max_stepsize
        self.milestones = milestones or []


class _FakeSettings:
    def __init__(
        self,
        atol,
        rtol,
        max_iterations=30,
        transient=True,
        final_time=None,
        element_degree=1,
        stepsize=None,
        convergence_criterion="residual",
    ):
        self.atol = atol
        self.rtol = rtol
        self.max_iterations = max_iterations
        self.transient = transient
        self.final_time = final_time
        self.element_degree = element_degree
        self.stepsize = stepsize
        self.convergence_criterion = convergence_criterion


class _FESTIM_CTRL:
    """Test-level run record for the fake FESTIM backend.

    ``calls`` records every ``problem.run()`` invocation so sweep tests can
    assert that the *built model* actually carried the effective intent and
    numerical values — proving parameter behaviour, not just metadata.
    """

    calls: list[dict] = []
    sensitivity: bool = False

    @classmethod
    def reset(cls, *, sensitivity: bool = False) -> None:
        cls.calls.clear()
        cls.sensitivity = sensitivity

    @classmethod
    def last(cls) -> dict | None:
        return cls.calls[-1] if cls.calls else None


class _FakeHydrogenTransportProblem:
    """Minimal stand-in for ``festim.HydrogenTransportProblem``.

    In normal mode every export receives the fixed scalar ``12.34`` so existing
    tests require no changes.  When ``_FESTIM_CTRL.sensitivity`` is enabled it
    emits the :ref:`surrogate TDS observable <surrogate-tds>` defined in the
    module docstring, derived from the *built* mesh, traps and reactions.
    """

    def __init__(self, **kwargs):
        self.__dict__.update(kwargs)

    @staticmethod
    def _reaction_intent(problem) -> tuple[list[float], list[float]]:
        """Return per-reaction trap densities and detrapping barriers.

        Trap density is the sum of ``n`` across the implicit (empty-trap)
        species acting as reactants; the barrier is the reaction's ``E_p``
        (present only for detrapping reactions with a product).
        """
        traps: list[float] = []
        barriers: list[float] = []
        for rxn in getattr(problem, "reactions", []) or []:
            density = 0.0
            for reactant in rxn.reactant:
                if hasattr(reactant, "n"):
                    density += float(reactant.n)
            traps.append(density)
            if rxn.product and rxn.E_p is not None:
                barriers.append(float(rxn.E_p))
        return traps, barriers

    def _surrogate_peak(self) -> float:
        """Compute the deterministic surrogate TDS peak flux.

        See the module docstring for the formula, units and the explicit
        "test surrogate, not a physical desorption model" caveat.
        """
        traps, barriers = self._reaction_intent(self)
        trap_density = sum(traps)
        detrapping_energy = sum(barriers) / len(barriers) if barriers else 0.0
        detrapping_factor = 1.0 / (1.0 + detrapping_energy)

        mesh = getattr(self, "mesh", None)
        num_vertices = len(getattr(mesh, "vertices", [])) if mesh is not None else 0
        mesh_factor = num_vertices / (num_vertices + 700.0)

        peak = trap_density * detrapping_factor * mesh_factor
        logger.debug(
            f"fake FESTIM surrogate: trap_density={trap_density:.4f} "
            f"detrapping_energy={detrapping_energy:.3f} "
            f"mesh_vertices={num_vertices} peak_flux={peak:.6f}"
        )
        return float(peak)

    def initialise(self):
        pass

    def run(self):
        peak = self._surrogate_peak() if _FESTIM_CTRL.sensitivity else None
        for export in getattr(self, "exports", []) or []:
            if hasattr(export, "title"):
                export.value = peak if peak is not None else 12.34
            export.t = [0.0, 1.0, 2.0]
            export.data = (
                [0.5 * peak, 0.75 * peak, 1.0 * peak]
                if peak is not None
                else [1.0, 2.0, 3.0]
            )
        self._capture_run(peak)

    def _capture_run(self, peak: "float | None"):
        """Record the built model + execution context for sweep assertions."""
        traps, barriers = self._reaction_intent(self)

        mesh = getattr(self, "mesh", None)
        num_vertices = len(getattr(mesh, "vertices", [])) if mesh is not None else 0

        settings = getattr(self, "settings", None)
        stepsize = getattr(settings, "stepsize", None)
        milestones = (
            list(stepsize.milestones)
            if stepsize is not None and getattr(stepsize, "milestones", None)
            else []
        )

        _FESTIM_CTRL.calls.append(
            {
                "cwd": str(Path.cwd()),
                "trap_densities": traps,
                "detrapping_energies": barriers,
                "trap_density": sum(traps),
                "E_p_mean": (sum(barriers) / len(barriers) if barriers else 0.0),
                "num_vertices": num_vertices,
                "peak_flux": peak,
                "atol": getattr(settings, "atol", None),
                "rtol": getattr(settings, "rtol", None),
                "max_iterations": getattr(settings, "max_iterations", None),
                "final_time": getattr(settings, "final_time", None),
                "step_initial": getattr(stepsize, "initial_value", None),
                "milestones": milestones,
            }
        )


def make_fake_festim() -> types.ModuleType:
    mod = types.ModuleType("festim")
    mod.__version__ = "2.0.0"
    mod.Mesh1D = _FakeMesh1D
    mod.Material = _FakeMaterial
    mod.Species = _FakeSpecies
    mod.ImplicitSpecies = _FakeImplicitSpecies
    mod.VolumeSubdomain1D = _FakeVolumeSubdomain1D
    mod.SurfaceSubdomain1D = _FakeSurfaceSubdomain1D
    mod.Reaction = _FakeReaction
    mod.ParticleSource = _FakeParticleSource
    mod.InitialConcentration = _FakeInitialConcentration
    mod.FixedConcentrationBC = _FakeFixedConcentrationBC
    mod.ParticleFluxBC = _FakeParticleFluxBC
    mod.SievertsBC = _FakeSievertsBC
    mod.HenrysBC = _FakeHenrysBC
    mod.SurfaceFlux = _FakeSurfaceFlux
    mod.TotalVolume = _FakeTotalVolume
    mod.Profile1DExport = _FakeProfile1DExport
    mod.Stepsize = _FakeStepsize
    mod.Settings = _FakeSettings
    mod.HydrogenTransportProblem = _FakeHydrogenTransportProblem
    return mod


@pytest.fixture
def fake_festim(monkeypatch):
    fake = make_fake_festim()
    monkeypatch.setitem(sys.modules, "festim", fake)
    return fake


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _mat(id_, name, **overrides):
    base = {"id": id_, "extra": {"D_0": 4.1e-7, "E_D": 0.39}}
    base.update(overrides)
    return MaterialDef.from_dict(base)


def _init_provider(tmp_path, materials, fake_festim=None):
    from processforge.providers.festim import FestimProvider
    from processforge.types import FestimProviderConfig

    provider = FestimProvider()
    cfg = FestimProviderConfig(output_dir=str(tmp_path / "festim_run"))
    flowsheet = SimpleNamespace(materials=materials)
    provider.initialize(cfg, flowsheet)
    return provider


def _unit_config_from_flowsheet(path):
    from processforge.types import UnitConfig

    raw = json.loads(Path(path).read_text())
    unit_name, unit_dict = next(iter(raw["units"].items()))
    return UnitConfig.from_dict(unit_dict)


# ---------------------------------------------------------------------------
# 1. Registration
# ---------------------------------------------------------------------------


class TestFestimRegistration:
    """FESTIM provider must be registered in the global provider registry."""

    def test_festim_registered(self):
        assert "festim" in _PROVIDERS

    def test_festim_class_is_festim_provider(self):
        from processforge.providers.festim import FestimProvider

        assert _PROVIDERS["festim"] is FestimProvider

    def test_festim_subclasses_abstract_provider(self):
        from processforge.providers.festim import FestimProvider

        assert issubclass(FestimProvider, AbstractProvider)

    def test_all_abstract_methods_implemented(self):
        from processforge.providers.festim import FestimProvider

        abstract_methods = set(AbstractProvider.__abstractmethods__)
        missing = abstract_methods - set(dir(FestimProvider))
        assert (
            not missing
        ), f"FestimProvider is missing abstract method implementations: {sorted(missing)}"


# ---------------------------------------------------------------------------
# 2. Material validation
# ---------------------------------------------------------------------------


class TestFestimMaterialValidation:
    """validate_material should enforce D_0/E_D validity."""

    def test_valid_material(self):
        from processforge.providers.festim import FestimProvider
        from processforge.types import UnitConfig

        mat_def = MaterialDef(id=1, extra={"D_0": 1e-7, "E_D": 0.2})
        unit_cfg = UnitConfig(
            type="SolverUnit", material=0, sim_type="hydrogen_transport_tds"
        )
        errors = FestimProvider.validate_material("steel", mat_def, unit_cfg)
        assert errors == []

    def test_build_material_without_solubility_law(self, fake_festim):
        from processforge.providers.festim import FestimBuildHelpers

        mat = FestimBuildHelpers.build_material(
            fake_festim,
            "tungsten",
            MaterialDef(id=1, extra={"D_0": 4.1e-7, "E_D": 0.39}),
        )
        assert mat.D_0 == 4.1e-7
        assert mat.E_D == 0.39
        # No solubility_law key was passed, so FESTIM applies its own NONE default
        # (the fake defaults to "none" and rejects None).
        assert mat.solubility_law == "none"

    def test_build_material_passes_solubility_law(self, fake_festim):
        from processforge.providers.festim import FestimBuildHelpers

        mat = FestimBuildHelpers.build_material(
            fake_festim,
            "tungsten",
            MaterialDef(
                id=1, extra={"D_0": 4.1e-7, "E_D": 0.39, "solubility_law": "sievert"}
            ),
        )
        assert mat.solubility_law == "sievert"

    def test_build_material_warns_on_missing_optional_fields(self, fake_festim):
        from processforge.providers.festim import FestimBuildHelpers

        captured = []
        hid = logger.add(lambda m: captured.append(m), level="WARNING")
        try:
            mat = FestimBuildHelpers.build_material(
                fake_festim,
                "tungsten",
                MaterialDef(id=1, extra={"D_0": 4.1e-7, "E_D": 0.39}),
            )
        finally:
            logger.remove(hid)

        # Defaults applied for every missing optional field.
        assert mat.solubility_law == "none"
        assert mat.K_S_0 is None
        assert mat.E_K_S is None
        assert mat.thermal_conductivity is None
        assert mat.density is None
        assert mat.heat_capacity is None

        # A WARNING was emitted for each missing optional field.
        for field in (
            "solubility_law",
            "K_S_0",
            "E_K_S",
            "thermal_conductivity",
            "density",
            "heat_capacity",
        ):
            assert any(
                f"extra.{field}" in m and "defaulting to" in m for m in captured
            ), f"expected warning for missing {field}; got: {captured}"

    def test_missing_D_0(self):
        from processforge.providers.festim import FestimProvider
        from processforge.types import UnitConfig

        mat_def = MaterialDef(id=1, extra={"E_D": 0.2})
        unit_cfg = UnitConfig(
            type="SolverUnit", material=0, sim_type="hydrogen_transport_tds"
        )
        errors = FestimProvider.validate_material("steel", mat_def, unit_cfg)
        assert len(errors) == 1
        assert "D_0" in errors[0]

    def test_missing_E_D(self):
        from processforge.providers.festim import FestimProvider
        from processforge.types import UnitConfig

        mat_def = MaterialDef(id=1, extra={"D_0": 1e-7})
        unit_cfg = UnitConfig(
            type="SolverUnit", material=0, sim_type="hydrogen_transport_tds"
        )
        errors = FestimProvider.validate_material("steel", mat_def, unit_cfg)
        assert len(errors) == 1
        assert "E_D" in errors[0]

    def test_missing_both(self):
        from processforge.providers.festim import FestimProvider
        from processforge.types import UnitConfig

        mat_def = MaterialDef(id=1, extra={})
        unit_cfg = UnitConfig(
            type="SolverUnit", material=0, sim_type="hydrogen_transport_tds"
        )
        errors = FestimProvider.validate_material("steel", mat_def, unit_cfg)
        assert len(errors) == 2

    def test_missing_extra_entirely(self):
        from processforge.providers.festim import FestimProvider
        from processforge.types import UnitConfig

        mat_def = MaterialDef(id=1)
        unit_cfg = UnitConfig(
            type="SolverUnit", material=0, sim_type="hydrogen_transport_tds"
        )
        errors = FestimProvider.validate_material("steel", mat_def, unit_cfg)
        assert len(errors) == 2

    def test_non_positive_D_0(self):
        from processforge.providers.festim import FestimProvider
        from processforge.types import UnitConfig

        mat_def = MaterialDef(id=1, extra={"D_0": 0, "E_D": 0.2})
        unit_cfg = UnitConfig(
            type="SolverUnit", material=0, sim_type="hydrogen_transport_tds"
        )
        errors = FestimProvider.validate_material("steel", mat_def, unit_cfg)
        assert len(errors) == 1
        assert "positive" in errors[0]

    def test_negative_E_D(self):
        from processforge.providers.festim import FestimProvider
        from processforge.types import UnitConfig

        mat_def = MaterialDef(id=1, extra={"D_0": 1e-7, "E_D": -1})
        unit_cfg = UnitConfig(
            type="SolverUnit", material=0, sim_type="hydrogen_transport_tds"
        )
        errors = FestimProvider.validate_material("steel", mat_def, unit_cfg)
        assert len(errors) == 1
        assert "non-negative" in errors[0]

    def test_unpaired_solubility_constants(self):
        from processforge.providers.festim import FestimProvider
        from processforge.types import UnitConfig

        mat_def = MaterialDef(id=1, extra={"D_0": 1e-7, "E_D": 0.2, "K_S_0": 1e-5})
        unit_cfg = UnitConfig(
            type="SolverUnit", material=0, sim_type="hydrogen_transport_tds"
        )
        errors = FestimProvider.validate_material("steel", mat_def, unit_cfg)
        assert len(errors) == 1
        assert "together" in errors[0]


# ---------------------------------------------------------------------------
# 3. ProviderConfig
# ---------------------------------------------------------------------------


class TestFestimProviderConfig:
    """FestimProviderConfig should parse from dict correctly."""

    def test_default_config(self):
        from processforge.types import FestimProviderConfig

        cfg = FestimProviderConfig()
        assert cfg.type == "festim"
        assert cfg.url is None
        assert cfg.output_dir == "outputs/festim"

    def test_from_dict_defaults(self):
        from processforge.types import FestimProviderConfig

        cfg = FestimProviderConfig.from_dict({"type": "festim"})
        assert cfg.url is None
        assert cfg.output_dir == "outputs/festim"

    def test_from_dict_with_url(self):
        from processforge.types import FestimProviderConfig

        cfg = FestimProviderConfig.from_dict(
            {
                "type": "festim",
                "url": "http://localhost:9002",
            }
        )
        assert cfg.url == "http://localhost:9002"

    def test_from_dict_custom_output_dir(self):
        from processforge.types import FestimProviderConfig

        cfg = FestimProviderConfig.from_dict(
            {
                "type": "festim",
                "output_dir": "/tmp/festim",
            }
        )
        assert cfg.output_dir == "/tmp/festim"

    def test_in_registry(self):
        from processforge.types import _PROVIDER_CONFIG_REGISTRY

        assert "festim" in _PROVIDER_CONFIG_REGISTRY

    def test_in_union(self):
        from processforge.types import FestimProviderConfig, provider_config_from_dict

        cfg = provider_config_from_dict({"type": "festim"})
        assert isinstance(cfg, FestimProviderConfig)


# ---------------------------------------------------------------------------
# 4. Catalog metadata
# ---------------------------------------------------------------------------


class TestFestimCatalog:
    """Festim catalog entry must reflect the Docker container architecture."""

    def test_has_docker_image(self):
        from processforge.providers.registry import _PROVIDER_CATALOG

        info = _PROVIDER_CATALOG["festim"]
        assert info.docker_image == "ghcr.io/urjanova/processforge-festim:latest"

    def test_has_default_port(self):
        from processforge.providers.registry import _PROVIDER_CATALOG

        info = _PROVIDER_CATALOG["festim"]
        assert info.default_port == 9002

    def test_is_containerized(self):
        from processforge.providers.registry import is_containerized

        assert is_containerized("festim") is True

    def test_no_optional_dep(self):
        from processforge.providers.registry import _PROVIDER_CATALOG

        info = _PROVIDER_CATALOG["festim"]
        assert info.optional_dep is None


# ---------------------------------------------------------------------------
# 5. Sim-type strategy registry
# ---------------------------------------------------------------------------


class TestFestimSimTypeRegistry:
    """FESTIM sim_type registry must map strings to strategy classes."""

    def test_get_registered_sim_types_callable(self):
        from processforge.providers.festim import get_registered_sim_types

        result = get_registered_sim_types()
        assert isinstance(result, dict)

    def test_tds_strategy_registered(self):
        from processforge.providers.festim import (
            FestimSimStrategy,
            get_registered_sim_types,
        )

        registry = get_registered_sim_types()
        assert "hydrogen_transport_tds" in registry
        assert issubclass(registry["hydrogen_transport_tds"], FestimSimStrategy)

    def test_legacy_hydrogen_transport_removed(self):
        from processforge.providers.festim import get_registered_sim_types

        assert "hydrogen_transport" not in get_registered_sim_types()

    def test_register_new_sim_type(self):
        from processforge.providers._sim_strategy import _SIM_TYPE_REGISTRIES
        from processforge.providers.festim import (
            FestimSimStrategy,
            get_registered_sim_types,
            register_festim_sim_type,
        )

        class _MockStrategy(FestimSimStrategy):
            def build(self, festim, festim_model, materials_map, helpers):
                return {}

        register_festim_sim_type("custom_thing", _MockStrategy)
        try:
            registry = get_registered_sim_types()
            assert "custom_thing" in registry
            assert registry["custom_thing"] is _MockStrategy
        finally:
            del _SIM_TYPE_REGISTRIES["festim"]["custom_thing"]

    def test_returns_copy(self):
        from processforge.providers.festim import get_registered_sim_types

        r1 = get_registered_sim_types()
        r2 = get_registered_sim_types()
        assert r1 == r2
        assert r1 is not r2

    def test_unknown_sim_type_raises(self):
        from processforge.providers.festim import FestimProvider
        from processforge.types import UnitConfig

        provider = FestimProvider()
        provider._initialized = True
        unit_cfg = UnitConfig(type="SolverUnit", sim_type="nonexistent_type")
        with pytest.raises(ValueError, match="unknown sim_type"):
            provider.run_simulation(unit_cfg, {})


# ---------------------------------------------------------------------------
# 6. Strategy build (via fake_festim)
# ---------------------------------------------------------------------------


class TestTDSTrappingStrategy:
    """The built-in TDS strategy builds a full HydrogenTransportProblem."""

    def _build(self, fake_festim):
        from processforge.providers.festim import FestimBuildHelpers
        from processforge.providers.festim.strategies import _TDSTrappingStrategy
        from processforge.schemas.festim.festim_model import FestimModel

        sc = _unit_config_from_flowsheet(
            "flowsheets/festim/tds_tungsten.json"
        ).solver_config
        model = FestimModel.model_validate(sc)
        materials_map = {
            "tungsten": fake_festim.Material(D_0=4.1e-7, E_D=0.39, name="tungsten")
        }
        helpers = FestimBuildHelpers()
        return _TDSTrappingStrategy().build(fake_festim, model, materials_map, helpers)

    def test_builds_mesh_from_linspace_segments(self, fake_festim):
        kwargs = self._build(fake_festim)
        mesh = kwargs["mesh"]
        assert isinstance(mesh, _FakeMesh1D)
        assert mesh.vertices.shape == (700,)
        assert mesh.vertices[0] == pytest.approx(0.0)
        assert mesh.vertices[-1] == pytest.approx(20e-6)

    def test_builds_species_and_implicit(self, fake_festim):
        kwargs = self._build(fake_festim)
        species = kwargs["species"]
        assert [s.name for s in species] == ["H", "trapped_H1", "trapped_H2"]
        assert species[0].mobile is True
        assert species[1].mobile is False

    def test_builds_subdomains(self, fake_festim):
        kwargs = self._build(fake_festim)
        subdomains = kwargs["subdomains"]
        volumes = [s for s in subdomains if isinstance(s, _FakeVolumeSubdomain1D)]
        surfaces = [s for s in subdomains if isinstance(s, _FakeSurfaceSubdomain1D)]
        assert [v.id for v in volumes] == [1]
        assert volumes[0].material.name == "tungsten"
        assert [s.id for s in surfaces] == [1, 2]

    def test_builds_reactions_with_implicit_reactants(self, fake_festim):
        kwargs = self._build(fake_festim)
        reactions = kwargs["reactions"]
        assert len(reactions) == 2
        r1 = reactions[0]
        assert r1.k_0 == pytest.approx(53983071.22305305)
        assert r1.E_k == 0.39
        assert r1.p_0 == 1e13
        assert r1.E_p == 0.87
        assert any(isinstance(s, _FakeImplicitSpecies) for s in r1.reactant)

    def test_builds_gaussian_source(self, fake_festim):
        kwargs = self._build(fake_festim)
        sources = kwargs["sources"]
        assert len(sources) == 1
        assert callable(sources[0].value)
        assert sources[0].species.name == "H"

    def test_builds_boundary_conditions(self, fake_festim):
        kwargs = self._build(fake_festim)
        bcs = kwargs["boundary_conditions"]
        assert len(bcs) == 2
        assert all(isinstance(b, _FakeFixedConcentrationBC) for b in bcs)
        assert bcs[0].value == 0

    def test_builds_temperature_ramp(self, fake_festim):
        kwargs = self._build(fake_festim)
        temp = kwargs["temperature"]
        assert callable(temp)
        assert temp(0) == 300
        assert temp(449) == 300
        assert temp(451) == pytest.approx(308)
        assert temp(500) == pytest.approx(700)

    def test_builds_exports(self, fake_festim):
        kwargs = self._build(fake_festim)
        exports = kwargs["exports"]
        assert len(exports) == 8
        flux = [e for e in exports if isinstance(e, _FakeSurfaceFlux)]
        totals = [e for e in exports if isinstance(e, _FakeTotalVolume)]
        profiles = [e for e in exports if isinstance(e, _FakeProfile1DExport)]
        assert len(flux) == 2
        assert len(totals) == 3
        assert len(profiles) == 3
        assert flux[0].filename == "flux_left.csv"

    def test_builds_settings_with_adaptive_stepsize(self, fake_festim):
        kwargs = self._build(fake_festim)
        settings = kwargs["settings"]
        assert isinstance(settings, _FakeSettings)
        assert settings.atol == 1e-10
        assert settings.final_time == 500
        assert isinstance(settings.stepsize, _FakeStepsize)
        assert settings.stepsize.initial_value == 0.5
        assert settings.stepsize.milestones == [400, 450, 500]
        # after_t max_stepsize becomes a callable
        assert callable(settings.stepsize.max_stepsize)
        assert settings.stepsize.max_stepsize(100) is None
        assert settings.stepsize.max_stepsize(451) == 0.5

    def test_missing_material_raises(self, fake_festim):
        from processforge.providers.festim import FestimBuildHelpers
        from processforge.providers.festim.strategies import _TDSTrappingStrategy
        from processforge.schemas.festim.festim_model import FestimModel

        sc = _unit_config_from_flowsheet(
            "flowsheets/festim/tds_tungsten.json"
        ).solver_config
        model = FestimModel.model_validate(sc)
        helpers = FestimBuildHelpers()
        with pytest.raises(ValueError, match="not defined in the flowsheet materials"):
            _TDSTrappingStrategy().build(fake_festim, model, {}, helpers)


# ---------------------------------------------------------------------------
# 7. run_simulation behaviour
# ---------------------------------------------------------------------------


class TestFestimRunSimulation:
    """run_simulation runs the problem in-process and extracts results."""

    def test_runs_tds_flowsheet(self, tmp_path, fake_festim):
        provider = _init_provider(
            tmp_path,
            {"tungsten": _mat(1, "tungsten")},
            fake_festim=fake_festim,
        )
        unit_cfg = _unit_config_from_flowsheet("flowsheets/festim/tds_tungsten.json")

        result = provider.run_simulation(unit_cfg, {})

        assert result.status == "completed"
        assert result.sim_type == "hydrogen_transport_tds"
        # Scalars are surfaced as OutputFields of kind "scalar".
        scalars = {f.name: f.quantity.value[0] for f in result.fields if f.kind == "scalar"}
        assert "H flux surface 1" in scalars
        assert scalars["H flux surface 1"] == pytest.approx(12.34)
        assert "Total trapped_H1 volume 1" in scalars
        # run_dir is exposed as a top-level attribute and via diagnostics.
        assert result.run_dir == str((tmp_path / "festim_run").resolve())
        assert result.diagnostics["run_dir"] == str((tmp_path / "festim_run").resolve())
        # Time-series are surfaced as timeseries OutputFields keyed by base name.
        series_names = {f.name for f in result.fields if f.kind == "timeseries"}
        assert "H flux surface 1_mean_total" in series_names

    def test_exports_written_into_run_dir(self, tmp_path, fake_festim):
        provider = _init_provider(
            tmp_path,
            {"tungsten": _mat(1, "tungsten")},
            fake_festim=fake_festim,
        )
        unit_cfg = _unit_config_from_flowsheet("flowsheets/festim/tds_tungsten.json")

        provider.run_simulation(unit_cfg, {})

        assert (tmp_path / "festim_run").is_dir()
        assert (tmp_path / "festim_run" / "flux_left.csv").is_dir() is False

    def test_failure_returns_failed_status(self, tmp_path, fake_festim, monkeypatch):
        provider = _init_provider(
            tmp_path,
            {"tungsten": _mat(1, "tungsten")},
            fake_festim=fake_festim,
        )
        unit_cfg = _unit_config_from_flowsheet("flowsheets/festim/tds_tungsten.json")

        def boom(self):
            raise RuntimeError("SNES diverged")

        monkeypatch.setattr(_FakeHydrogenTransportProblem, "run", boom)

        result = provider.run_simulation(unit_cfg, {})
        assert result.status == "failed"
        assert "SNES diverged" in result.diagnostics["error"]
        assert result.diagnostics["run_dir"] == str((tmp_path / "festim_run").resolve())
        # Failure is classified and attributed to the provider, not the flowsheet.
        assert result.error is not None
        assert result.error.source == "provider"
        assert result.diagnostics["error_source"] == "provider"
        assert result.error.detail

    def test_run_before_init_raises(self, fake_festim):
        from processforge.providers.festim import FestimProvider
        from processforge.types import UnitConfig

        provider = FestimProvider()
        unit_cfg = UnitConfig(type="SolverUnit", sim_type="hydrogen_transport_tds")
        with pytest.raises(RuntimeError, match="not been initialized"):
            provider.run_simulation(unit_cfg, {})

    def test_teardown_resets_state(self):
        from processforge.providers.festim import FestimProvider

        provider = FestimProvider()
        provider._initialized = True
        provider.teardown()
        assert provider._initialized is False

    def test_compute_unit_returns_none(self):
        from processforge.providers.festim import FestimProvider

        provider = FestimProvider()
        assert provider.compute_unit("SolverUnit", {}, {}) is None

    def test_get_thermo_properties_raises(self):
        from processforge.providers.festim import FestimProvider

        provider = FestimProvider()
        with pytest.raises(NotImplementedError):
            provider.get_thermo_properties({})


# ---------------------------------------------------------------------------
# 7b. Effective-settings summarizer (explicit run metadata)
# ---------------------------------------------------------------------------


class TestFestimEffectiveSettingsSummary:
    """summarize_effective_settings produces an explicit, JSON-ready summary."""

    def _model_from_flowsheet(self, path="flowsheets/festim/tds_tungsten.json"):
        from processforge.schemas.festim.festim_model import FestimModel

        sc = _unit_config_from_flowsheet(path).solver_config
        return FestimModel.model_validate(sc)

    def test_summary_shape(self, fake_festim):
        from processforge.providers.festim.metadata import (
            summarize_effective_settings,
        )

        summary = summarize_effective_settings(self._model_from_flowsheet())
        assert set(summary) == {"mesh", "time_stepping", "solver"}
        assert set(summary["solver"]) == {
            "atol", "rtol", "max_iterations", "element_degree",
            "convergence_criterion",
        }
        assert set(summary["time_stepping"]) == {"transient", "final_time", "stepsize"}

    def test_mesh_summary_from_segments(self, fake_festim):
        from processforge.providers.festim.metadata import (
            summarize_effective_settings,
        )

        summary = summarize_effective_settings(self._model_from_flowsheet())
        mesh = summary["mesh"]
        # 200 + 300 + 200 concatenated vertices (matching the built mesh).
        assert mesh["num_vertices"] == 700
        assert mesh["bounds"] == [0.0, pytest.approx(20e-6)]
        assert mesh["min_spacing"] > 0
        assert mesh["max_spacing"] >= mesh["min_spacing"]
        assert mesh["segments"] == [
            {"start": 0.0, "stop": pytest.approx(3e-8), "num": 200},
            {"start": pytest.approx(3e-8), "stop": pytest.approx(3e-6), "num": 300},
            {"start": pytest.approx(3e-6), "stop": pytest.approx(20e-6), "num": 200},
        ]

    def test_mesh_summary_from_explicit_vertices(self, fake_festim):
        from processforge.providers.festim.metadata import (
            summarize_effective_settings,
        )
        from processforge.schemas.festim.festim_model import (
            FestimModel,
            MeshConfig,
        )

        model = self._model_from_flowsheet()
        # Rebuild with explicit vertices instead of segments.
        vertices = [0.0, 1.0, 2.0, 4.0]
        patched = model.model_copy(
            update={"mesh": MeshConfig(vertices=vertices)}
        )
        summary = summarize_effective_settings(patched)
        mesh = summary["mesh"]
        assert mesh["num_vertices"] == 4
        assert mesh["bounds"] == [0.0, 4.0]
        assert mesh["min_spacing"] == pytest.approx(1.0)
        assert mesh["max_spacing"] == pytest.approx(2.0)
        assert "segments" not in mesh

    def test_mesh_summary_from_vertex_blocks(self, fake_festim):
        from processforge.providers.festim.metadata import (
            summarize_effective_settings,
        )
        from processforge.schemas.festim.festim_model import (
            FestimModel,
            MeshConfig,
        )

        model = self._model_from_flowsheet()
        patched = model.model_copy(
            update={"mesh": MeshConfig(vertices=[[0.0, 1.0], [5.0, 6.0]])}
        )
        mesh = summarize_effective_settings(patched)["mesh"]
        # Two disconnected blocks — 4 raw vertices, 4 unique.
        assert mesh["num_vertices"] == 4
        assert mesh["bounds"] == [0.0, 6.0]
        assert mesh["min_spacing"] == pytest.approx(1.0)

    def test_time_stepping_transient_with_after_t_max_stepsize(self, fake_festim):
        from processforge.providers.festim.metadata import (
            summarize_effective_settings,
        )

        ts = summarize_effective_settings(self._model_from_flowsheet())[
            "time_stepping"
        ]
        assert ts["transient"] is True
        assert ts["final_time"] == pytest.approx(500)
        step = ts["stepsize"]
        assert step["initial_value"] == pytest.approx(0.5)
        assert step["growth_factor"] == pytest.approx(1.1)
        assert step["cutback_factor"] == pytest.approx(0.9)
        assert step["target_nb_iterations"] == 4
        # The after_t profile is summarized structurally, not dropped.
        assert step["max_stepsize"] == {
            "type": "after_t", "after_t": pytest.approx(450), "value": pytest.approx(0.5),
        }
        assert step["milestones"] == [400, 450, 500]

    def test_time_stepping_steady_state_has_empty_stepsize(self, fake_festim):
        from processforge.providers.festim.metadata import (
            summarize_effective_settings,
        )

        model = self._model_from_flowsheet()
        patched = model.model_copy(
            update={"transient": False, "final_time": None, "stepsize": None}
        )
        ts = summarize_effective_settings(patched)["time_stepping"]
        assert ts["transient"] is False
        assert ts["final_time"] is None
        assert ts["stepsize"] == {}

    def test_solver_tolerances_reflect_overrides(self, fake_festim):
        """The summary is derived from the *effective* (post-override) model."""
        from processforge.providers.festim.metadata import (
            summarize_effective_settings,
        )

        model = self._model_from_flowsheet()
        summary_atol = summarize_effective_settings(model)["solver"]["atol"]
        assert summary_atol == pytest.approx(1e-10)

        # Simulate a festim_overrides merge (atol 1e-8, 50 iterations).
        patched = model.model_copy(
            update={"atol": 1e-8, "max_iterations": 50}
        )
        solver = summarize_effective_settings(patched)["solver"]
        assert solver["atol"] == pytest.approx(1e-8)
        assert solver["rtol"] == pytest.approx(1e-10)
        assert solver["max_iterations"] == 50

    def test_summary_is_json_serializable(self, fake_festim):
        import json

        from processforge.providers.festim.metadata import (
            summarize_effective_settings,
        )

        payload = json.dumps(
            summarize_effective_settings(self._model_from_flowsheet())
        )
        assert json.loads(payload)["solver"]["atol"] == 1e-10


# ---------------------------------------------------------------------------
# 7c. Explicit FESTIM run metadata on EngineOutput
# ---------------------------------------------------------------------------


class TestFestimRunMetadata:
    """run_simulation records pinned/resolved versions + effective settings."""

    def test_provenance_and_diagnostics_recorded(self, tmp_path, fake_festim):
        provider = _init_provider(
            tmp_path,
            {"tungsten": _mat(1, "tungsten")},
            fake_festim=fake_festim,
        )
        unit_cfg = _unit_config_from_flowsheet("flowsheets/festim/tds_tungsten.json")

        result = provider.run_simulation(unit_cfg, {})
        assert result.status == "completed"

        # Provenance carries the resolved version + the explicit settings.
        assert result.provenance.provider_version == "2.0.0"
        assert result.provenance.solver_settings["solver"]["atol"] == pytest.approx(1e-10)
        assert result.provenance.solver_settings["mesh"]["num_vertices"] == 700

        # Diagnostics carry the full explicit metadata block.
        meta = result.diagnostics["festim"]
        assert meta["pinned_version"] is None  # no unit-level pin declared
        assert meta["resolved_version"] == "2.0.0"
        assert meta["effective_settings"] == result.provenance.solver_settings

    def test_satisfied_unit_pin_recorded(self, tmp_path, fake_festim):
        from processforge.types import UnitConfig

        provider = _init_provider(
            tmp_path,
            {"tungsten": _mat(1, "tungsten")},
            fake_festim=fake_festim,
        )
        unit_cfg = _unit_config_from_flowsheet("flowsheets/festim/tds_tungsten.json")
        unit_cfg = unit_cfg.model_copy(update={"engine_version": ">=2.0"})

        result = provider.run_simulation(unit_cfg, {})
        assert result.diagnostics["festim"]["pinned_version"] == ">=2.0"
        assert result.diagnostics["festim"]["resolved_version"] == "2.0.0"

    def test_unsatisfied_unit_pin_fails_before_run(self, tmp_path, fake_festim, monkeypatch):
        from processforge.engine_config import EngineConfigError

        provider = _init_provider(
            tmp_path,
            {"tungsten": _mat(1, "tungsten")},
            fake_festim=fake_festim,
        )
        unit_cfg = _unit_config_from_flowsheet("flowsheets/festim/tds_tungsten.json")
        unit_cfg = unit_cfg.model_copy(update={"engine_version": ">=3.0"})

        ran = {"called": False}

        def _boom(self):
            ran["called"] = True

        monkeypatch.setattr(_FakeHydrogenTransportProblem, "run", _boom)

        with pytest.raises(
            EngineConfigError, match="version pin '>=3.0' is not satisfied"
        ):
            provider.run_simulation(unit_cfg, {})
        assert ran["called"] is False

    def test_failure_output_still_records_metadata(
        self, tmp_path, fake_festim, monkeypatch
    ):
        provider = _init_provider(
            tmp_path,
            {"tungsten": _mat(1, "tungsten")},
            fake_festim=fake_festim,
        )
        unit_cfg = _unit_config_from_flowsheet("flowsheets/festim/tds_tungsten.json")

        def boom(self):
            raise RuntimeError("SNES diverged")

        monkeypatch.setattr(
            _FakeHydrogenTransportProblem, "run", boom
        )

        result = provider.run_simulation(unit_cfg, {})
        assert result.status == "failed"
        meta = result.diagnostics["festim"]
        assert meta["resolved_version"] == "2.0.0"
        assert meta["effective_settings"]["solver"]["atol"] == pytest.approx(1e-10)
        assert result.provenance.provider_version == "2.0.0"


# ---------------------------------------------------------------------------
# End-to-end: FESTIM TDS parameter sweep with isolated run metadata
# ---------------------------------------------------------------------------


def test_tds_parameter_sweep_isolates_run_metadata(
    tmp_path, monkeypatch, fake_festim
):
    """FESTIM TDS parameter sweep in memory with isolated run metadata.

    Varies intent fields (atol, rtol, max_iterations) alongside inline
    ``festim_overrides`` values and version gates. Each sweep point runs
    end-to-end with a distinct output directory.  Asserts per-point
    correctness and cross-point isolation.
    """
    from processforge import engine_config as ec
    from processforge.providers import manager as provider_manager
    from processforge.providers import registry
    from processforge.runner import run_flowsheet

    # Stub FESTIM as a locally-installed engine with a known version.
    monkeypatch.setattr(registry, "is_containerized", lambda _t: False)
    monkeypatch.setattr(provider_manager, "is_containerized", lambda _t: False)
    monkeypatch.setattr(
        "processforge.runner.is_containerized", lambda _t: False
    )
    monkeypatch.setattr(
        ec,
        "resolve_engine_version",
        lambda engine: "2.0.0" if engine == "festim" else None,
    )

    flowsheet = (
        Path(__file__).resolve().parents[1]
        / "flowsheets"
        / "festim"
        / "tds_tungsten.json"
    )
    with open(flowsheet, "r", encoding="utf-8") as f:
        base = json.load(f)

    sweep_points = [
        {
            "name": "baseline",
            "setup": lambda unit: None,
            "expect": {
                "atol": 1e-10,
                "rtol": 1e-10,
                "max_iterations": 30,
                "overrides_applied": 0,
            },
        },
        {
            "name": "intent+override",
            "setup": lambda unit: (
                unit["solver_config"].__setitem__("atol", 1e-9),
                unit["solver_config"].__setitem__("max_iterations", 50),
                unit.__setitem__(
                    "festim_overrides",
                    [
                        {
                            "values": {"atol": 1e-8},
                            "versions": [">=2.0"],
                        }
                    ],
                ),
            )[0]
            if True
            else None,
            "expect": {
                "atol": 1e-8,
                "rtol": 1e-10,
                "max_iterations": 50,
                "overrides_applied": 1,
                "override_values": {"atol": 1e-8},
            },
        },
        {
            "name": "version-gated-skip",
            "setup": lambda unit: (
                unit["solver_config"].__setitem__("rtol", 1e-9),
                unit.__setitem__(
                    "festim_overrides",
                    [
                        {
                            "values": {"rtol": 1e-8},
                            "versions": [">=3.0"],
                        }
                    ],
                ),
            ),
            "expect": {
                "atol": 1e-10,
                "rtol": 1e-9,
                "max_iterations": 30,
                "overrides_applied": 0,
            },
        },
        {
            "name": "cross-field-override",
            "setup": lambda unit: (
                unit["solver_config"].__setitem__("atol", 1e-11),
                unit.__setitem__(
                    "festim_overrides",
                    [
                        {
                            "values": {"max_iterations": 100},
                            "versions": [">=2.0"],
                        }
                    ],
                ),
            )[0]
            if True
            else None,
            "expect": {
                "atol": 1e-11,
                "rtol": 1e-10,
                "max_iterations": 100,
                "overrides_applied": 1,
                "override_values": {"max_iterations": 100},
            },
        },
    ]

    point_results = []
    for i, point in enumerate(sweep_points):
        sweep_dir = tmp_path / f"sweep_{i}"
        monkeypatch.setenv("PROCESSFORGE_OUTPUT_DIR", str(sweep_dir))

        config = copy.deepcopy(base)
        config["providers"]["coolprop"] = {"type": "coolprop"}
        config["providers"]["festim"]["engine_version"] = "2.0"

        unit = config["units"]["tds_solver"]
        point["setup"](unit)

        result = run_flowsheet(config, no_plot=True)
        assert result.status == "converged", (
            f"sweep point {point['name']} failed to converge"
        )

        manifest = json.loads(Path(result.manifest_path).read_text())
        point_results.append((result, manifest))

        prov = manifest["provenance"]
        eff_unit = prov["effective_config"]["units"]["tds_solver"]

        assert (
            eff_unit["solver_config"]["atol"] == point["expect"]["atol"]
        )
        assert (
            eff_unit["solver_config"]["rtol"] == point["expect"]["rtol"]
        )
        assert (
            eff_unit["solver_config"]["max_iterations"]
            == point["expect"]["max_iterations"]
        )
        # Override block stripped after merge.
        assert "festim_overrides" not in eff_unit

        # Pin + resolved version.
        festim_ver = prov["engine_versions"]["providers"]["festim"]
        assert festim_ver["pinned_version"] == "2.0"
        assert festim_ver["resolved_version"] == "2.0.0"

        # Override audit trail.
        applied = prov["applied_overrides"]
        assert len(applied) == point["expect"]["overrides_applied"]
        if point["expect"]["overrides_applied"] > 0:
            assert applied[0]["source"] == "festim_overrides"
            assert (
                applied[0]["values"] == point["expect"]["override_values"]
            )

        # Explicit effective-settings metadata: pinned/resolved versions and
        # the resolved mesh/time-stepping/solver settings for the unit.
        assert prov["effective_settings"]["tds_solver"]["solver"]["atol"] == (
            point["expect"]["atol"]
        )
        assert prov["effective_settings"]["tds_solver"]["solver"]["rtol"] == (
            point["expect"]["rtol"]
        )
        assert (
            prov["effective_settings"]["tds_solver"]["solver"]["max_iterations"]
            == point["expect"]["max_iterations"]
        )
        eff_settings = prov["effective_settings"]["tds_solver"]
        assert eff_settings["mesh"]["num_vertices"] == 700
        assert eff_settings["time_stepping"]["final_time"] == pytest.approx(500)
        assert eff_settings["time_stepping"]["stepsize"]["milestones"] == [400, 450, 500]
        unit_output = manifest["units"]["tds_solver"]
        assert unit_output["diagnostics"]["festim"]["resolved_version"] == "2.0.0"
        assert unit_output["provenance"]["provider_version"] == "2.0.0"

    # ------------------------------------------------------------------
    # Cross-point isolation assertions
    # ------------------------------------------------------------------
    run_ids = [r[0].run_id for r in point_results]
    assert len(set(run_ids)) == len(run_ids), "run_ids leaked across points"

    hashes = [r[0].flowsheet_hash for r in point_results]
    assert len(set(hashes)) == len(hashes), (
        "flowsheet_hash leaked across points"
    )

    # Point 0 still carries its baseline values.
    p0_eff = point_results[0][1]["provenance"]["effective_config"]["units"][
        "tds_solver"
    ]
    assert p0_eff["solver_config"]["atol"] == 1e-10
    assert p0_eff["solver_config"]["rtol"] == 1e-10
    assert p0_eff["solver_config"]["max_iterations"] == 30


# ---------------------------------------------------------------------------
# Surrogate TDS observable: monotonicity sanity check (unit-level)
# ---------------------------------------------------------------------------


def test_surrogate_tds_monotonicity(fake_festim, tmp_path):
    """The surrogate formula is monotonic in the directions the sweep asserts.

    Guards against the end-to-end sensitivity assertions being tautological:
    trap density ↑ ⇒ peak ↑, detrapping energy ↑ ⇒ peak ↓, finer mesh ⇒ peak ↑,
    and a solver-only change leaves the physical peak unchanged.
    """
    from processforge.types import UnitConfig

    flowsheet = (
        Path(__file__).resolve().parents[1]
        / "flowsheets"
        / "festim"
        / "tds_tungsten.json"
    )
    base = json.loads(flowsheet.read_text())
    base_solver_config = copy.deepcopy(
        base["units"]["tds_solver"]["solver_config"]
    )

    provider = _init_provider(
        tmp_path, {"tungsten": _mat(1, "tungsten")}, fake_festim=fake_festim
    )

    def _run(solver_config: dict) -> dict:
        _FESTIM_CTRL.reset(sensitivity=True)
        uc = UnitConfig(
            type="SolverUnit",
            provider="festim",
            sim_type="hydrogen_transport_tds",
            solver_config=solver_config,
        )
        provider.run_simulation(uc, {})
        captured = _FESTIM_CTRL.last()
        assert captured is not None, "fake backend was not invoked"
        return captured

    baseline = _run(copy.deepcopy(base_solver_config))
    assert baseline["peak_flux"] is not None

    # Trap density ↑ → peak ↑ (monotonic).
    dense_cfg = copy.deepcopy(base_solver_config)
    dense_cfg["implicit_species"][0]["n"] *= 2.0
    dense = _run(dense_cfg)
    assert dense["trap_densities"][0] > baseline["trap_densities"][0]
    assert dense["peak_flux"] > baseline["peak_flux"]

    # Detrapping energy ↑ → peak ↓ (anti-monotonic).
    high_ep_cfg = copy.deepcopy(base_solver_config)
    high_ep_cfg["reactions"][0]["E_p"] = 1.2
    high_ep = _run(high_ep_cfg)
    assert high_ep["detrapping_energies"][0] > baseline["detrapping_energies"][0]
    assert high_ep["peak_flux"] < baseline["peak_flux"]

    # Finer mesh → peak moves toward the fine-mesh limit (increases).
    fine_cfg = copy.deepcopy(base_solver_config)
    for segment in fine_cfg["mesh"]["segments"]:
        segment["num"] *= 2
    fine = _run(fine_cfg)
    assert fine["num_vertices"] > baseline["num_vertices"]
    assert fine["peak_flux"] > baseline["peak_flux"]

    # Solver-only change → identical physics, different numerical settings.
    solver_cfg = copy.deepcopy(base_solver_config)
    solver_cfg["atol"] = 1e-12
    solver_cfg["max_iterations"] = 100
    solver_only = _run(solver_cfg)
    assert solver_only["peak_flux"] == pytest.approx(baseline["peak_flux"])
    assert solver_only["atol"] != baseline["atol"]
    assert solver_only["max_iterations"] != baseline["max_iterations"]

    logger.info(
        "surrogate TDS monotonicity: "
        f"baseline={baseline['peak_flux']:.6f} "
        f"dense={dense['peak_flux']:.6f} "
        f"high_Ep={high_ep['peak_flux']:.6f} "
        f"fine_mesh={fine['peak_flux']:.6f} "
        f"solver_only={solver_only['peak_flux']:.6f}"
    )
    _FESTIM_CTRL.reset(sensitivity=False)


# ---------------------------------------------------------------------------
# End-to-end: tungsten TDS sweep over experiment intent + festim_overrides
# ---------------------------------------------------------------------------


def test_tds_parameter_sweep_intent_and_overrides_sensitivity(
    tmp_path, monkeypatch, fake_festim
):
    """Tungsten TDS sweep exercising intent / ``festim_overrides`` separation.

    Mutates the shipped ``flowsheets/festim/tds_tungsten.json`` *in memory*
    across sweep points (no new flowsheet files are written), varying:

    * **experiment intent** — trap density (``implicit_species[0].n``) and
      detrapping energy (``reactions[0].E_p``);
    * **``festim_overrides``** — mesh resolution, time-step controls and
      solver tolerances, plus a version-gated block that must be skipped.

    Each point proves, end-to-end:

    * the *built* FESTIM model carried the effective values (``_FESTIM_CTRL``);
    * the surrogate TDS observable responds to intent and mesh but not to
      solver-only overrides;
    * the manifest records isolated metadata: pinned/resolved FESTIM versions
      and explicit effective mesh/solver/time-stepping settings.
    """
    from processforge import engine_config as ec
    from processforge.providers import manager as provider_manager
    from processforge.providers import registry
    from processforge.runner import run_flowsheet

    # Stub FESTIM as a locally-installed engine with a known version.
    monkeypatch.setattr(registry, "is_containerized", lambda _t: False)
    monkeypatch.setattr(provider_manager, "is_containerized", lambda _t: False)
    monkeypatch.setattr(
        "processforge.runner.is_containerized", lambda _t: False
    )
    monkeypatch.setattr(
        ec,
        "resolve_engine_version",
        lambda engine: "2.0.0" if engine == "festim" else None,
    )

    flowsheet_base = (
        Path(__file__).resolve().parents[1]
        / "flowsheets"
        / "festim"
        / "tds_tungsten.json"
    )
    base = json.loads(flowsheet_base.read_text())
    baseline_solver_config = copy.deepcopy(
        base["units"]["tds_solver"]["solver_config"]
    )
    n_trap1 = baseline_solver_config["implicit_species"][0]["n"]
    ep1 = baseline_solver_config["reactions"][0]["E_p"]

    # Snapshot the shipped flowsheet JSON inventory — proves the sweep mutates
    # configs only in memory and never writes per-point flowsheet files.
    flowsheets_root = Path(__file__).resolve().parents[1] / "flowsheets"
    before_flowsheet_files = {
        str(p.relative_to(flowsheets_root))
        for p in flowsheets_root.rglob("*.json")
    }

    sweep_points = [
        {
            "name": "baseline",
            "mutate": lambda solver_config: None,
            "expect": {
                "n_trap1": n_trap1,
                "E_p_first": ep1,
                "num_vertices": 700,
                "atol": 1e-10,
                "rtol": 1e-10,
                "max_iterations": 30,
                "step_initial": 0.5,
                "milestones": [400, 450, 500],
                "overrides_applied": 0,
            },
        },
        {
            "name": "high_trap_density",
            "mutate": lambda sc: sc["implicit_species"][0].__setitem__(
                "n", n_trap1 * 2.0
            ),
            "expect": {
                "n_trap1": n_trap1 * 2.0,
                "E_p_first": ep1,
                "num_vertices": 700,
                "atol": 1e-10,
                "rtol": 1e-10,
                "max_iterations": 30,
                "step_initial": 0.5,
                "milestones": [400, 450, 500],
                "overrides_applied": 0,
            },
        },
        {
            "name": "high_detrapping_energy",
            "mutate": lambda sc: sc["reactions"][0].__setitem__("E_p", 1.2),
            "expect": {
                "n_trap1": n_trap1,
                "E_p_first": 1.2,
                "num_vertices": 700,
                "atol": 1e-10,
                "rtol": 1e-10,
                "max_iterations": 30,
                "step_initial": 0.5,
                "milestones": [400, 450, 500],
                "overrides_applied": 0,
            },
        },
        {
            "name": "refined_mesh_override",
            "mutate": lambda sc: None,
            "festim_overrides": [
                {
                    "values": {
                        "mesh": {
                            "segments": [
                                {"start": 0.0, "stop": 30e-9, "num": 400},
                                {"start": 30e-9, "stop": 3e-6, "num": 600},
                                {"start": 3e-6, "stop": 20e-6, "num": 400},
                            ]
                        }
                    },
                    "versions": [">=2.0"],
                }
            ],
            "expect": {
                "n_trap1": n_trap1,
                "E_p_first": ep1,
                "num_vertices": 1400,
                "atol": 1e-10,
                "rtol": 1e-10,
                "max_iterations": 30,
                "step_initial": 0.5,
                "milestones": [400, 450, 500],
                "overrides_applied": 1,
                "override_values": {
                    "mesh": {
                        "segments": [
                            {"start": 0.0, "stop": 30e-9, "num": 400},
                            {"start": 30e-9, "stop": 3e-6, "num": 600},
                            {"start": 3e-6, "stop": 20e-6, "num": 400},
                        ]
                    }
                },
            },
        },
        {
            "name": "tight_solver_override",
            "mutate": lambda sc: None,
            "festim_overrides": [
                {
                    "values": {
                        "atol": 1e-12,
                        "rtol": 1e-11,
                        "max_iterations": 50,
                        "stepsize": {
                            "initial_value": 0.2,
                            "growth_factor": 1.05,
                            "cutback_factor": 0.95,
                            "target_nb_iterations": 6,
                            "max_stepsize": {
                                "type": "after_t",
                                "after_t": 450,
                                "value": 0.3,
                            },
                            "milestones": [400, 420, 450, 500],
                        },
                    },
                    "versions": [">=2.0"],
                }
            ],
            "expect": {
                "n_trap1": n_trap1,
                "E_p_first": ep1,
                "num_vertices": 700,
                "atol": 1e-12,
                "rtol": 1e-11,
                "max_iterations": 50,
                "step_initial": 0.2,
                "milestones": [400, 420, 450, 500],
                "overrides_applied": 1,
                "override_values": {
                    "atol": 1e-12,
                    "rtol": 1e-11,
                    "max_iterations": 50,
                    "stepsize": {
                        "initial_value": 0.2,
                        "growth_factor": 1.05,
                        "cutback_factor": 0.95,
                        "target_nb_iterations": 6,
                        "max_stepsize": {
                            "type": "after_t",
                            "after_t": 450,
                            "value": 0.3,
                        },
                        "milestones": [400, 420, 450, 500],
                    },
                },
            },
        },
        {
            "name": "version_gated_skip",
            "mutate": lambda sc: None,
            "festim_overrides": [
                {"values": {"atol": 1e-8}, "versions": [">=3.0"]}
            ],
            "expect": {
                "n_trap1": n_trap1,
                "E_p_first": ep1,
                "num_vertices": 700,
                "atol": 1e-10,
                "rtol": 1e-10,
                "max_iterations": 30,
                "step_initial": 0.5,
                "milestones": [400, 450, 500],
                "overrides_applied": 0,
            },
        },
    ]

    point_results = []
    peaks = []
    for i, point in enumerate(sweep_points):
        sweep_dir = tmp_path / f"sweep_{i}"
        monkeypatch.setenv("PROCESSFORGE_OUTPUT_DIR", str(sweep_dir))

        config = copy.deepcopy(base)
        config["providers"]["coolprop"] = {"type": "coolprop"}
        config["providers"]["festim"]["engine_version"] = ">=2.0"

        unit = config["units"]["tds_solver"]
        point["mutate"](unit["solver_config"])
        if "festim_overrides" in point:
            unit["festim_overrides"] = copy.deepcopy(point["festim_overrides"])

        # Enable the surrogate observable and reset the build-capture log.
        _FESTIM_CTRL.reset(sensitivity=True)

        exp = point["expect"]
        logger.info(
            f"TDS sweep [{i + 1}/{len(sweep_points)}] {point['name']}: "
            f"intent n={exp['n_trap1']:.3f} E_p_first={exp['E_p_first']} | "
            f"overrides={point.get('festim_overrides', 'none')}"
        )

        result = run_flowsheet(config, no_plot=True)
        assert result.status == "converged", (
            f"sweep point {point['name']} failed to converge"
        )

        manifest = json.loads(Path(result.manifest_path).read_text())
        point_results.append((result, manifest))

        # -- Build-time behaviour: the built FESTIM model matches intent. --
        assert _FESTIM_CTRL.calls, (
            f"sweep point {point['name']} did not invoke the FESTIM backend"
        )
        built = _FESTIM_CTRL.last()
        assert built["trap_densities"][0] == pytest.approx(
            exp["n_trap1"], rel=1e-6
        ), (
            f"{point['name']}: built trap density "
            f"{built['trap_densities'][0]} != {exp['n_trap1']}"
        )
        assert built["detrapping_energies"][0] == pytest.approx(
            exp["E_p_first"]
        ), (
            f"{point['name']}: built E_p {built['detrapping_energies'][0]} "
            f"!= {exp['E_p_first']}"
        )
        assert built["num_vertices"] == exp["num_vertices"], (
            f"{point['name']}: built mesh {built['num_vertices']} vertices "
            f"!= {exp['num_vertices']}"
        )
        assert built["atol"] == exp["atol"]
        assert built["rtol"] == exp["rtol"]
        assert built["max_iterations"] == exp["max_iterations"]
        assert built["step_initial"] == pytest.approx(exp["step_initial"])

        # -- Run isolation: outputs live under this point's directory. --
        sweep_dir_resolved = sweep_dir.resolve()
        assert Path(result.archive_path).resolve().is_relative_to(
            sweep_dir_resolved
        ), f"{point['name']}: archive escaped {sweep_dir_resolved}"
        assert Path(result.manifest_path).resolve().is_relative_to(
            sweep_dir_resolved
        ), f"{point['name']}: manifest escaped {sweep_dir_resolved}"

        # -- Surrogate observable surfaced in the manifest fields. --
        peak = built["peak_flux"]
        assert peak is not None
        peaks.append(peak)
        flux_fields = [
            f
            for f in manifest["units"]["tds_solver"]["fields"]
            if f["name"] == "H flux surface 1"
        ]
        assert flux_fields, f"{point['name']}: surface-flux field missing"
        assert float(flux_fields[0]["quantity"]["value"][0]) == pytest.approx(
            peak
        ), (
            f"{point['name']}: exported flux {flux_fields[0]['quantity']['value']} "
            f"!= surrogate peak {peak}"
        )
        logger.info(
            f"TDS sweep [{point['name']}] peak_flux={peak:.6f} "
            f"(trap={built['trap_density']:.4f} "
            f"E_p_mean={built['E_p_mean']:.3f} "
            f"mesh={built['num_vertices']})"
        )

        prov = manifest["provenance"]
        eff_unit = prov["effective_config"]["units"]["tds_solver"]

        # -- Effective config: intent preserved, overrides merged/stripped. --
        assert eff_unit["solver_config"]["atol"] == exp["atol"]
        assert eff_unit["solver_config"]["rtol"] == exp["rtol"]
        assert (
            eff_unit["solver_config"]["max_iterations"] == exp["max_iterations"]
        )
        assert eff_unit["solver_config"]["implicit_species"][0]["n"] == (
            pytest.approx(exp["n_trap1"])
        )
        assert eff_unit["solver_config"]["reactions"][0]["E_p"] == pytest.approx(
            exp["E_p_first"]
        )
        assert "festim_overrides" not in eff_unit

        # -- Pinned + resolved FESTIM versions. --
        festim_ver = prov["engine_versions"]["providers"]["festim"]
        assert festim_ver["pinned_version"] == ">=2.0"
        assert festim_ver["resolved_version"] == "2.0.0"
        unit_ver = prov["engine_versions"]["units"]["tds_solver"]
        assert unit_ver["resolved_version"] == "2.0.0"

        # -- Override audit trail. --
        applied = prov["applied_overrides"]
        assert len(applied) == exp["overrides_applied"], (
            f"{point['name']}: applied {len(applied)} overrides, "
            f"expected {exp['overrides_applied']}"
        )
        if exp["overrides_applied"]:
            assert applied[0]["source"] == "festim_overrides"
            assert applied[0]["values"] == exp["override_values"]
            assert applied[0]["versions"] == [">=2.0"]

        # -- Explicit effective mesh/solver/time-stepping metadata. --
        eff_settings = prov["effective_settings"]["tds_solver"]
        assert eff_settings["mesh"]["num_vertices"] == exp["num_vertices"]
        assert eff_settings["solver"]["atol"] == exp["atol"]
        assert eff_settings["solver"]["rtol"] == exp["rtol"]
        assert (
            eff_settings["solver"]["max_iterations"] == exp["max_iterations"]
        )
        assert (
            eff_settings["time_stepping"]["stepsize"]["initial_value"]
            == pytest.approx(exp["step_initial"])
        )
        assert eff_settings["time_stepping"]["stepsize"]["milestones"] == [
            float(m) for m in exp["milestones"]
        ]

        # -- Per-unit provenance/diagnostics carry the same metadata. --
        unit_output = manifest["units"]["tds_solver"]
        assert unit_output["diagnostics"]["festim"]["resolved_version"] == "2.0.0"
        # The pin is declared on the provider block, not this unit.
        assert unit_output["diagnostics"]["festim"]["pinned_version"] is None
        assert unit_output["provenance"]["provider_version"] == "2.0.0"
        assert (
            unit_output["provenance"]["solver_settings"]["mesh"]["num_vertices"]
            == exp["num_vertices"]
        )
        logger.info(
            f"TDS sweep [{point['name']}] effective_settings: "
            f"mesh={eff_settings['mesh']['num_vertices']} "
            f"atol={eff_settings['solver']['atol']} "
            f"max_iter={eff_settings['solver']['max_iterations']} "
            f"step_initial="
            f"{eff_settings['time_stepping']['stepsize']['initial_value']}"
        )

    # ------------------------------------------------------------------
    # Surrogate TDS sensitivity (relative, physics-aware assertions)
    # ------------------------------------------------------------------
    baseline_peak = peaks[0]
    assert peaks[1] > baseline_peak, (
        "doubling trap density should raise the TDS peak: "
        f"{peaks[1]:.6f} vs {baseline_peak:.6f}"
    )
    assert peaks[2] < baseline_peak, (
        "higher detrapping energy should lower the TDS peak: "
        f"{peaks[2]:.6f} vs {baseline_peak:.6f}"
    )
    assert peaks[3] > baseline_peak, (
        "refining the mesh should raise the TDS peak toward the fine limit: "
        f"{peaks[3]:.6f} vs {baseline_peak:.6f}"
    )
    assert peaks[4] == pytest.approx(baseline_peak), (
        "solver/stepsize-only overrides must not change the physical peak: "
        f"{peaks[4]:.6f} vs {baseline_peak:.6f}"
    )
    assert peaks[5] == pytest.approx(baseline_peak), (
        "a version-gated (skipped) override must not change the peak: "
        f"{peaks[5]:.6f} vs {baseline_peak:.6f}"
    )
    logger.info(
        "TDS sweep sensitivity summary: "
        + " ".join(f"{p['name']}={peaks[i]:.6f}" for i, p in enumerate(sweep_points))
    )

    # ------------------------------------------------------------------
    # Cross-point isolation (no leakage between deep-copied sweep points)
    # ------------------------------------------------------------------
    run_ids = [r[0].run_id for r in point_results]
    assert len(set(run_ids)) == len(run_ids), "run_ids leaked across points"
    hashes = [r[0].flowsheet_hash for r in point_results]
    # baseline (0) and version_gated_skip (5) must share a hash: the skipped
    # override leaves the effective config byte-identical to the baseline —
    # which is exactly what proves the version gate fired.
    assert hashes[0] == hashes[5], (
        "version-gated skip should produce the same effective config as baseline"
    )
    # Every other point changes the effective config, so hashes must differ.
    other_hashes = [hashes[i] for i in range(len(hashes) - 1)]
    assert len(set(other_hashes)) == len(other_hashes), (
        f"flowsheet_hash leaked across distinct points: {hashes}"
    )

    # Each point recorded a distinct effective config (no shared mutation).
    eff_atols = [
        m["provenance"]["effective_config"]["units"]["tds_solver"]
        ["solver_config"]["atol"]
        for _, m in point_results
    ]
    assert eff_atols == [1e-10, 1e-10, 1e-10, 1e-10, 1e-12, 1e-10], (
        f"effective atol leaked across points: {eff_atols}"
    )

    # Re-read the first point's manifest — later points did not mutate it.
    p0_eff = point_results[0][1]["provenance"]["effective_config"]["units"][
        "tds_solver"
    ]
    assert p0_eff["solver_config"]["atol"] == 1e-10
    assert p0_eff["solver_config"]["rtol"] == 1e-10
    assert p0_eff["solver_config"]["max_iterations"] == 30
    assert (
        point_results[0][1]["provenance"]["effective_settings"]["tds_solver"]
        ["mesh"]["num_vertices"]
        == 700
    )

    # No per-point flowsheet files were written to the shipped directory.
    after_flowsheet_files = {
        str(p.relative_to(flowsheets_root))
        for p in flowsheets_root.rglob("*.json")
    }
    assert after_flowsheet_files == before_flowsheet_files, (
        "sweep created new flowsheet files instead of mutating in memory"
    )

    _FESTIM_CTRL.reset(sensitivity=False)
