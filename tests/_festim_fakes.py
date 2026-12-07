"""Shared fake ``festim`` package used by the test suite.

The classes below are a minimal stand-in for the parts of the ``festim`` API
that :mod:`processforge.providers.festim` touches.  Tests inject the module
built by :func:`make_fake_festim` into ``sys.modules`` (via the ``fake_festim``
fixture in ``tests/conftest.py``) so no FESTIM installation is required.

Surrogate TDS Observable (test-only)
------------------------------------
The fake ``HydrogenTransportProblem`` can optionally emit a deterministic,
synthetic TDS response when ``_FESTIM_CTRL.sensitivity`` is enabled.  This is
*not* a physical desorption model — it is a deliberately simplified algebraic
surrogate used only inside the test suite to prove that a parameter sweep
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
``data = [0.5, 0.75, 1.0] × peak_flux`` to every time-series export, so sweep
tests can assert *relative* sensitivity:

* higher trap density            → higher ``peak_flux``  (monotonic)
* higher detrapping energy       → lower  ``peak_flux``  (anti-monotonic)
* finer mesh                     → higher ``peak_flux``  (toward the fine limit)
* solver/stepsize-only override  → same   ``peak_flux``  (physics unchanged)

When ``_FESTIM_CTRL.sensitivity`` is ``False`` (default) the fake backend
emits the constant ``12.34`` values used by every other provider test.
"""

from __future__ import annotations

import types
from pathlib import Path

from loguru import logger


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
    emits the surrogate TDS observable defined in the module docstring,
    derived from the *built* mesh, traps and reactions.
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
