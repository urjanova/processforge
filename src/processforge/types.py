"""Framework-level typed models for the provider interface.

These types form the contract between the processforge framework and providers.
They contain only fields the framework itself understands; provider-specific
properties (e.g. nuclides for OpenMC) travel in ``extra``.

Adding a new provider never requires changes to these models.
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import Literal, Optional, Union

import numpy as np
from pydantic import BaseModel, ConfigDict, Field

from .quantity import Quantity


@dataclass(frozen=True)
class RunContext:
    """Orchestration metadata for one flowsheet run.

    Passed to providers via ``AbstractProvider.set_run_context`` so backends
    can tag artifacts, logs, and provenance with the same run identity the
    CLI archive uses.
    """

    run_id: Optional[str] = None
    flowsheet_hash: Optional[str] = None


class MaterialDef(BaseModel):
    """Framework-level representation of a material loaded from the flowsheet JSON.

    Fields mirror the schema's ``materials`` section. Provider-specific
    properties (e.g. nuclides for OpenMC) are captured in ``extra`` so
    providers can access them without the framework needing to know about them.

    Usage::

        mat = MaterialDef.from_dict(config["materials"]["tungsten"])
        mat.get("D_0")                               # unified accessor
    """

    id: int
    density: Optional[float] = None
    density_units: Optional[str] = None
    temperature: Optional[float] = None
    depletable: bool = False
    nuclides: list = []
    extra: dict = {}

    @classmethod
    def from_dict(cls, d: dict) -> "MaterialDef":
        """Construct from a raw dict (as loaded from JSON).

        Known framework fields populate typed attributes; everything else
        goes into ``extra`` for provider-specific access.
        """
        known_keys = cls.model_fields.keys() - {"extra"}
        known = {k: v for k, v in d.items() if k in known_keys}
        extra = {k: v for k, v in d.items() if k not in known_keys}
        # An explicit "extra" object in the JSON holds provider-specific
        # properties; flatten it so providers read e.g. extra["D_0"] directly
        # rather than extra["extra"]["D_0"].
        nested = extra.pop("extra", None)
        if isinstance(nested, dict):
            extra = {**nested, **extra}
        return cls(**known, extra=extra)

    def get(self, key: str, default=None):
        """Unified accessor — checks typed fields first, then ``extra``.

        Lets provider code use ``mat_def.get("D_0")`` without caring
        whether the field is a typed attribute or a provider-specific extra.
        """
        known_keys = type(self).model_fields.keys() - {"extra"}
        if key in known_keys:
            return getattr(self, key, default)
        return self.extra.get(key, default)


class UnitConfig(BaseModel):
    """Framework-level representation of a unit definition loaded from JSON.

    ``in`` is a Python keyword so inlet stream names use ``inputs``.
    Provider-specific unit fields beyond the framework schema go into ``extra``.

    Usage::

        ucfg = UnitConfig.from_dict(config["units"]["membrane"])
        ucfg.type          # "SolverUnit"
        ucfg.sim_type      # "heat_2d"
        ucfg.solver_config # opaque dict passed to provider
    """

    type: str
    material: Optional[int] = None
    provider: Optional[str] = None
    inlets: list = Field(default_factory=list)      # JSON "in" key (stream feeds)
    out: Optional[Union[str, list[str]]] = None
    retentate_out: Optional[str] = None
    permeate_out: Optional[str] = None
    sim_type: Optional[str] = None
    solver_config: dict = Field(default_factory=dict)
    geometry_config: dict = Field(default_factory=dict)
    inputs: dict = Field(default_factory=dict)       # coupling decls: dotted path -> {ref: "unit.field", ...}
    engine_version: Optional[str] = None             # PEP 440 pin (alias: "version")
    version: Optional[str] = None                    # alias of engine_version
    overrides: list = Field(default_factory=list)    # parsed scoped override entries
    extra: dict = Field(default_factory=dict)

    @classmethod
    def from_dict(cls, d: dict) -> "UnitConfig":
        """Construct from a raw unit config dict.

        The ``version`` alias is normalised into the canonical
        ``engine_version`` field (conflicting aliases are rejected by the
        flowsheet validator before this point).

        Inline override blocks (``overrides`` / ``<engine>_overrides``) are
        normalized into scoped entries (``{"values", "versions", "targets"}``);
        the effective (merged) configuration is produced by
        :func:`processforge.engine_config.prepare_engine_config` — deferred so
        ``UnitConfig.from_dict`` stays free of container I/O.
        """
        from .engine_config import _normalize_entries, is_override_key

        raw_in = d.get("in", [])
        inlets = [raw_in] if isinstance(raw_in, str) else list(raw_in or [])
        known_keys = cls.model_fields.keys() - {"extra", "inlets"}
        known = {k: v for k, v in d.items() if k in known_keys}
        # ``overrides`` is parsed below from the raw blocks (both the generic
        # and every ``<engine>_overrides`` alias); drop the raw value so it is
        # not passed twice.
        known.pop("overrides", None)
        # ``version`` is an alias of ``engine_version`` — keep one canonical key.
        pin = known.pop("engine_version", None)
        alias = known.pop("version", None)
        if pin is None:
            pin = alias
        known["engine_version"] = pin
        known["version"] = None
        extra = {
            k: v for k, v in d.items()
            if k not in known_keys and k != "in" and not is_override_key(k)
        }
        overrides: list = []
        for block_key in sorted(k for k in d if is_override_key(k)):
            engine = (
                block_key[: -len("_overrides")] if block_key != "overrides" else None
            )
            entries, _ = _normalize_entries("Unit", "<unit>", engine, {block_key: d[block_key]})
            overrides.extend(entries)
        return cls(inlets=inlets, overrides=overrides, **known, extra=extra)


# ---------------------------------------------------------------------------
# Per-provider configuration models
# ---------------------------------------------------------------------------


class CoolPropProviderConfig(BaseModel):
    """Configuration for the built-in CoolProp provider (no extra fields)."""

    type: str = "coolprop"

    @classmethod
    def from_dict(cls, d: dict) -> "CoolPropProviderConfig":
        return cls()


class CanteraProviderConfig(BaseModel):
    """Configuration for the Cantera thermochemistry provider.

    Flowsheet JSON example::

        "providers": {
            "cantera": {"type": "cantera", "mechanism": "gri30.yaml", "phase": null}
        }
    """

    type: str = "cantera"
    mechanism: str = "gri30.yaml"
    phase: Optional[str] = None

    @classmethod
    def from_dict(cls, d: dict) -> "CanteraProviderConfig":
        return cls(
            mechanism=d.get("mechanism", "gri30.yaml"),
            phase=d.get("phase") or None,
        )


class ModelicaProviderConfig(BaseModel):
    """Configuration for the OpenModelica FMU provider.

    Flowsheet JSON example::

        "providers": {
            "modelica": {"type": "modelica", "output_dir": "outputs"}
        }
    """

    type: str = "modelica"
    output_dir: str = "outputs"

    @classmethod
    def from_dict(cls, d: dict) -> "ModelicaProviderConfig":
        return cls(output_dir=d.get("output_dir", "outputs"))


class OpenMCProviderConfig(BaseModel):
    """Configuration for the OpenMC Monte Carlo neutronics provider.

    Paths support environment variable expansion (``${VAR}`` / ``$VAR``), which
    is the recommended way to manage data files in Docker and Railway deployments.

    Flowsheet JSON example::

        "providers": {
            "openmc": {
                "type": "openmc",
                "output_dir": "outputs/openmc",
                "cross_sections": "${OPENMC_DATA_ROOT}/cross_sections/cross_sections.xml"
            }
        }

    Custom Docker image::

        "providers": {
            "openmc": {
                "type": "openmc",
                "docker_image": "my-org/custom-openmc:v2"
            }
        }

    Container deployment pattern:

    * Set ``OPENMC_DATA_ROOT`` to the mount point of your data volume (default ``/data``).
    * Set ``OPENMC_DATA_URL`` to download a cross-section ``.tar.gz`` archive on first start.
    * ``OPENMC_CROSS_SECTIONS`` is exported automatically by the startup script — do not
      set it manually when using ``OPENMC_DATA_URL``.

    Local usage::

        OPENMC_DATA_ROOT=/path/to/openmc_data processforge run flowsheet.json
    """

    type: str = "openmc"
    url: Optional[str] = None
    output_dir: str = "outputs/openmc"
    cross_sections: Optional[str] = None
    docker_image: Optional[str] = None

    @classmethod
    def from_dict(cls, d: dict) -> "OpenMCProviderConfig":
        return cls(
            url=d.get("url"),
            output_dir=d.get("output_dir", "outputs/openmc"),
            cross_sections=d.get("cross_sections"),
            docker_image=d.get("docker_image"),
        )


class IdaesProviderConfig(BaseModel):
    """Configuration for the IDAES process modelling provider.

    Flowsheet JSON example::

        "providers": {
            "idaes": {"type": "idaes", "package": "ideal_pure_thermo"}
        }
    """

    type: str = "idaes"
    package: str = "ideal_pure_thermo"

    @classmethod
    def from_dict(cls, d: dict) -> "IdaesProviderConfig":
        return cls(package=d.get("package", "ideal_pure_thermo"))


class FestimProviderConfig(BaseModel):
    """Configuration for the FESTIM hydrogen transport provider.

    FESTIM runs in a Docker container (the same architecture as OpenMC) —
    locally via ``pf init`` (which generates a docker-compose and pulls the
    image) or remotely via a ``url`` pointing at a deployed container. The
    provider image listens on port ``9002`` by default.

    Flowsheet JSON example::

        "providers": {
            "festim": {
                "type": "festim",
                "url": "http://localhost:9002",
                "output_dir": "outputs/festim"
            }
        }

    Custom Docker image::

        "providers": {
            "festim": {
                "type": "festim",
                "docker_image": "my-org/custom-festim:v2"
            }
        }
    """

    type: str = "festim"
    url: Optional[str] = None
    output_dir: str = "outputs/festim"
    docker_image: Optional[str] = None

    @classmethod
    def from_dict(cls, d: dict) -> "FestimProviderConfig":
        return cls(
            url=d.get("url"),
            output_dir=d.get("output_dir", "outputs/festim"),
            docker_image=d.get("docker_image"),
        )


#: Union of all known provider config types — extend when adding a new provider.
ProviderConfig = Union[
    CoolPropProviderConfig,
    CanteraProviderConfig,
    ModelicaProviderConfig,
    OpenMCProviderConfig,
    FestimProviderConfig,
    IdaesProviderConfig,
]

_PROVIDER_CONFIG_REGISTRY: dict[str, type] = {
    "coolprop": CoolPropProviderConfig,
    "cantera": CanteraProviderConfig,
    "modelica": ModelicaProviderConfig,
    "openmc": OpenMCProviderConfig,
    "festim": FestimProviderConfig,
    "idaes": IdaesProviderConfig,
}


def provider_config_from_dict(d: dict) -> ProviderConfig:
    """Parse a raw provider config dict into the appropriate typed model.

    Args:
        d: Raw provider config block from the flowsheet JSON
           (must contain a ``"type"`` key).

    Raises:
        ValueError: If ``"type"`` is missing or names an unknown provider.
    """
    ptype = d.get("type")
    if not ptype:
        raise ValueError("Provider config is missing the required 'type' field.")
    cls = _PROVIDER_CONFIG_REGISTRY.get(ptype)
    if cls is None:
        raise ValueError(
            f"Unknown provider type '{ptype}'. "
            f"Known types: {sorted(_PROVIDER_CONFIG_REGISTRY)}"
        )
    return cls.from_dict(d)


# ---------------------------------------------------------------------------
# Full flowsheet configuration
# ---------------------------------------------------------------------------


class FlowsheetConfig(BaseModel):
    """Typed representation of a complete flowsheet configuration.

    ``from_dict()`` converts the raw JSON dict into typed nested models:
    providers → per-provider config classes, units → ``UnitConfig``,
    materials → ``MaterialDef``.  Unknown top-level keys land in ``extra``
    (e.g. ``_config_path`` injected at runtime by the Modelica runner).

    Usage::

        cfg = FlowsheetConfig.from_dict(raw)
        cfg.default_provider          # Optional[str]
        cfg.materials["tungsten"]     # MaterialDef
        cfg.providers["openmc"]       # OpenMCProviderConfig
    """

    providers: dict = {}             # dict[str, ProviderConfig]
    default_provider: Optional[str] = None
    streams: dict = {}
    units: dict = {}                 # dict[str, UnitConfig]
    materials: dict = {}             # dict[str, MaterialDef]
    material_mixes: dict = {}
    simulation: dict = {}
    metadata: Optional[dict] = None
    extra: dict = {}                 # runtime / unknown fields

    @classmethod
    def from_dict(cls, d: dict) -> "FlowsheetConfig":
        """Construct from a raw flowsheet config dict (as loaded from JSON)."""
        known_keys = cls.model_fields.keys() - {"extra"}
        providers = {
            name: provider_config_from_dict(cfg)
            for name, cfg in d.get("providers", {}).items()
        }
        units = {
            name: UnitConfig.from_dict(cfg)
            for name, cfg in d.get("units", {}).items()
        }
        materials = {
            name: MaterialDef.from_dict(mat)
            for name, mat in d.get("materials", {}).items()
        }
        extra = {k: v for k, v in d.items() if k not in known_keys}
        return cls(
            providers=providers,
            default_provider=d.get("default_provider"),
            streams=d.get("streams", {}),
            units=units,
            materials=materials,
            material_mixes=d.get("material_mixes", {}),
            simulation=d.get("simulation", {}),
            metadata=d.get("metadata"),
            extra=extra,
        )

    def get(self, key: str, default=None):
        """Dict-compatible accessor for backwards-compatible code paths.

        Checks typed fields first, then ``extra``.  Returns ``default`` when
        the key is absent from both.  Exists primarily so helper functions that
        pre-date this model (e.g. ``_derive_model_name`` in transpiler.py)
        keep working unchanged.
        """
        known_keys = type(self).model_fields.keys() - {"extra"}
        if key in known_keys:
            val = getattr(self, key)
            return val if val is not None else default
        return self.extra.get(key, default)


# ===========================================================================
# Standardized engine output model
# ===========================================================================
#
# Every provider (OpenMC, FESTIM, CoolProp, Cantera, …) emits an
# :class:`EngineOutput` so outputs are comparable across engines.  Scalars and
# vectors carry real :class:`~processforge.units.Quantity` units; large
# field/timeseries data is referenced via :class:`OutputArtifact` rather than
# inlined.  ``metadata``/``scalars`` free-form bags are gone.
#
# ``SimulationResult`` has been retired; code that previously called
# ``result.as_dict()`` or read ``result.scalars`` should use the typed fields
# below (``EngineOutput.fields``, ``EngineOutput.artifacts``).


class Axis(BaseModel):
    """A single coordinate axis of an output :class:`Domain`."""

    name: str
    unit: str = ""
    coordinates: list[float] = Field(default_factory=list)


class Domain(BaseModel):
    """Spatial/temporal domain of a field or timeseries output.

    ``type`` is one of ``"structured"``, ``"unstructured"``, ``"timeseries"``,
    ``"point"``.  ``axes`` describe each independent variable; ``shape`` is the
    array shape of the data along those axes.
    """

    type: str = "point"
    axes: list[Axis] = Field(default_factory=list)
    shape: list[int] = Field(default_factory=list)


class OutputField(BaseModel):
    """A single named, unit-aware output of an engine.

    ``kind`` is one of ``"scalar"``, ``"vector"``, ``"field"``,
    ``"timeseries"``.  ``source`` records provenance (e.g. ``"tally_1/flux"``,
    ``"PropsSI(H)"``, ``"keff"``).  ``domain`` applies to field/timeseries data.
    For high-dimensional data, ``quantity`` holds a *reduced* summary (e.g.
    ``mean_total``/``std_dev``) and the full data lives in an
    :class:`OutputArtifact` referenced by ``source``.
    """

    name: str
    quantity: Quantity
    kind: str = "scalar"
    source: str = ""
    domain: Optional[Domain] = None
    timestamp: Optional[str] = None


class OutputArtifact(BaseModel):
    """A file produced by a simulation, with content-addressing + locations.

    ``artifact_id`` is a content hash (sha256).  ``local_path`` points at the
    file on the producing machine; ``remote_uris`` lists object-store URIs
    (e.g. ``s3://…``) populated by the :class:`~processforge.persistence.artifact_store.ArtifactStore`.
    ``source`` is ``"local"`` (CLI-side file) or ``"remote"`` (only reachable
    via ``remote_uris``, e.g. a container-produced artifact the CLI cannot see).
    """

    name: str
    kind: str                                       # statepoint|xdmf|csv|h5|vtk|png|zarr
    local_path: Optional[str] = None
    remote_uris: list[str] = Field(default_factory=list)
    size_bytes: Optional[int] = None
    checksum: Optional[str] = None
    content_type: str = ""
    source: str = "local"
    artifact_id: str = ""


class OutputProvenance(BaseModel):
    """Provenance attached to every engine output."""

    run_id: str = ""
    timestamp: str = ""
    config_hash: str = ""
    git_hash: str = ""
    solver_settings: dict = Field(default_factory=dict)
    provider_version: str = ""


class EngineOutput(BaseModel):
    """Canonical, engine-agnostic result of a single unit/stream simulation.

    Replaces the old free-form ``SimulationResult``.  Every provider returns
    this type from ``run_simulation()``; stream thermo outputs (CoolProp /
    Cantera) are captured into one of these by the flowsheet ``OutputCollector``.
    """

    engine: str
    sim_type: str
    status: str = "completed"                       # completed|failed|partial
    unit: str = ""
    fields: list[OutputField] = Field(default_factory=list)
    artifacts: list[OutputArtifact] = Field(default_factory=list)
    diagnostics: dict = Field(default_factory=dict)
    provenance: OutputProvenance = Field(default_factory=OutputProvenance)
    # Structured classification of a run-time failure (populated only when
    # status == "failed"). source is always "provider" so a runtime engine error
    # is distinguishable from a flowsheet/setup validation error.
    error: Optional["ProviderRunError"] = None
    # Local directory the run was executed in (provider scratch). Surfaced so
    # the container server can sweep it for artifacts to upload to object
    # storage, and so forensics can trace where outputs were produced.
    run_dir: str = ""

    # -- convenience accessors -------------------------------------------
    def get_field(self, name: str) -> Optional[OutputField]:
        for f in self.fields:
            if f.name == name:
                return f
        return None

    def field_value(self, name: str):
        f = self.get_field(name)
        return f.quantity.value if f is not None else None

    def as_dict(self) -> dict:
        """Debug/legacy flat view (no longer the storage contract)."""
        d: dict = {"status": self.status, "sim_type": self.sim_type, "engine": self.engine}
        for f in self.fields:
            d[f.name] = f.quantity.value
        d["metadata"] = {
            "artifacts": [a.model_dump() for a in self.artifacts],
            **self.diagnostics,
        }
        return d


class StreamOutput(BaseModel):
    """Standardized thermo output of a stream (produced via CoolProp/Cantera)."""

    stream: str
    engine: str
    fields: list[OutputField] = Field(default_factory=list)
    artifacts: list[OutputArtifact] = Field(default_factory=list)
    provenance: OutputProvenance = Field(default_factory=OutputProvenance)


class RunManifest(BaseModel):
    """Aggregate record of one ``pf run`` / ``pf apply`` execution.

    Persisted by :class:`~processforge.persistence.archive.ProcessStateArchive`.
    """

    run_id: str
    snapshot_id: Optional[str] = None
    mode: str = "steady"
    flowsheet: str = ""
    timestamp: str = ""
    units: dict[str, EngineOutput] = Field(default_factory=dict)
    streams: dict[str, StreamOutput] = Field(default_factory=dict)
    provenance: dict = Field(default_factory=dict)


class CrossSectionsStatus(BaseModel):
    """Resolved cross-section library state for one engine run.

    Records where an engine's cross-section data came from and whether it is
    usable.  Introduced for OpenMC (which reads ``OPENMC_CROSS_SECTIONS`` at
    runtime); engines without a cross-section concept (FESTIM) simply omit it
    and contribute nothing to the run-level ``cross_sections`` map.

    ``status`` is one of:

    * ``"set"`` — a cross-section path was resolved and the file exists;
    * ``"unset"`` — no cross-section path was configured;
    * ``"not_found"`` — a path was configured but does not exist on disk.

    ``source`` records where the resolved path came from so the audit trail
    distinguishes a per-unit ``solver_config.cross_sections`` override from a
    provider-level default or the process environment.
    """

    env_var: Literal["OPENMC_CROSS_SECTIONS"] = "OPENMC_CROSS_SECTIONS"
    resolved_path: Optional[str] = None
    status: Literal["set", "unset", "not_found"]
    source: Literal["solver_config", "provider_config", "env", "none"] = "none"


class RunInfo(BaseModel):
    """Provenance metadata for a simulation run.

    This structure is written to the Zarr ``run_info`` group by
    ``save_results_zarr`` and is produced by ``build_run_info``.

    Besides the usual environment fingerprints it records the *engine*
    provenance introduced with inline overrides / version pinning:

    * ``engine_versions`` — ``{"providers": {...}, "units": {...}}`` maps each
      owner to ``{"engine", "pinned_version", "resolved_version"}``.
    * ``effective_config`` — the effective configuration (simulation intent
      with the matching inline overrides applied).
    * ``effective_settings`` — per-unit, engine-owned summaries of the
      resolved mesh/time-stepping/solver settings actually used by the run
      (e.g. FESTIM mesh vertex counts and tolerances after
      ``festim_overrides`` were applied).  Empty for engines that do not
      record one.
    * ``applied_overrides`` — the audit trail of every override entry that
      was applied.
    * ``cross_sections`` — per-unit :class:`CrossSectionsStatus` records for
      engines that resolve a cross-section library (OpenMC).  Empty for runs
      that use no such engine.
    """

    git_hash: str
    timestamp: str
    python_version: str
    platform: str
    processforge_version: str
    mode: str
    backend: str
    pkg_versions: dict[str, str] = {}
    x0: Optional[list[float]] = None
    var_names: Optional[list[str]] = None
    engine_versions: dict = Field(default_factory=dict)
    effective_config: dict = Field(default_factory=dict)
    effective_settings: dict = Field(default_factory=dict)
    applied_overrides: list = Field(default_factory=list)
    cross_sections: dict[str, CrossSectionsStatus] = Field(default_factory=dict)

    def as_dict(self) -> dict:
        """Dict view for compatibility with older call sites."""
        return self.model_dump()


class SnapshotState(BaseModel):
    """Typed snapshot payload loaded from a .pfstate store."""

    model_config = ConfigDict(arbitrary_types_allowed=True)

    config: dict
    x: list[float]
    var_names: list[str] = []
    snapshot_id: str = ""
    timestamp: str = ""
    metadata: dict = {}
    x_delta: np.ndarray = Field(default_factory=lambda: np.array([]))
    parent_snapshot_id: str | None = None

    def as_dict(self) -> dict:
        """Dict view for compatibility with older call sites."""
        return {
            "config": self.config,
            "x": list(self.x),
            "var_names": list(self.var_names),
            "snapshot_id": self.snapshot_id,
            "timestamp": self.timestamp,
            "metadata": self.metadata,
            "x_delta": self.x_delta.tolist() if len(self.x_delta) else [],
            "parent_snapshot_id": self.parent_snapshot_id,
        }


class StreamTimeseries(BaseModel):
    """Typed representation of a single stream's simulation timeseries.

    Each stream carries scalar property lists (T, P, flowrate) and a
    component-mole-fraction dict ``z``.  ``extra='allow'`` permits units to
    attach additional properties (e.g. ``phase``, ``beta``) without breaking
    the model.
    """

    model_config = ConfigDict(extra="allow")

    time: list[float] = []
    T: list[float] = []
    P: list[float] = []
    flowrate: list[float] = []
    z: dict[str, list[float]] = {}


class MergedInletTimeseries(BaseModel):
    """Result of flow-weighted merging of multiple inlet stream timeseries.

    Carries the same shape as :class:`StreamTimeseries` but is produced
    exclusively by ``Flowsheet._merge_inlet_timeseries``.  Dict-like
    access (``[]``, ``.get()``, ``.items()``, ``in``) is supported so
    downstream code that previously consumed plain dicts works unchanged.
    """

    time: list[float]
    T: list[float]
    P: list[float]
    flowrate: list[float]
    z: dict[str, list[float]]

    # -- dict-compatible helpers for downstream consumers ------------------

    def get(self, key: str, default=None):
        return getattr(self, key) if key in MergedInletTimeseries.model_fields else default

    def items(self):
        return ((name, getattr(self, name)) for name in MergedInletTimeseries.model_fields)

    def keys(self):
        return MergedInletTimeseries.model_fields.keys()

    def __contains__(self, key: str) -> bool:
        return key in MergedInletTimeseries.model_fields

    def __iter__(self):
        return iter(MergedInletTimeseries.model_fields)


# Imported at the end (not at module top) to avoid an import cycle: the
# providers package __init__ pulls in provider subclasses that themselves
# import this module. ``ProviderRunError`` defines no dependency on types.py,
# so importing it here — after every model above is defined — is safe.
from processforge.providers.errors import ProviderRunError  # noqa: E402

# Resolve the forward reference used in ``EngineOutput.error`` now that
# ``ProviderRunError`` is available in this module's namespace.
EngineOutput.model_rebuild()

# ``RunInfo.cross_sections`` refers to ``CrossSectionsStatus`` declared above;
# rebuilding is harmless and keeps the model fully resolved for validation.
RunInfo.model_rebuild()
