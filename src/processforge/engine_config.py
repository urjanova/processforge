"""Inline engine overrides, version pinning, and effective-configuration.

This module implements the shared Processforge contract for separating core
simulation *intent* (``metadata``, ``materials``, ``material_mixes``,
``streams``, ``units``, ``simulation``) from inline engine-specific
*overrides*:

* ``engine_version`` (alias ``version``) on a provider or unit declares a
  PEP 440-compatible pin that the resolved engine runtime/installed version
  must satisfy before anything executes.
* ``overrides`` / ``<engine>_overrides`` blocks (e.g. ``festim_overrides``)
  hold engine settings.  They are either a flat ``key -> value`` map or a list
  of scoped entries::

      "openmc_overrides": [
          {"values": {"batches": 100}, "versions": [">=0.15"], "targets": ["unit:core"]}
      ]

  ``versions`` scopes an entry to resolved engine versions (PEP 440 specifier
  strings; a bare version is an exact ``==`` match); ``targets`` scopes it to
  ``unit:<name>`` / ``provider:<name>`` / ``engine:<type>`` / bare names.

Scopes are disjoint and merge like this:

* **Provider scope** — an entry declared on a provider block patches the
  *provider configuration* (``output_dir``, ``cross_sections``, ``package``,
  …) of the targeted providers.
* **Unit scope** — an entry declared on a unit block deep-merges into the
  *targeted unit's* ``solver_config`` before dispatch.

An entry without ``targets`` applies to the owner that declared it.  Within a
scope, entries are applied in declaration order (providers first, then units;
entry order inside a block) and later applicable entries win, merged
recursively.

Every allowed key is validated against an engine-owned allow-list exposed by
the provider class via :meth:`AbstractProvider.override_spec`, so unknown keys
fail fast with an actionable error — never silently ignored.

The public entry point is :func:`prepare_engine_config`, which:

1. resolves every declared engine's runtime version (container ``/health``
   for Docker providers, ``importlib.metadata`` for Python engines),
2. fails fast when a pin is unsatisfied or any override is malformed,
3. applies matching overrides to produce the *effective configuration*
   (intent + overrides, override control blocks stripped, ``version``
   normalised to ``engine_version``), and
4. instantiates containerized providers exactly once (health probe included)
   so that :func:`~processforge.providers.manager.build_provider_map` can
   reuse the probed clients instead of connecting twice.
"""
from __future__ import annotations

from copy import deepcopy
from dataclasses import dataclass, field
from typing import Any, Iterable, Optional

from loguru import logger

from .providers.engine_version import (
    is_valid_version_spec,
    resolve_engine_version,
    version_matches,
    version_matches_any,
)

#: Keys on provider/unit blocks that belong to the override contract, not to
#: the simulation intent.  They are consumed here and stripped from the
#: effective configuration.
GENERIC_OVERRIDE_KEY = "overrides"
OVERRIDE_KEY_SUFFIX = "_overrides"

#: Provider config keys that select the deployment rather than the engine
#: behaviour.  They may never be overridden inline — changing them after the
#: connection was established would be misleading.
PROTECTED_PROVIDER_KEYS = {"type", "url", "docker_image"}

#: Prefix forms understood in override ``targets``.
_TARGET_PREFIXES = ("unit:", "provider:", "engine:")

#: Keys that belong to the scoped-entry form and must not appear at the top
#: level of a flat-map shorthand override block.
_RESERVED_ENTRY_KEYS = frozenset({"values", "versions", "targets"})

#: Unit-config keys that carry the override contract and must never reach
#: unit constructors (``flowsheet._build_unit`` splats unknown keys).
UNIT_META_OVERRIDE_KEYS = ("engine_version", "version", GENERIC_OVERRIDE_KEY)


def is_override_key(key: str) -> bool:
    """True for ``overrides`` / any ``<engine>_overrides`` alias key."""
    return key == GENERIC_OVERRIDE_KEY or str(key).endswith(OVERRIDE_KEY_SUFFIX)


# ---------------------------------------------------------------------------
# Value objects
# ---------------------------------------------------------------------------


@dataclass
class OverrideSpec:
    """Engine-owned override contract exposed by a provider class.

    Attributes:
        engine: Engine type string (``"openmc"``, ``"festim"``, …).
        provider_keys: Allowed keys for *provider-scoped* overrides.
        unit_keys: Allowed keys for *unit-scoped* overrides (used when no
            ``unit_model`` is set).
        unit_model: Optional Pydantic model whose top-level field names form
            the unit-scoped allow-list (preferred over ``unit_keys``), and
            which validates unit override values before they merge
            (e.g. ``OpenMCSetting`` / ``FestimModel``).
        unit_merge_target: Where unit-scoped override values are merged.
            ``"solver_config"`` (default, FESTIM/OpenMC ``SolverUnit``
            pattern) merges into ``unit_block["solver_config"]`` and
            validates the merged result against ``unit_model``.
            ``"block"`` (CoolProp/IDAES hydraulic-unit pattern) merges into
            the top-level unit-block keys directly, because Pump/Valve/Pipes
            units store their configuration as top-level keys rather than
            under ``solver_config``.
    """

    engine: str
    provider_keys: set = field(default_factory=set)
    unit_keys: set = field(default_factory=set)
    unit_model: Optional[type] = None
    unit_merge_target: str = "solver_config"

    def allowed_unit_keys(self) -> set:
        if self.unit_model is not None:
            try:
                return set(self.unit_model.model_fields.keys())
            except AttributeError:  # pragma: no cover — not a Pydantic model
                pass
        return set(self.unit_keys)


@dataclass
class OverrideEntry:
    """One normalised override entry, before target/version scoping."""

    scope: str            # "provider" | "unit"
    declared_by: str      # provider/unit the block was declared on
    engine: str
    source: str           # block it came from ("overrides" / "<engine>_overrides")
    values: dict
    versions: list = field(default_factory=list)
    targets: list = field(default_factory=list)


@dataclass
class AppliedOverride:
    """One override entry applied during preparation (audit record)."""

    scope: str            # "provider" | "unit"
    owner: str            # provider/unit that was patched
    engine: str
    source: str           # block it came from ("overrides" / "<engine>_overrides")
    values: dict
    versions: list = field(default_factory=list)
    targets: list = field(default_factory=list)
    declared_by: str = ""

    def as_dict(self) -> dict:
        return {
            "scope": self.scope,
            "owner": self.owner,
            "declared_by": self.declared_by,
            "engine": self.engine,
            "source": self.source,
            "values": self.values,
            "versions": list(self.versions),
            "targets": list(self.targets),
        }


@dataclass
class VersionRecord:
    """Version provenance for one provider or unit."""

    engine: str
    pinned_version: Optional[str]
    resolved_version: Optional[str]

    def as_dict(self) -> dict:
        return {
            "engine": self.engine,
            "pinned_version": self.pinned_version,
            "resolved_version": self.resolved_version,
        }


class EngineConfigError(ValueError):
    """Raised for override/pin contract violations (unknown keys, bad targets,
    invalid specifiers, conflicting aliases, unsatisfied version pins)."""


@dataclass
class SharedPreparation:
    """Carrier shared between :func:`prepare_engine_config` and
    :func:`~processforge.providers.manager.build_provider_map`.

    Containerized providers are instantiated (and their ``/health`` probed for
    version resolution) during preparation; ``build_provider_map`` reuses the
    same instances so the worker is contacted once, not twice.
    """

    provider_instances: dict = field(default_factory=dict)
    engine_versions: dict = field(default_factory=dict)
    applied_overrides: list = field(default_factory=list)
    effective_config: Optional[dict] = None
    health: dict = field(default_factory=dict)

    @property
    def provider_engine_versions(self) -> dict:
        """Map of provider name -> resolved engine version string."""
        return {
            name: rec.get("resolved_version")
            for name, rec in self.engine_versions.get("providers", {}).items()
        }

    @property
    def resolved_versions(self) -> dict:
        """Map of provider name -> resolved engine version string."""
        return self.provider_engine_versions


# ---------------------------------------------------------------------------
# Dict/JSON helpers
# ---------------------------------------------------------------------------


def deep_merge(base: dict, overrides: dict) -> dict:
    """Recursively merge *overrides* into a copy of *base*."""
    out = dict(base)
    for key, value in (overrides or {}).items():
        if isinstance(value, dict) and isinstance(out.get(key), dict):
            out[key] = deep_merge(out[key], value)
        else:
            out[key] = value
    return out


def _normalize_pin(owner_kind: str, owner_name: str, block: dict) -> Optional[str]:
    """Return the version pin on *block*, enforcing alias consistency."""
    engine_version = block.get("engine_version")
    version = block.get("version")
    if (
        engine_version is not None
        and version is not None
        and engine_version != version
    ):
        raise EngineConfigError(
            f"{owner_kind} '{owner_name}' declares conflicting pins: "
            f"engine_version={engine_version!r} and version={version!r}. "
            "Use a single key ('engine_version' is canonical)."
        )
    pin = engine_version if engine_version is not None else version
    if pin is not None and not isinstance(pin, str):
        raise EngineConfigError(
            f"{owner_kind} '{owner_name}' has a non-string version pin: {pin!r}."
        )
    if pin is not None and not is_valid_version_spec(pin):
        raise EngineConfigError(
            f"{owner_kind} '{owner_name}' has an invalid PEP 440 version pin "
            f"'{pin}'."
        )
    return pin


def _normalize_block_value(
    owner_kind: str, owner_name: str, source: str, value: Any
) -> list:
    """Normalize one override block value into a list of scoped entries."""
    if isinstance(value, dict):
        # Flat map shorthand — one unscoped entry.
        if not value:
            raise EngineConfigError(
                f"{owner_kind} '{owner_name}': '{source}' must not be empty."
            )
        reserved_present = _RESERVED_ENTRY_KEYS & set(value)
        if reserved_present:
            raise EngineConfigError(
                f"{owner_kind} '{owner_name}': '{source}' flat-map shorthand "
                f"contains reserved scoped-entry key(s) "
                f"{sorted(reserved_present)}. These keys belong to the "
                "list-of-entries form; wrap the entry in a list, e.g. "
                f"'{source}': [{{\"values\": ..., \"versions\": [...], "
                "\"targets\": [...]}]."
            )
        return [{"values": value, "versions": [], "targets": []}]
    if isinstance(value, list):
        normalized = []
        for idx, entry in enumerate(value):
            if not isinstance(entry, dict):
                raise EngineConfigError(
                    f"{owner_kind} '{owner_name}': '{source}' entry #{idx} must "
                    "be an object with a 'values' map."
                )
            values = entry.get("values")
            if not isinstance(values, dict) or not values:
                raise EngineConfigError(
                    f"{owner_kind} '{owner_name}': '{source}' entry #{idx} is "
                    "missing a non-empty 'values' object."
                )
            versions = entry.get("versions", [])
            if isinstance(versions, str):
                versions = [versions]
            if not isinstance(versions, list) or not all(
                isinstance(v, str) for v in versions
            ):
                raise EngineConfigError(
                    f"{owner_kind} '{owner_name}': '{source}' entry #{idx} "
                    "'versions' must be a string or list of strings."
                )
            for spec in versions:
                if not is_valid_version_spec(spec):
                    raise EngineConfigError(
                        f"{owner_kind} '{owner_name}': '{source}' entry #{idx} "
                        f"has invalid PEP 440 version specifier '{spec}'."
                    )
            targets = entry.get("targets", [])
            if isinstance(targets, str):
                targets = [targets]
            if not isinstance(targets, list) or not all(
                isinstance(t, str) for t in targets
            ):
                raise EngineConfigError(
                    f"{owner_kind} '{owner_name}': '{source}' entry #{idx} "
                    "'targets' must be a string or list of strings."
                )
            if any(not t for t in targets):
                raise EngineConfigError(
                    f"{owner_kind} '{owner_name}': '{source}' entry #{idx} has "
                    "empty target(s)."
                )
            normalized.append(
                {"values": values, "versions": versions, "targets": targets}
            )
        return normalized
    raise EngineConfigError(
        f"{owner_kind} '{owner_name}': '{source}' must be an object (flat map "
        "shorthand) or a list of scoped entries."
    )


def _normalize_entries(
    owner_kind: str, owner_name: str, engine: Optional[str], block: dict
) -> tuple:
    """Collect normalized override entries and their source block names.

    Raises :class:`EngineConfigError` on:
    * both ``overrides`` and ``<engine>_overrides`` present on one owner;
    * an ``<other-engine>_overrides`` alias whose engine differs from *engine*
      (incompatible override target);
    * malformed entry shapes.
    """
    present = {k: v for k, v in block.items() if is_override_key(k)}
    if not present:
        return [], []

    if GENERIC_OVERRIDE_KEY in present and len(present) > 1:
        raise EngineConfigError(
            f"{owner_kind} '{owner_name}' declares both 'overrides' and "
            f"{sorted(k for k in present if k != GENERIC_OVERRIDE_KEY)} — "
            "use one override block per owner."
        )

    entries: list = []
    sources: list = []
    for source, value in present.items():
        if source != GENERIC_OVERRIDE_KEY:
            alias_engine = source[: -len(OVERRIDE_KEY_SUFFIX)]
            if engine is not None and alias_engine != engine:
                raise EngineConfigError(
                    f"{owner_kind} '{owner_name}' (engine '{engine}') declares "
                    f"'{source}', which targets engine '{alias_engine}' — "
                    "incompatible override target."
                )
        block_entries = _normalize_block_value(owner_kind, owner_name, source, value)
        entries.extend(block_entries)
        sources.extend([source] * len(block_entries))
    return entries, sources


# ---------------------------------------------------------------------------
# Owner / engine resolution
# ---------------------------------------------------------------------------


def _provider_type(block: dict) -> str:
    return str(block.get("type") or "")


def _unit_provider_name(
    unit_block: dict, providers: dict, config: dict
) -> Optional[str]:
    """Name of the provider that will execute a unit, or ``None``.

    Mirrors :meth:`ProviderMap.resolve`: explicit ``provider`` wins, then
    ``default_provider``, then CoolProp *when declared*.
    """
    ref = unit_block.get("provider")
    if ref is not None:
        return ref if ref in providers else None
    default = config.get("default_provider")
    if default in providers:
        return default
    if "coolprop" in providers:
        return "coolprop"
    return None


def _owner_engine(
    owner_kind: str, owner_name: str, block: dict, config: dict
) -> Optional[str]:
    """Engine type that executes *owner*, or ``None`` when unresolvable."""
    providers = config.get("providers", {}) or {}
    if owner_kind == "provider":
        return _provider_type(block) or None
    provider_name = _unit_provider_name(block, providers, config)
    if provider_name is None:
        return None
    return _provider_type(providers.get(provider_name, {})) or None


def _cls_override_spec(provider_cls: Optional[type]):
    """Call ``override_spec`` on a provider class (classmethod or instance)."""
    if provider_cls is None:
        return None
    factory = getattr(provider_cls, "override_spec", None)
    if factory is None:
        return None
    try:
        return factory()
    except TypeError:  # pragma: no cover — defensive
        return None


def _provider_spec(engine: str):
    """Return the :class:`OverrideSpec` for *engine* (or ``None``)."""
    if not engine:
        return None
    try:
        from .providers.registry import get_provider_class

        provider_cls = get_provider_class(engine)
    except (ValueError, ImportError):
        return None
    return _cls_override_spec(provider_cls)


# ---------------------------------------------------------------------------
# Entry collection
# ---------------------------------------------------------------------------


def _collect_entries(
    owner_kind: str,
    owners: dict,
    engine_of,
) -> tuple:
    """Collect :class:`OverrideEntry` objects for every owner.

    Returns ``(entries, errors)`` — malformed blocks are reported as errors
    instead of aborting the whole collection, so the static validator can
    report every problem at once.
    """
    entries: list = []
    errors: list = []
    label = "Provider" if owner_kind == "provider" else "Unit"
    for name, block in owners.items():
        engine = engine_of(name, block)
        try:
            normalized, sources = _normalize_entries(label, name, engine, block)
        except EngineConfigError as exc:
            errors.append(str(exc))
            continue
        for entry, source in zip(normalized, sources):
            entries.append(
                OverrideEntry(
                    scope=owner_kind,
                    declared_by=name,
                    engine=engine or "",
                    source=source,
                    values=entry["values"],
                    versions=entry["versions"],
                    targets=entry["targets"],
                )
            )
    return entries, errors


def _collect_all_entries(config: dict) -> tuple:
    """Collect provider-scope and unit-scope entries for *config*."""
    providers = config.get("providers", {}) or {}
    units = config.get("units", {}) or {}

    provider_entries, provider_errors = _collect_entries(
        "provider",
        providers,
        lambda name, block: _provider_type(block) or None,
    )
    unit_entries, unit_errors = _collect_entries(
        "unit",
        units,
        lambda name, block: _owner_engine("unit", name, block, config),
    )
    return (
        provider_entries + unit_entries,
        provider_errors + unit_errors,
    )


# ---------------------------------------------------------------------------
# Target matching / validation
# ---------------------------------------------------------------------------


def _target_matches(
    entry: OverrideEntry,
    owner_kind: str,
    owner_name: str,
    engine: str,
) -> bool:
    """Return True when *entry* applies to the given owner.

    Scopes are disjoint: provider-scope entries only ever target providers,
    unit-scope entries only ever target units.
    """
    if not entry.targets:
        # Unscoped entries apply to the owner that declared them.
        return entry.declared_by == owner_name

    for target in entry.targets:
        if target.startswith("engine:"):
            if target[len("engine:"):] == engine:
                return True
        elif target.startswith("unit:"):
            if owner_kind == "unit" and target[len("unit:"):] == owner_name:
                return True
        elif target.startswith("provider:"):
            if owner_kind == "provider" and target[len("provider:"):] == owner_name:
                return True
        elif target == owner_name:
            return True
    return False


def _owner_engine_of_target(scope: str, name: str, config: dict) -> Optional[str]:
    """Engine that executes a named provider/unit target (or ``None``)."""
    if scope == "unit":
        block = (config.get("units", {}) or {}).get(name)
        if block is None:
            return None
        return _owner_engine("unit", name, block, config)
    block = (config.get("providers", {}) or {}).get(name)
    return _provider_type(block) or None if block is not None else None


def _check_target_compatibility(
    entry: OverrideEntry, target: str, target_engine: Optional[str]
) -> None:
    """Reject targets that cannot be patched by this engine's override values."""
    if not entry.engine or not target_engine:
        return
    if entry.engine != target_engine:
        label = "Provider" if entry.scope == "provider" else "Unit"
        raise EngineConfigError(
            f"{label} '{entry.declared_by}': override target '{target}' resolves "
            f"to engine '{target_engine}', but this override block applies to "
            f"engine '{entry.engine}' — incompatible override target."
        )


def _check_targets(entry: OverrideEntry, config: dict) -> None:
    """Fail fast on unknown, malformed, or incompatible override targets."""
    units = config.get("units", {}) or {}
    providers = config.get("providers", {}) or {}
    engines = {_provider_type(p) for p in providers.values() if _provider_type(p)}
    scope = entry.scope
    label = "Provider" if scope == "provider" else "Unit"

    for target in entry.targets:
        if target.startswith("unit:"):
            name = target[len("unit:"):]
            if scope != "unit":
                raise EngineConfigError(
                    f"{label} '{entry.declared_by}': override target '{target}' "
                    "is incompatible with provider scope — a provider override "
                    "can only target providers (use 'provider:<name>', "
                    "'engine:<type>' or a bare provider name)."
                )
            if name not in units:
                raise EngineConfigError(
                    f"{label} '{entry.declared_by}': override target '{target}' "
                    f"references unknown unit. Known units: {sorted(units)}"
                )
            _check_target_compatibility(
                entry, target, _owner_engine_of_target("unit", name, config)
            )
        elif target.startswith("provider:"):
            name = target[len("provider:"):]
            if scope != "provider":
                raise EngineConfigError(
                    f"{label} '{entry.declared_by}': override target '{target}' "
                    "is incompatible with unit scope — a unit override can only "
                    "target units (use 'unit:<name>', 'engine:<type>' or a bare "
                    "unit name)."
                )
            if name not in providers:
                raise EngineConfigError(
                    f"{label} '{entry.declared_by}': override target '{target}' "
                    f"references unknown provider. "
                    f"Known providers: {sorted(providers)}"
                )
            _check_target_compatibility(
                entry, target, _owner_engine_of_target("provider", name, config)
            )
        elif target.startswith("engine:"):
            name = target[len("engine:"):]
            if name not in engines:
                raise EngineConfigError(
                    f"{label} '{entry.declared_by}': override target '{target}' "
                    "references engine not declared in 'providers'. "
                    f"Declared engines: {sorted(engines)}"
                )
            _check_target_compatibility(entry, target, name)
        elif scope == "unit" and target not in units:
            raise EngineConfigError(
                f"{label} '{entry.declared_by}': incompatible override target "
                f"'{target}' (bare names on units must name a unit)."
            )
        elif scope == "provider" and target not in providers:
            raise EngineConfigError(
                f"{label} '{entry.declared_by}': incompatible override target "
                f"'{target}' (bare names on providers must name a provider)."
            )
        else:
            _check_target_compatibility(
                entry, target, _owner_engine_of_target(scope, target, config)
            )


# ---------------------------------------------------------------------------
# Static validation (no provider runtimes contacted)
# ---------------------------------------------------------------------------


def validate_engine_overrides(config: dict) -> list:
    """Return human-readable errors for static override/pin violations.

    Used by the flowsheet validator so ``pf validate`` / ``pf plan`` catch bad
    blocks (unknown keys, bad targets, conflicting aliases, invalid
    specifiers) before any provider runtime is contacted.  Runtime-dependent
    checks (pin vs resolved version) happen in :func:`prepare_engine_config`.
    """
    errors: list = []
    providers = config.get("providers", {}) or {}
    units = config.get("units", {}) or {}

    for name, block in providers.items():
        try:
            _normalize_pin("Provider", name, block)
        except EngineConfigError as exc:
            errors.append(str(exc))
    for name, block in units.items():
        try:
            _normalize_pin("Unit", name, block)
        except EngineConfigError as exc:
            errors.append(str(exc))

    entries, collect_errors = _collect_all_entries(config)
    errors.extend(collect_errors)

    # An override needs an engine to validate its keys against.  Units only
    # resolve an engine when they name a declared provider (or a default one).
    resolved_entries: list = []
    for entry in entries:
        if not entry.engine:
            label = "Provider" if entry.scope == "provider" else "Unit"
            errors.append(
                f"{label} '{entry.declared_by}' declares inline overrides but no "
                "provider could be resolved for it (declare 'provider' on the "
                "unit or set 'default_provider')."
            )
            continue
        resolved_entries.append(entry)

    for entry in resolved_entries:
        try:
            _check_targets(entry, config)
        except EngineConfigError as exc:
            errors.append(str(exc))

    for entry in resolved_entries:
        label = "Provider" if entry.scope == "provider" else "Unit"
        spec = _provider_spec(entry.engine)
        if spec is None:
            errors.append(
                f"{label} '{entry.declared_by}': engine '{entry.engine}' does "
                "not support inline overrides."
            )
            continue
        if entry.scope == "provider":
            allowed = set(spec.provider_keys)
        else:
            allowed = spec.allowed_unit_keys()
            if not allowed:
                errors.append(
                    f"{label} '{entry.declared_by}': engine '{entry.engine}' does "
                    "not support inline unit overrides."
                )
                continue
        for key in entry.values:
            if key in PROTECTED_PROVIDER_KEYS:
                errors.append(
                    f"{label} '{entry.declared_by}': override key '{key}' is a "
                    "deployment key and cannot be overridden."
                )
            elif key not in allowed:
                errors.append(
                    f"{label} '{entry.declared_by}': unknown {entry.scope}-scope "
                    f"override key '{key}' for engine '{entry.engine}'. "
                    f"Allowed keys: {sorted(allowed)}"
                )
    return errors


# ---------------------------------------------------------------------------
# Preparation (runtime)
# ---------------------------------------------------------------------------


def _validate_override_keys(
    owner_kind: str,
    owner_name: str,
    engine: str,
    allowed: Iterable[str],
    values: dict,
) -> None:
    scope = owner_kind.lower()
    allowed_set = set(allowed) - PROTECTED_PROVIDER_KEYS
    for key in values:
        if key in PROTECTED_PROVIDER_KEYS:
            raise EngineConfigError(
                f"{owner_kind} '{owner_name}': override key '{key}' is a "
                "deployment key and cannot be overridden."
            )
        if key not in allowed_set:
            raise EngineConfigError(
                f"{owner_kind} '{owner_name}': unknown {scope}-scope override "
                f"key '{key}' for engine '{engine}'. "
                f"Allowed keys: {sorted(allowed_set)}"
            )


def _validate_unit_override_values(
    owner_name: str,
    engine: str,
    unit_model,
    base_cfg: dict,
    merged_cfg: dict,
    override_keys: set,
) -> None:
    """Validate the merged unit engine configuration against the engine model.

    The override is a *patch*: only the merged result must satisfy the
    engine's model.  When the base configuration is already incomplete the
    errors that do not touch an overridden key are ignored (they are not
    caused by the override).
    """
    if unit_model is None:
        return

    base_valid = True
    try:
        unit_model.model_validate(base_cfg)
    except Exception:  # noqa: BLE001 — base completeness is not our concern
        base_valid = False

    try:
        unit_model.model_validate(merged_cfg)
    except Exception as exc:  # noqa: BLE001 — pydantic ValidationError
        errors = getattr(exc, "errors", None)
        if callable(errors) and not base_valid:
            relevant = [
                err
                for err in errors()
                if err.get("loc") and err["loc"][0] in override_keys
            ]
            if not relevant:
                return
        raise EngineConfigError(
            f"Unit '{owner_name}': override values failed "
            f"{unit_model.__name__} validation for engine '{engine}': {exc}"
        ) from exc


def _strip_control_keys(block: dict, owner_kind: str, owner_name: str) -> None:
    """Remove override control blocks; normalise the version pin alias.

    The canonical ``engine_version`` pin is *kept* in the effective
    configuration (it is part of the simulation intent and is recorded in the
    run provenance); the ``version`` alias is dropped.
    """
    pin = None
    try:
        pin = _normalize_pin(owner_kind, owner_name, block)
    except EngineConfigError:
        pin = block.get("engine_version") or block.get("version")
    block.pop("version", None)
    if pin is not None:
        block["engine_version"] = pin
    for key in [k for k in block if is_override_key(k)]:
        block.pop(key, None)


def prepare_engine_config(
    config: dict,
    health_max_attempts: int = 6,
    health_retry_delay: float = 5.0,
) -> tuple:
    """Resolve versions, validate and apply inline overrides.

    Args:
        config: Validated flowsheet configuration dict (not mutated).
        health_max_attempts: Container ``/health`` poll attempts.
        health_retry_delay: Seconds between health polls.

    Returns:
        ``(effective_config, shared)`` where *shared* is a
        :class:`SharedPreparation` carrying proven container instances,
        ``engine_versions`` provenance, and the applied-override audit trail.

    Raises:
        EngineConfigError: On any contract violation (unknown key, bad target,
            incompatible alias, unsatisfied pin).
        ProviderNotAvailableError: When a containerized provider is
            unreachable.
    """
    from .providers.errors import ProviderError
    from .providers.registry import get_provider_class, is_containerized

    effective = deepcopy(config)
    providers = effective.get("providers", {}) or {}
    units = effective.get("units", {}) or {}

    applied: list = []
    provider_records: dict = {}
    unit_records: dict = {}
    instances: dict = {}
    resolved_versions: dict = {}
    health_payloads: dict = {}
    provider_engines: dict = {
        name: _provider_type(block) for name, block in providers.items()
    }

    # ------------------------------------------------------------------
    # Phase A: collect + statically validate the override blocks.
    # ------------------------------------------------------------------
    entries, collect_errors = _collect_all_entries(effective)
    if collect_errors:
        raise EngineConfigError("\n".join(collect_errors))

    provider_entries = [e for e in entries if e.scope == "provider"]
    unit_entries = [e for e in entries if e.scope == "unit"]

    for entry in entries:
        _check_targets(entry, effective)

    # ------------------------------------------------------------------
    # Phase B: instantiate container clients, resolve runtime versions, pins.
    # ------------------------------------------------------------------
    for name, block in providers.items():
        engine = provider_engines.get(name, "")
        pin = _normalize_pin("Provider", name, block)

        try:
            provider_cls = get_provider_class(engine) if engine else None
        except (ValueError, ImportError):
            provider_cls = None  # availability checks elsewhere own this

        instance = None
        if provider_cls is not None and is_containerized(engine):
            from .providers.container_client import ContainerProviderClient

            instance = ContainerProviderClient(engine)
            instance.configure_health_retries(health_max_attempts, health_retry_delay)
            # Use the *configured* service URL (if any) for the version probe.
            instance.configure_url(block.get("url"))
        instances[name] = instance

        resolved: Optional[str] = None
        if instance is not None:
            try:
                resolved = instance.resolve_engine_version()
            except ProviderError:
                # Unreachable / unusable worker — availability is reported by
                # the provider layer, not as an override-contract violation.
                raise
            except Exception as exc:  # noqa: BLE001
                raise EngineConfigError(
                    f"Provider '{name}' (engine '{engine}'): unable to resolve "
                    f"runtime engine version: {exc}"
                ) from exc
            health_payloads[name] = dict(instance.health_payload or {})
        elif engine:
            resolved = resolve_engine_version(engine)
        resolved_versions[name] = resolved

        if pin is not None and not version_matches(resolved, pin):
            hint = (
                "Update the flowsheet pin or the provider runtime."
                if resolved
                else "The engine runtime could not be contacted or reports no "
                "version (check that the provider container is running)."
            )
            raise EngineConfigError(
                f"Provider '{name}': engine '{engine}' version pin '{pin}' is "
                f"not satisfied by resolved version '{resolved or 'unknown'}'. "
                + hint
            )

        provider_records[name] = VersionRecord(
            engine=engine, pinned_version=pin, resolved_version=resolved
        )

    # ------------------------------------------------------------------
    # Phase C: unit pins (resolved against the unit's provider engine).
    # ------------------------------------------------------------------
    unit_providers: dict = {}
    unit_engines: dict = {}
    for unit_name, block in units.items():
        pin = _normalize_pin("Unit", unit_name, block)
        provider_name = _unit_provider_name(block, providers, effective)
        engine = provider_engines.get(provider_name, "") if provider_name else ""
        resolved = resolved_versions.get(provider_name) if provider_name else None
        unit_providers[unit_name] = provider_name
        unit_engines[unit_name] = engine

        has_overrides = any(is_override_key(k) for k in block)
        if provider_name is None and (pin is not None or has_overrides):
            raise EngineConfigError(
                f"Unit '{unit_name}' declares engine pins/overrides but no "
                "provider could be resolved for it (declare the provider or "
                "set 'default_provider')."
            )

        if pin is not None and not version_matches(resolved, pin):
            raise EngineConfigError(
                f"Unit '{unit_name}': engine '{engine}' version pin '{pin}' is "
                f"not satisfied by resolved version '{resolved or 'unknown'}'. "
                "Update the flowsheet pin or the provider runtime."
            )
        if provider_name is not None:
            unit_records[unit_name] = VersionRecord(
                engine=engine, pinned_version=pin, resolved_version=resolved
            )

    # ------------------------------------------------------------------
    # Phase D: apply provider-scoped overrides -> effective provider config.
    # ------------------------------------------------------------------
    for name, block in providers.items():
        engine = provider_engines.get(name, "")
        resolved = resolved_versions.get(name)
        applicable = [
            e
            for e in provider_entries
            if _target_matches(e, "provider", name, engine)
            and (
                not e.versions
                or version_matches_any(resolved, e.versions)
            )
        ]
        if not applicable:
            continue

        spec = _provider_spec(engine)
        if spec is None:
            raise EngineConfigError(
                f"Provider '{name}': engine '{engine}' does not support inline "
                "overrides."
            )

        merged_values: dict = {}
        for entry in applicable:
            _validate_override_keys(
                "Provider", name, engine, spec.provider_keys, entry.values
            )
            merged_values = deep_merge(merged_values, entry.values)
            applied.append(
                AppliedOverride(
                    scope="provider",
                    owner=name,
                    declared_by=entry.declared_by,
                    engine=engine,
                    source=entry.source,
                    values=entry.values,
                    versions=entry.versions,
                    targets=entry.targets,
                )
            )

        if merged_values:
            bad = sorted(PROTECTED_PROVIDER_KEYS & set(merged_values))
            if bad:
                raise EngineConfigError(
                    f"Provider '{name}': override keys {bad} are deployment "
                    "keys and cannot be overridden."
                )
            effective["providers"][name] = deep_merge(
                effective["providers"][name], merged_values
            )

    # ------------------------------------------------------------------
    # Phase E: apply unit-scoped overrides -> solver_config.
    # ------------------------------------------------------------------
    for unit_name, block in units.items():
        engine = unit_engines.get(unit_name, "")
        provider_name = unit_providers.get(unit_name)
        resolved = resolved_versions.get(provider_name) if provider_name else None
        applicable = [
            e
            for e in unit_entries
            if _target_matches(e, "unit", unit_name, engine)
            and (
                not e.versions
                or version_matches_any(resolved, e.versions)
            )
        ]
        if not applicable:
            continue

        spec = _provider_spec(engine)
        if spec is None or not spec.allowed_unit_keys():
            raise EngineConfigError(
                f"Unit '{unit_name}': engine '{engine}' does not support "
                "inline unit overrides."
            )

        unit_allowed = spec.allowed_unit_keys()
        merged_values: dict = {}
        for entry in applicable:
            _validate_override_keys(
                "Unit", unit_name, engine, unit_allowed, entry.values
            )
            merged_values = deep_merge(merged_values, entry.values)
            applied.append(
                AppliedOverride(
                    scope="unit",
                    owner=unit_name,
                    declared_by=entry.declared_by,
                    engine=engine,
                    source=entry.source,
                    values=entry.values,
                    versions=entry.versions,
                    targets=entry.targets,
                )
            )

        if merged_values:
            unit_block = effective["units"][unit_name]
            if spec.unit_merge_target == "block":
                # CoolProp/IDAES hydraulic units store their configuration as
                # top-level unit-block keys (delta_p, efficiency, …) rather
                # than under ``solver_config`` — merge directly into the
                # block so the override is visible to ``_build_unit``.
                for key, value in merged_values.items():
                    unit_block[key] = value
            elif spec.unit_merge_target == "solver_config":
                # SolverUnit pattern (FESTIM/OpenMC): merge into
                # ``solver_config`` and validate the merged result against
                # the engine's unit model.
                base_cfg = dict(unit_block.get("solver_config", {}) or {})
                merged_cfg = deep_merge(base_cfg, merged_values)
                _validate_unit_override_values(
                    unit_name,
                    engine,
                    spec.unit_model,
                    base_cfg,
                    merged_cfg,
                    set(merged_values),
                )
                unit_block["solver_config"] = merged_cfg
            else:
                raise EngineConfigError(
                    f"Unit '{unit_name}': engine '{engine}' has unknown unit_merge_target "
                    f"'{spec.unit_merge_target}' (expected 'solver_config' or 'block')."
                )

    # ------------------------------------------------------------------
    # Phase F: strip control keys + normalise aliases.
    # ------------------------------------------------------------------
    for name, block in effective.get("providers", {}).items():
        _strip_control_keys(block, "Provider", name)
    for name, block in effective.get("units", {}).items():
        _strip_control_keys(block, "Unit", name)

    engine_versions = {
        "providers": {n: r.as_dict() for n, r in provider_records.items()},
        "units": {n: r.as_dict() for n, r in unit_records.items()},
    }
    shared = SharedPreparation(
        provider_instances=instances,
        engine_versions=engine_versions,
        applied_overrides=[a.as_dict() for a in applied],
        effective_config=effective,
        health=health_payloads,
    )
    return effective, shared


def ensure_prepared(
    config: dict, prepared: Optional[SharedPreparation] = None
) -> tuple:
    """Return ``(effective_config, shared)``, preparing *config* if needed.

    Lets the runner prepare once and hand the result to ``Flowsheet`` /
    ``EOFlowsheet`` so the container ``/health`` endpoint is contacted once.
    """
    if prepared is not None and prepared.effective_config is not None:
        return prepared.effective_config, prepared
    return prepare_engine_config(config)
