"""Engine version resolution for local (Python-backed) providers.

Docker-backed providers (``openmc``, ``festim``) resolve their engine version
from the container runtime — the worker's ``/health`` endpoint reports it
(see :mod:`processforge.api.serve`).  Python-backed providers (``coolprop``,
``idaes``) resolve the *installed* package version here, via
``importlib.metadata`` with a module-attribute fallback.

Also hosts the PEP 440 comparison helpers shared by the engine-config
preparation layer (:mod:`processforge.engine_config`) for version pins and
override version scoping.
"""
from __future__ import annotations

from importlib.metadata import PackageNotFoundError, version as _dist_version
from typing import Optional

from loguru import logger
from packaging.specifiers import InvalidSpecifier, SpecifierSet
from packaging.version import InvalidVersion, Version

#: Package (distribution) names used by ``importlib.metadata.version()`` for
#: each engine that can run locally.  Kept in one place so a renamed
#: distribution only requires a single edit.
_ENGINE_DISTRIBUTIONS: dict[str, str] = {
    "coolprop": "CoolProp",
    "idaes": "idaes-pse",
    "openmc": "openmc",
    "festim": "festim",
}

#: Importable module (and attribute) probed when the distribution metadata is
#: missing (e.g. conda-installed engines without pip metadata).
_ENGINE_MODULE_ATTRS: dict[str, tuple[str, str]] = {
    "coolprop": ("CoolProp", "__version__"),
    "idaes": ("idaes", "__version__"),
    "openmc": ("openmc", "__version__"),
    "festim": ("festim", "__version__"),
}


def resolve_engine_version(engine: str) -> Optional[str]:
    """Return the installed version of *engine*, or ``None`` if unresolvable.

    Resolution order:
    1. ``importlib.metadata.version(<distribution>)``;
    2. the engine module's ``__version__`` attribute.

    Never raises for a missing backend — callers decide whether an
    unresolvable version is fatal (it is when a version pin or a version-scoped
    override is present).
    """
    dist = _ENGINE_DISTRIBUTIONS.get(engine)
    if dist is not None:
        try:
            return _dist_version(dist)
        except PackageNotFoundError:
            pass

    mod_attr = _ENGINE_MODULE_ATTRS.get(engine)
    if mod_attr is not None:
        import importlib

        module_name, attr = mod_attr
        try:
            module = importlib.import_module(module_name)
        except Exception:  # noqa: BLE001 — backend not installed; report later
            return None
        value = getattr(module, attr, None)
        if isinstance(value, str) and value:
            return value
    return None


def is_valid_version_spec(spec: str) -> bool:
    """Return True when *spec* parses as a PEP 440 specifier set.

    A bare version string (``"0.15.3"``) is treated as an exact ``==`` pin by
    :func:`version_matches` and therefore counts as valid here.
    """
    candidate = spec.strip()
    if not candidate:
        return False
    if _looks_like_bare_version(candidate):
        return is_pep440_version(candidate)
    try:
        SpecifierSet(candidate)
    except InvalidSpecifier:
        return False
    return True


def _looks_like_bare_version(spec: str) -> bool:
    """True when *spec* has no comparison operator prefix (e.g. ``0.15.3``)."""
    for prefix in ("==", "!=", "<=", ">=", "<", ">", "~=", "==="):
        if spec.startswith(prefix):
            return False
    return True


def is_pep440_version(text: str) -> bool:
    """Return True when *text* parses as a PEP 440 version."""
    try:
        Version(text)
    except InvalidVersion:
        return False
    return True


def version_matches(resolved: Optional[str], spec: str) -> bool:
    """Check a resolved version string against one PEP 440 specifier string.

    * ``None`` resolved version never matches (the caller raises).
    * A bare version (no operator) matches exactly (``==``).
    * An operator string is parsed as a :class:`~packaging.specifiers.SpecifierSet`
      (comma-separated constraints are AND-ed).
    """
    if resolved is None:
        return False
    candidate = spec.strip()
    try:
        resolved_v = Version(resolved)
    except InvalidVersion:
        logger.warning(
            f"Resolved engine version '{resolved}' is not PEP 440 — "
            f"falling back to limited string comparison for spec '{spec}'."
        )
        # Without a PEP 440 version we can only safely handle equality/inequality pins.
        if "," in candidate:
            return False
        if _looks_like_bare_version(candidate):
            return resolved == candidate
        if candidate.startswith(("==", "===")):
            op = "===" if candidate.startswith("===") else "=="
            return resolved == candidate[len(op) :].strip()
        if candidate.startswith("!="):
            return resolved != candidate[len("!=") :].strip()
        return False

    if _looks_like_bare_version(candidate):
        try:
            return resolved_v == Version(candidate)
        except InvalidVersion:
            return False
    try:
        return resolved_v in SpecifierSet(candidate)
    except InvalidSpecifier:
        return False


def version_matches_any(resolved: Optional[str], specs: list[str]) -> bool:
    """True when *resolved* satisfies at least one specifier in *specs*."""
    return any(version_matches(resolved, spec) for spec in specs)
