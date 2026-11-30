"""Shared CLI helpers — provider checks, state loading, metadata, divergence reports."""

from __future__ import annotations

import datetime
import hashlib
import importlib.util
import json
import os
import urllib.error
import urllib.request
from typing import TYPE_CHECKING, Any

from loguru import logger

from .. import __version__ as _pf_version
from ..utils.validate_flowsheet import validate_flowsheet
from ..persistence.archive import ProcessStateArchive

if TYPE_CHECKING:
    from ..state import SnapshotState


# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------

def output_root() -> str:
    """Root directory for run outputs (zarr, provider artifacts).

    Defaults to ``outputs`` for local runs; the Docker image sets
    ``PROCESSFORGE_OUTPUT_DIR=/data`` so outputs land on the mounted volume.
    """
    return os.environ.get("PROCESSFORGE_OUTPUT_DIR", "outputs")


def flowsheet_basename(path: str) -> str:
    return os.path.splitext(os.path.basename(path))[0]


def require_existing_file(path: str, label: str = "Flowsheet file") -> None:
    """Fail fast with a consistent message when an input path is missing."""
    if not os.path.exists(path):
        logger.error(f"{label} '{path}' not found.")
        raise SystemExit(1)


# ---------------------------------------------------------------------------
# Flowsheet validation
# ---------------------------------------------------------------------------

def validate_runtime_flowsheet(path: str) -> dict:
    """Validate flowsheet config and attach source path for runtime providers."""
    try:
        config = validate_flowsheet(path)
    except Exception as e:
        logger.error(f"Failed to validate flowsheet file '{path}': {e}")
        logger.debug("Validation traceback:", exc_info=True)
        raise SystemExit(1)

    # Added after schema validation so additionalProperties:false doesn't reject it.
    config["_config_path"] = path
    return config


def validate_snapshot_config(state: "SnapshotState", base_name: str) -> None:
    """Warn if a loaded snapshot config has missing required fields."""
    from ..types import FlowsheetConfig

    snap_cfg = state.config
    try:
        FlowsheetConfig.from_dict(snap_cfg)
    except (TypeError, KeyError) as exc:
        logger.warning(
            f"Snapshot '{state.snapshot_id}' for '{base_name}' has an "
            f"incompatible config schema: {exc}. "
            f"Delete 'outputs/{base_name}.pfstate' and re-run to create a "
            f"fresh snapshot."
        )


# ---------------------------------------------------------------------------
# Metadata
# ---------------------------------------------------------------------------

def build_run_metadata(
    config: dict,
    solver_tol: float,
    solver_max_iter: int,
    backend: str,
    engine_versions: dict | None = None,
    cross_sections: dict | None = None,
) -> dict:
    """Build run metadata for checkpoint storage.

    ``engine_versions`` records the resolved engine versions for every
    provider/unit; it lets :meth:`ProcessStateArchive.validate_metadata`
    surface engine drift between runs (a container/package upgrade invalidates
    a warm start just like a changed flowsheet does).

    ``cross_sections`` records per-unit cross-section library provenance for
    engines that resolve one (OpenMC).  Values may be
    :class:`~processforge.types.CrossSectionsStatus` instances or their dumped
    dicts; they are normalised to JSON-serialisable dicts here.  The result is
    compared by :meth:`ProcessStateArchive.validate_metadata`, so a changed
    library invalidates a warm start just like a changed engine version.
    """
    config_bytes = json.dumps(config, sort_keys=True).encode("utf-8")
    flowsheet_hash = hashlib.sha256(config_bytes).hexdigest()[:16]
    metadata = {
        "version": _pf_version,
        "flowsheet_hash": flowsheet_hash,
        "solver_settings": {
            "tol": solver_tol,
            "max_iter": solver_max_iter,
            "backend": backend,
        },
    }
    if engine_versions:
        metadata["engine_versions"] = engine_versions
    if cross_sections:
        from ..types import CrossSectionsStatus

        normalised: dict = {}
        for name, meta in cross_sections.items():
            if isinstance(meta, CrossSectionsStatus):
                normalised[name] = meta.model_dump()
            elif isinstance(meta, dict):
                normalised[name] = CrossSectionsStatus.model_validate(meta).model_dump()
        if normalised:
            metadata["cross_sections"] = normalised
    return metadata


def display_backend(config: dict, eo_backend: str) -> str:
    """Resolve the backend label shown in run/apply summaries.

    When a flowsheet delegates its computation to one or more providers
    (e.g. ``openmc``, ``cantera``), the provider type is the engine that
    actually ran the simulation — report that rather than the EO solver
    backend (which is a no-op for provider-driven flowsheets).  Falls back
    to the EO solver backend when no providers are declared.
    """
    provider_types = sorted(
        {p.get("type") for p in config.get("providers", {}).values() if p.get("type")}
    )
    if provider_types:
        return "+".join(provider_types)
    return eo_backend


def extract_providers(flowsheet_path: str) -> dict:
    """Read flowsheet JSON and return the raw providers dict."""
    try:
        with open(flowsheet_path, "r", encoding="utf-8") as f:
            config = json.load(f)
    except (json.JSONDecodeError, OSError) as e:
        logger.error(f"Failed to read flowsheet '{flowsheet_path}': {e}")
        raise SystemExit(1)
    providers = config.get("providers", {})
    if not providers:
        logger.warning(f"No providers declared in '{flowsheet_path}'.")
    return providers


# ---------------------------------------------------------------------------
# State management
# ---------------------------------------------------------------------------

def load_state_manager(outputs_dir: str, base_name: str) -> tuple[ProcessStateArchive, "SnapshotState | None"]:
    """Create a ProcessStateArchive and load the snapshot (if it exists)."""
    archive_path = os.path.join(outputs_dir, f"{base_name}.pfarchive")
    archive = ProcessStateArchive(archive_path)
    state = archive.load_snapshot()
    return archive, state


# ---------------------------------------------------------------------------
# Provider checking
# ---------------------------------------------------------------------------

# Retry/poll settings for containerized provider health checks. A container
# spun up by ``pf init`` may take a few seconds to become ready; poll rather
# than failing immediately so ``pf run`` waits for readiness with visible text.
HEALTH_MAX_ATTEMPTS = 6
HEALTH_RETRY_DELAY = 5  # seconds between attempts


def is_local_provider_url(url: str | None) -> bool:
    """Return True if *url* points at a locally-managed provider.

    A provider is considered local — and thus a candidate for ``pf init`` to
    generate docker-compose and pull its image — when it has no explicit URL
    or its URL points at localhost / 127.0.0.1 / 0.0.0.0. Any other URL is
    treated as an externally-managed (cloud / remote) provider that
    ``pf init`` must not try to spin up or pull an image for.
    """
    if not url:
        return True
    lowered = url.lower()
    return any(token in lowered for token in ("localhost", "127.0.0.1", "0.0.0.0"))


def _resolve_provider_url(cfg: dict, ptype: str) -> str:
    """Build the provider URL, falling back to the default port."""
    from ..providers.registry import get_provider_default_port

    url = cfg.get("url")
    if not url:
        port = get_provider_default_port(ptype) or 9000
        url = f"http://localhost:{port}"
    return url


def _ping_provider_health(url: str, timeout: int = 5) -> tuple[bool, "dict | str"]:
    """GET ``{url}/health`` and return ``(ok, payload_or_error)``.

    Returns the parsed JSON health payload on success, or the error string on
    failure (unreachable service, timeout, or non-JSON response).
    """
    try:
        with urllib.request.urlopen(f"{url.rstrip('/')}/health", timeout=timeout) as resp:
            return True, json.loads(resp.read().decode())
    except (urllib.error.URLError, OSError, TimeoutError, ValueError) as exc:
        return False, str(exc)


def _check_container_provider(
    name: str,
    ptype: str,
    url: str,
    flowsheet_path: str,
    *,
    fail_fast: bool,
    errors: list[str],
) -> None:
    """Probe a containerized provider's ``/health`` endpoint with a retry/poll.

    Polls up to ``HEALTH_MAX_ATTEMPTS`` times (``HEALTH_RETRY_DELAY`` apart) so a
    container that is still booting after ``pf init`` gets a chance to become
    ready before we give up. Logs a visible ``[OK]``/``[ERR]`` line (matching the
    ``pf plan`` convention) so ``pf run`` never silently waits.
    """
    import time

    ok, info = False, "not probed"
    for attempt in range(1, HEALTH_MAX_ATTEMPTS + 1):
        ok, info = _ping_provider_health(url, timeout=5)
        if ok:
            break
        if attempt < HEALTH_MAX_ATTEMPTS:
            logger.info(
                f"  Waiting for '{name}' container to become healthy at {url}… "
                f"(attempt {attempt}/{HEALTH_MAX_ATTEMPTS})"
            )
            time.sleep(HEALTH_RETRY_DELAY)

    if ok:
        payload = info if isinstance(info, dict) else {}
        status = payload.get("status", "?")
        provider_type = payload.get("provider_type", "?")
        logger.info(
            f"  [OK] {name} [{ptype}] {url} — status={status} provider_type={provider_type}"
        )
        return

    msg = (
        f"  [ERR] {name} [{ptype}] {url} — unreachable after "
        f"{HEALTH_MAX_ATTEMPTS} attempt(s): {info}. "
        f"Run: pf init {flowsheet_path}"
    )
    logger.error(msg)
    if fail_fast:
        raise SystemExit(1)
    errors.append(f"Provider '{name}' unreachable at {url}: {info}")


def _check_pip_provider(
    name: str,
    ptype: str,
    flowsheet_path: str,
    *,
    fail_fast: bool,
    errors: list[str],
) -> None:
    """Verify a pip-installable provider's module is importable."""
    from ..providers.registry import _PROVIDER_CATALOG

    catalog = _PROVIDER_CATALOG.get(ptype)
    module = catalog.module if catalog else ""
    try:
        importlib.util.find_spec(module)
        logger.info(f"  [OK] {name} [{ptype}] (pip — importable)")
    except (ModuleNotFoundError, ValueError):
        dep = catalog.optional_dep if catalog else None
        hint = f"pip install 'processforge[{dep}]'" if dep else "built-in"
        msg = (
            f"  [WARN] {name} [{ptype}] — not installed. "
            f"Run: pf init {flowsheet_path}  (install with: {hint})"
        )
        logger.warning(msg)
        if fail_fast:
            raise SystemExit(1)
        errors.append(f"Provider '{name}' not installed ({hint})")


def check_providers(
    config: dict,
    flowsheet_path: str,
    *,
    fail_fast: bool = True,
    verbose: bool = False,
) -> None:
    """Verify all declared providers are reachable or importable.

    For containerized providers this pings the container's ``/health`` endpoint
    (with a short retry/poll so a still-booting container can become ready) and
    logs a visible ``[OK]``/``[ERR]`` line — so ``pf run`` shows a clear health
    check instead of silently waiting. Pip-installable providers are checked for
    importability and reported the same way.

    Parameters
    ----------
    fail_fast:
        If ``True`` (default), raise ``SystemExit`` on the first failure.
        If ``False``, accumulate errors and raise once at the end.
    verbose:
        Accepted for compatibility; the health check is always logged.
    """
    from ..providers.registry import is_containerized

    providers = config.get("providers", {})
    errors: list[str] = []

    if providers:
        logger.info("=== Provider / Container Health ===")

    for name, cfg in providers.items():
        ptype = cfg.get("type", "")
        if is_containerized(ptype):
            url = _resolve_provider_url(cfg, ptype)
            _check_container_provider(
                name, ptype, url, flowsheet_path,
                fail_fast=fail_fast, errors=errors,
            )
        else:
            _check_pip_provider(
                name, ptype, flowsheet_path,
                fail_fast=fail_fast, errors=errors,
            )

    if errors:
        raise SystemExit(1)


# ---------------------------------------------------------------------------
# Divergence reports
# ---------------------------------------------------------------------------

def log_residual_breakdown(fs: Any) -> list[dict]:
    """Log the top residual violators from a failed solve and return the breakdown."""
    breakdown = getattr(fs, "residual_breakdown", [])
    if breakdown:
        logger.error("Top residual violators:")
        for entry in breakdown:
            logger.error(
                f"  [{entry['index']:4d}] {entry['var_name']:<35s}  |F| = {entry['residual']:.4e}"
            )
    else:
        logger.debug("No residual breakdown available from solver.")
    return breakdown


def build_divergence_report(
    *,
    drifted_params: list[str],
    solver_stats: dict,
    x_last: Any,
    var_names: list[str],
    breakdown: list[dict],
) -> dict:
    """Construct the divergence report dict for failed solves."""
    x_last_list = x_last.tolist() if hasattr(x_last, "tolist") else (x_last if isinstance(x_last, list) else [])
    var_names_list = var_names if var_names else []

    if not x_last_list:
        logger.debug("x_last unavailable — divergence report will have empty x_last field.")
    if not var_names_list:
        logger.debug("var_names unavailable — divergence report will have empty var_names field.")

    return {
        "timestamp": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "drifted_params": drifted_params,
        "final_norm": solver_stats.get("final_norm"),
        "solver_stats": solver_stats,
        "x_last": x_last_list,
        "var_names": var_names_list,
        "top_violators": breakdown,
    }


def write_divergence_report(outputs_dir: str, base_name: str, divergence: dict) -> None:
    """Write the divergence report JSON and log its path."""
    div_path = os.path.join(outputs_dir, f"{base_name}_divergence.json")
    with open(div_path, "w", encoding="utf-8") as f:
        json.dump(divergence, f, indent=2)
    logger.error(f"Divergence report written to {div_path}")


# ---------------------------------------------------------------------------
# State saving (with error handling)
# ---------------------------------------------------------------------------

def save_snapshot(
    archive: ProcessStateArchive,
    config: dict,
    x_converged: Any,
    var_names: list[str],
    *,
    metadata: dict,
    parent_snapshot_id: str | None,
    label: str = "snapshot",
) -> str:
    """Save a state snapshot, logging a clear message on failure."""
    try:
        return archive.save_snapshot(
            config, x_converged, var_names,
            metadata=metadata,
            parent_snapshot_id=parent_snapshot_id,
        )
    except Exception as exc:
        logger.error(f"Failed to save {label}: {exc}")
        logger.warning("Results were computed but state was not persisted.")
        raise SystemExit(1)
