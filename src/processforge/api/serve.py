"""Processforge provider HTTP API.

Run as a module so deployment platforms that execute
``python -m processforge.api.serve`` can boot the server directly::

    python -m processforge.api.serve

The listen port is taken from the ``PORT`` environment variable
(default ``9000``), and the provider type from ``PROVIDER_TYPE``.
"""

from __future__ import annotations

import os
import traceback

from fastapi import FastAPI, HTTPException
from loguru import logger

app = FastAPI(title="Processforge Provider")

PROVIDER_TYPE = os.environ.get("PROVIDER_TYPE", "")
DEFAULT_PORT = int(os.environ.get("PORT", "9000"))


def _resolve_worker_engine_version() -> str | None:
    """Resolve the engine version installed *inside* this worker container.

    Resolution order (all local — no engine import required beyond metadata):
    1. ``PROCESSFORGE_ENGINE_VERSION`` environment override;
    2. ``importlib.metadata`` distribution version;
    3. the engine package's ``__version__`` attribute.
    """
    forced = os.environ.get("PROCESSFORGE_ENGINE_VERSION")
    if forced:
        return forced
    if not PROVIDER_TYPE:
        return None
    try:
        from processforge.providers.engine_version import resolve_engine_version

        return resolve_engine_version(PROVIDER_TYPE)
    except Exception:  # noqa: BLE001 — never break /health on metadata lookup
        logger.debug(f"Could not resolve engine version for '{PROVIDER_TYPE}'.")
        return None


@app.get("/health")
def health():
    return {
        "status": "ready",
        "provider_type": PROVIDER_TYPE,
        "engine_version": _resolve_worker_engine_version(),
    }


@app.post("/run")
def run(body: dict):
    from processforge.types import UnitConfig, MaterialDef

    try:
        unit_cfg = UnitConfig.from_dict(body["unit_config"])
    except Exception as exc:
        raise HTTPException(status_code=400, detail=f"Invalid unit_config: {exc}") from exc

    materials_raw = body.get("materials", {})
    materials = {
        name: MaterialDef.from_dict(mat)
        for name, mat in materials_raw.items()
    }

    from processforge.providers.registry import get_provider_class

    try:
        provider_cls = get_provider_class(PROVIDER_TYPE)
    except ValueError as exc:
        raise HTTPException(status_code=400, detail=str(exc)) from exc

    provider = provider_cls()

    # Build the provider config for initialize(). Prefer the real config the
    # CLI serialised into the request body (carries cross_sections, output_dir,
    # url, …); fall back to a minimal container-default config otherwise.
    provider_config_raw = body.get("provider_config")
    if provider_config_raw:
        from processforge.types import provider_config_from_dict

        provider_config = provider_config_from_dict(provider_config_raw)
    else:
        provider_config = type("Cfg", (), {
            "url": None,
            "output_dir": os.environ.get("PROCESSFORGE_OUTPUT_DIR", "/data"),
            "cross_sections": None,
            "type": PROVIDER_TYPE,
        })()

    # Build a minimal flowsheet config holding materials.
    flowsheet_config = type("FS", (), {"materials": materials})()

    run_id = body.get("run_id", "")
    flowsheet_hash = body.get("flowsheet_hash", "")

    try:
        provider.initialize(provider_config, flowsheet_config)
        result = provider.run_simulation(unit_cfg, body.get("inlet", {}))
        # Upload any declared artifacts to object storage (fills remote_uris).
        # No-op when S3 is not configured.
        from processforge.persistence.artifact_store import ArtifactStore

        ArtifactStore().persist_outputs(
            result, run_id=run_id, flowsheet_hash=flowsheet_hash, unit=getattr(result, "unit", "")
        )
        return result.model_dump()
    except HTTPException:
        raise
    except Exception as exc:
        raise HTTPException(
            status_code=500,
            detail=f"Simulation failed: {exc}\n{traceback.format_exc()}",
        ) from exc
    finally:
        provider.teardown()


def _log_startup() -> None:
    """Report where runs are kept and the S3 upload status at server start."""
    root = os.environ.get("PROCESSFORGE_OUTPUT_DIR", "outputs")
    logger.info(
        f"Provider run outputs (scratch) are kept locally in: {root} "
        f"(per-provider subdirs: outputs/openmc, outputs/festim)."
    )
    if os.environ.get("S3_BUCKET"):
        bucket = os.environ["S3_BUCKET"]
        logger.info(f"Remote artifact upload enabled → S3 bucket '{bucket}'.")
        from processforge.utils.s3_upload import validate_s3

        validate_s3()  # fail fast on misconfigured credentials
    else:
        logger.warning(
            "S3_BUCKET not set — remote upload disabled; runs are ephemeral "
            "on this container."
        )


_log_startup()


if __name__ == "__main__":
    import uvicorn

    uvicorn.run(app, host="0.0.0.0", port=DEFAULT_PORT)

