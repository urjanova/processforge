"""CLI-side HTTP client for containerized providers (OpenMC, FESTIM, …).

A provider that runs in a Docker container does its real work inside the
container (in ``processforge.api.serve``).  The CLI side must NOT import the
backend library (OpenMC, FESTIM, …) locally — instead it speaks HTTP to the
container's ``provider_server.py`` instance.  :class:`ContainerProviderClient`
implements the :class:`~processforge.providers.base.AbstractProvider` contract
as a thin HTTP wrapper around that server.

Request/response contract (matches ``processforge.api.serve``)
----------------------------------------------------------------
* ``POST /run`` with a JSON body
  ``{"unit_config", "materials", "inlet", "provider_config"}``.
* JSON response ``{"status", "sim_type", <scalars…>, "metadata"}`` deserialised
  into a :class:`~processforge.types.SimulationResult`.
"""
from __future__ import annotations

import json
import urllib.error
import urllib.request
from typing import TYPE_CHECKING, Optional

from loguru import logger

from .base import AbstractProvider
from .errors import ProviderNotAvailableError
from .registry import get_provider_default_port

if TYPE_CHECKING:
    from processforge.types import (
        EngineOutput,
        FlowsheetConfig,
        MaterialDef,
        ProviderConfig,
        RunContext,
        UnitConfig,
    )


class ContainerProviderClient(AbstractProvider):
    """CLI-side HTTP client for a provider running in a Docker container.

    Responsibilities
    ----------------
    * **Health check** — ``initialize()`` verifies the container is reachable
      via ``GET /health``.
    * **Simulation dispatch** — ``run_simulation()`` serialises the unit config
      and material registry and ``POST``s them to the container's ``/run``
      endpoint, then deserialises the JSON response into a ``SimulationResult``.
    * **Material validation** — delegated to the provider class via
      ``validate_material()`` (it is a classmethod and needs no local backend).
    """

    def __init__(self, provider_type: str):
        self._ptype = provider_type
        self._url: Optional[str] = None
        self._provider_config: Optional["ProviderConfig"] = None
        self._materials: dict = {}
        self._initialized: bool = False
        # Cached /health payload (status, provider_type, engine_version, …).
        self._health: Optional[dict] = None
        self._health_max_attempts: int = 6
        self._health_retry_delay: float = 5.0
        # Run context, set by the framework so container-side artifact uploads
        # carry the same run_id / flowsheet_hash as the on-host archive.
        self._run_context: Optional["RunContext"] = None

    def set_run_context(self, context: "RunContext") -> None:
        """Store run-level metadata for subsequent /run calls."""
        self._run_context = context

    def configure_health_retries(
        self, max_attempts: int, retry_delay: float
    ) -> None:
        """Set the ``/health`` polling policy used when probing the worker."""
        self._health_max_attempts = int(max_attempts)
        self._health_retry_delay = float(retry_delay)

    def configure_url(self, url: Optional[str]) -> None:
        """Pre-set the worker service URL.

        Used by the engine-config preparation layer so the version probe hits
        the *configured* endpoint instead of the catalog default.  Passing
        ``None`` leaves the URL unset — it is then derived from the provider
        config (or the catalog default port) when needed.
        """
        self._url = url.rstrip("/") if url else None

    @property
    def health_payload(self) -> dict:
        """The cached ``/health`` payload (empty until the worker is probed)."""
        return dict(self._health or {})

    # ------------------------------------------------------------------
    # Helpers
    # ------------------------------------------------------------------

    def _resolve_url(self, provider_config: "ProviderConfig") -> str:
        """Return the service URL, deriving a default from the catalog if needed."""
        url = getattr(provider_config, "url", None)
        if not url:
            port = get_provider_default_port(self._ptype) or 9000
            url = f"http://localhost:{port}"
        return url.rstrip("/")

    @staticmethod
    def _serialize_unit_config(unit_config: "UnitConfig") -> dict:
        """Serialise a ``UnitConfig`` into the ``unit_config`` block of the body."""
        return {
            "type": unit_config.type,
            "in": unit_config.inlets,
            "material": unit_config.material,
            "provider": unit_config.provider,
            "out": unit_config.out,
            "sim_type": unit_config.sim_type,
            "solver_config": unit_config.solver_config,
            "geometry_config": unit_config.geometry_config,
            **unit_config.extra,
        }

    @staticmethod
    def _serialize_materials(materials: dict[str, "MaterialDef"]) -> dict:
        """Serialise the material registry into the ``materials`` block of the body."""
        out: dict = {}
        for name, mat in materials.items():
            out[name] = {
                "id": mat.id,
                "density": mat.density,
                "density_units": mat.density_units,
                "temperature": mat.temperature,
                "depletable": mat.depletable,
                "nuclides": mat.nuclides,
                **mat.extra,
            }
        return out

    # ------------------------------------------------------------------
    # Lifecycle
    # ------------------------------------------------------------------

    def initialize(
        self,
        provider_config: "ProviderConfig",
        flowsheet_config: "FlowsheetConfig",
    ) -> None:
        """Store config, resolve URL, verify the Docker service is reachable."""
        self._url = self._resolve_url(provider_config)

        # Material registry — serialised into /run and used by validate_material().
        self._materials = dict(flowsheet_config.materials)
        self._provider_config = provider_config

        health = self._probe_health()
        logger.info(
            f"ContainerProviderClient connected to {self._url} — "
            f"status={health.get('status')} "
            f"engine_version={health.get('engine_version', 'n/a')}"
        )
        self._initialized = True

    def _probe_health(self, use_cache: bool = True) -> dict:
        """GET ``/health`` (with retry/poll) and cache the payload.

        A container spun up by ``pf init`` may take a few seconds to become
        ready, so the probe polls a handful of times before failing.  When a
        cached payload exists (instance already probed during
        ``prepare_engine_config``) it is reused so the worker is contacted once.
        """
        import time as _time

        if use_cache and self._health is not None:
            return self._health
        if not self._url:
            raise RuntimeError(
                "ContainerProviderClient has no URL — call initialize() first."
            )
        last_exc: Optional[Exception] = None
        for attempt in range(1, self._health_max_attempts + 1):
            try:
                req = urllib.request.Request(f"{self._url}/health", method="GET")
                with urllib.request.urlopen(req, timeout=10) as resp:
                    health = json.loads(resp.read().decode())
                self._health = health if isinstance(health, dict) else {}
                return self._health
            except (urllib.error.URLError, OSError, TimeoutError, ValueError) as exc:
                last_exc = exc
                if attempt < self._health_max_attempts:
                    logger.info(
                        f"Waiting for '{self._ptype}' container to become "
                        f"healthy at {self._url}… "
                        f"(attempt {attempt}/{self._health_max_attempts})"
                    )
                    _time.sleep(self._health_retry_delay)
        raise ProviderNotAvailableError(
            f"Provider '{self._ptype}' service unreachable at {self._url}: "
            f"{last_exc}. Ensure the container is running: pf init <flowsheet>"
        )

    def resolve_engine_version(self) -> Optional[str]:
        """Return the engine version reported by the worker's ``/health``.

        The worker resolves its runtime version inside the container (see
        ``processforge.api.serve``).  Probes the health endpoint exactly once
        (cached for later use).
        """
        if self._health is None:
            if self._url is None:
                if self._provider_config is not None:
                    self._url = self._resolve_url(self._provider_config)
                else:
                    port = get_provider_default_port(self._ptype) or 9000
                    self._url = f"http://localhost:{port}"
            self._probe_health()
        return (self._health or {}).get("engine_version") or None

    def override_spec(self):
        """Override contract of the engine this client talks to.

        Override validation happens CLI-side, so the allow-lists come from the
        real provider class — importing it is safe (engine libraries are
        imported lazily inside ``initialize``/``run_simulation``).
        """
        try:
            from .registry import get_provider_class

            provider_cls = get_provider_class(self._ptype)
        except (ValueError, ImportError):
            return None
        return provider_cls.override_spec()

    def get_thermo_properties(self, stream: dict) -> dict:
        raise NotImplementedError(
            "ContainerProviderClient does not support stream thermodynamics."
        )

    def compute_unit(self, unit_type: str, config: dict, inlet: dict):
        """Return ``None`` — the container provider uses ``run_simulation``."""
        return None

    def teardown(self) -> None:
        """Release provider state."""
        self._initialized = False

    def run_simulation(self, unit_config: "UnitConfig", inlet: dict) -> "EngineOutput":
        """Serialise the request, POST it to the container, return the result.

        Run context (run_id / flowsheet_hash) is read from the context set by
        ``set_run_context`` and forwarded in the request body so the container's
        artifact uploads are keyed consistently with the on-host archive.

        The container returns a serialized :class:`EngineOutput`.  Artifact
        ``local_path`` values point at files *inside* the container and are not
        reachable from the CLI, so any artifact that carries ``remote_uris``
        (uploaded to object storage) is reconciled to ``source="remote"`` with
        its container-local path dropped; artifacts with no remote location are
        marked ``"unavailable"``.
        """
        from processforge.types import EngineOutput, OutputArtifact

        if not self._url:
            raise RuntimeError(
                "ContainerProviderClient has not been initialized — call initialize() first."
            )

        provider_config_dump = (
            self._provider_config.model_dump()
            if self._provider_config is not None
            else {"type": unit_config.provider or self._ptype, "url": self._url}
        )

        # Read run context set by the framework. Empty strings are sent when no
        # context is set so the container server can still log the run_id field.
        run_id = ""
        flowsheet_hash = ""
        if self._run_context is not None:
            run_id = self._run_context.run_id or ""
            flowsheet_hash = self._run_context.flowsheet_hash or ""

        body = {
            "unit_config": self._serialize_unit_config(unit_config),
            "materials": self._serialize_materials(self._materials),
            "inlet": inlet,
            "provider_config": provider_config_dump,
            "run_id": run_id,
            "flowsheet_hash": flowsheet_hash,
        }

        logger.info(
            f"ContainerProviderClient: POST {self._url}/run "
            f"sim_type='{unit_config.sim_type}' run_id='{run_id}'"
        )
        logger.info(
            f"Waiting for '{self._ptype}' container at {self._url} to finish "
            f"simulation — this may take a while…"
        )

        payload = json.dumps(body).encode()
        req = urllib.request.Request(
            f"{self._url}/run",
            data=payload,
            headers={"Content-Type": "application/json"},
            method="POST",
        )

        try:
            with urllib.request.urlopen(req, timeout=900) as resp:
                data = json.loads(resp.read().decode())
        except urllib.error.HTTPError as exc:
            detail = exc.read().decode() if exc.fp else str(exc)
            raise RuntimeError(
                f"Provider '{self._ptype}' service returned HTTP {exc.code}: {detail}"
            ) from exc
        except (urllib.error.URLError, OSError, TimeoutError) as exc:
            raise RuntimeError(
                f"Provider '{self._ptype}' service unreachable at {self._url}: {exc}"
            ) from exc

        output = EngineOutput.model_validate(data)

        # Reconcile artifacts: container-local paths are meaningless on the CLI.
        for art in output.artifacts:
            if art.remote_uris:
                art.local_path = None
                art.source = "remote"
            elif art.local_path:
                art.source = "unavailable"
        return output


