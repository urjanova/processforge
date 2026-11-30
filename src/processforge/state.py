"""StateManager: versioned .pfstate Zarr snapshot store with drift detection."""
from __future__ import annotations

import json
import os
from datetime import datetime, timezone

import numpy as np
import zarr
from loguru import logger

from .types import SnapshotState


class StateManager:
    """
    Manages the ``.pfstate`` versioned snapshot store.

    Layout::

        outputs/my-flowsheet.pfstate/
            snapshots/
                0001_2026-04-06T12:00:00Z/   ← Zarr group per successful apply
                    .attrs  → {config, var_names, timestamp, snapshot_id}
                    x       ← float64 dataset
                0002_2026-04-06T13:30:00Z/
                    ...
            latest                            ← plain-text pointer: snapshot dir name

    Args:
        state_path: Path to the ``.pfstate`` directory (e.g. ``outputs/my.pfstate``).
    """

    def __init__(self, state_path: str) -> None:
        self.state_path = state_path
        self._snapshots_dir = os.path.join(state_path, "snapshots")
        self._latest_file = os.path.join(state_path, "latest")

    # ------------------------------------------------------------------
    # Snapshot persistence
    # ------------------------------------------------------------------

    def save_state(
        self,
        config: dict,
        x_converged: np.ndarray,
        var_names: list[str],
        metadata: dict | None = None,
        parent_snapshot_id: str | None = None,
    ) -> str:
        """Create a new numbered snapshot and update the ``latest`` pointer.

        Args:
            config: Flowsheet configuration dict.
            x_converged: Converged state vector.
            var_names: Variable names corresponding to x.
            metadata: Optional run metadata (solver settings, version, flowsheet hash, etc.).
            parent_snapshot_id: If set, store only delta from this parent snapshot.

        Returns:
            The snapshot directory name (e.g. ``"0002_2026-04-06T13:30:00Z"``).
        """
        os.makedirs(self._snapshots_dir, exist_ok=True)

        existing = self._list_snapshot_dirs()
        next_num = len(existing) + 1
        ts = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
        snapshot_name = f"{next_num:04d}_{ts}"
        snapshot_path = os.path.join(self._snapshots_dir, snapshot_name)

        store = zarr.storage.LocalStore(snapshot_path)
        root = zarr.group(store=store, overwrite=True)
        root.attrs["config"] = json.dumps(config)
        root.attrs["var_names"] = list(var_names)
        root.attrs["timestamp"] = ts
        root.attrs["snapshot_id"] = snapshot_name
        root.attrs["metadata"] = json.dumps(metadata or {})
        root.attrs["parent_snapshot_id"] = parent_snapshot_id

        x_data = np.asarray(x_converged, dtype=float)
        root.create_array("x", data=x_data)

        if parent_snapshot_id and existing:
            parent_state = self._load_snapshot_by_id(parent_snapshot_id)
            if parent_state is not None:
                parent_x = np.asarray(parent_state.x, dtype=float)
                if parent_x.shape == x_data.shape:
                    delta = x_data - parent_x
                    delta_array = np.asarray(delta, dtype=float)
                    root.create_array("x_delta", data=delta_array)

        with open(self._latest_file, "w", encoding="utf-8") as f:
            f.write(snapshot_name)

        logger.info(f"Saved snapshot {snapshot_name} to {self.state_path}")
        return snapshot_name

    def load_state(self) -> SnapshotState | None:
        """Load the latest snapshot.  Returns ``None`` if no state exists."""
        if not os.path.exists(self._latest_file):
            return None

        with open(self._latest_file, encoding="utf-8") as f:
            latest_name = f.read().strip()

        return self._load_snapshot_by_id(latest_name)

    def _load_snapshot_by_id(self, snapshot_id: str) -> SnapshotState | None:
        """Load a snapshot by its ID. Handles both full deltas and incremental."""
        snapshot_path = os.path.join(self._snapshots_dir, snapshot_id)
        if not os.path.exists(snapshot_path):
            logger.warning(f"Snapshot '{snapshot_id}' not found on disk.")
            return None

        try:
            store = zarr.storage.LocalStore(snapshot_path)
            root = zarr.group(store=store, overwrite=False)
            config = json.loads(root.attrs["config"])
            x = root["x"][:]
            var_names = list(root.attrs["var_names"])
            metadata = json.loads(root.attrs.get("metadata", "{}"))
            parent_id = root.attrs.get("parent_snapshot_id")

            x_delta = np.array([], dtype=float)
            if "x_delta" in root:
                x_delta = root["x_delta"][:]

            return SnapshotState(
                config=config,
                x=np.asarray(x, dtype=float).tolist(),
                var_names=var_names,
                snapshot_id=root.attrs.get("snapshot_id", snapshot_id),
                timestamp=root.attrs.get("timestamp", ""),
                metadata=metadata,
                x_delta=np.asarray(x_delta, dtype=float),
                parent_snapshot_id=parent_id,
            )
        except Exception as exc:
            logger.warning(f"Failed to load snapshot '{snapshot_id}': {exc}")
            return None

    def list_snapshots(self) -> list[dict]:
        """Return metadata for all snapshots (oldest first)."""
        dirs = self._list_snapshot_dirs()
        snapshots = []
        for d in dirs:
            path = os.path.join(self._snapshots_dir, d)
            try:
                store = zarr.storage.LocalStore(path)
                root = zarr.group(store=store, overwrite=False)
                snapshots.append({
                    "id": root.attrs.get("snapshot_id", d),
                    "timestamp": root.attrs.get("timestamp", ""),
                    "snapshot_dir": path,
                })
            except Exception:
                snapshots.append({"id": d, "timestamp": "", "snapshot_dir": path})
        return snapshots

    def rollback(self, n: int = 1) -> bool:
        """Revert the ``latest`` pointer ``n`` snapshots back.

        Returns:
            ``True`` if rollback succeeded, ``False`` if there is no older snapshot.
        """
        dirs = self._list_snapshot_dirs()
        if not dirs:
            logger.warning("No snapshots to roll back to.")
            return False

        current_name = ""
        if os.path.exists(self._latest_file):
            with open(self._latest_file, encoding="utf-8") as f:
                current_name = f.read().strip()

        try:
            current_idx = dirs.index(current_name)
        except ValueError:
            current_idx = len(dirs) - 1  # fallback: treat as last

        target_idx = current_idx - n
        if target_idx < 0:
            logger.warning("Cannot roll back further — already at the oldest snapshot.")
            return False

        target_name = dirs[target_idx]
        with open(self._latest_file, "w", encoding="utf-8") as f:
            f.write(target_name)
        logger.info(f"Rolled back to snapshot {target_name}")
        return True

    def validate_metadata(self, current_metadata: dict, state: SnapshotState | dict) -> list[str]:
        """Validate current run metadata against saved state metadata.

        Returns list of mismatches (empty if compatible).
        """
        saved_metadata = state.metadata if isinstance(state, SnapshotState) else state.get("metadata", {})
        mismatches = []

        for key in {"version", "flowsheet_hash", "solver_settings", "engine_versions"}:
            current_val = current_metadata.get(key)
            saved_val = saved_metadata.get(key)
            if current_val is not None and saved_val is not None and current_val != saved_val:
                mismatches.append(f"{key}: checkpoint={saved_val}, current={current_val}")

        # Cross-section provenance is part of warm-start compatibility: a changed
        # library invalidates a warm start exactly like a changed engine version.
        # Asymmetric presence also counts — a checkpoint that recorded no cross
        # sections is not provably compatible with one that does.
        current_xs = current_metadata.get("cross_sections")
        saved_xs = saved_metadata.get("cross_sections")
        if current_xs != saved_xs:
            mismatches.append(
                f"cross_sections: checkpoint={saved_xs}, current={current_xs}"
            )

        return mismatches

    def reconstruct_from_deltas(self, state: SnapshotState) -> np.ndarray:
        """Reconstruct full x vector from incremental checkpoint + parent chain."""
        if state.parent_snapshot_id is None or len(state.x_delta) == 0:
            return np.asarray(state.x, dtype=float)

        parent = self._load_snapshot_by_id(state.parent_snapshot_id)
        if parent is None:
            return np.asarray(state.x, dtype=float)

        parent_x = self.reconstruct_from_deltas(parent)
        current_x = np.asarray(state.x, dtype=float)

        if parent_x.shape == current_x.shape:
            return parent_x + current_x

        return current_x

    # ------------------------------------------------------------------
    # Drift & structural diff
    # ------------------------------------------------------------------

    # Keys treated as structural (handled by detect_structural_diff / cold
    # start) rather than as drifted solve parameters.
    _STRUCTURAL_UNIT_KEYS = {"type", "in", "out", "out_vap", "out_liq", "provider"}

    # Top-level sections that never affect the solve and must be ignored when
    # computing drift (cosmetic metadata, and the runtime-injected source path
    # which is only present on the live config).
    _DRIFT_SKIP_TOP_LEVEL = {"metadata", "_config_path"}

    def detect_drift(self, current_config: dict, state: SnapshotState | dict) -> list[str]:
        """Return parameter paths that differ between ``current_config`` and saved state.

        Recursively diffs the entire config so any solve-affecting change is
        detected — streams, units (incl. nested ``solver_config`` /
        ``geometry_config`` / ``parameters``), materials, material mixes,
        providers and simulation settings. Structural unit keys (``type``,
        ``in``, ``out``, ``provider``, …) and the cosmetic ``metadata`` /
        ``_config_path`` sections are excluded so topology changes remain the
        job of :meth:`detect_structural_diff` / cold start.

        Paths look like ``"streams.feed.T"``, ``"units.pump_1.delta_p"``,
        ``"units.openmc_solver.solver_config.batches"`` or
        ``"materials.salt.density"``.
        """
        old_config = state.config if isinstance(state, SnapshotState) else state["config"]
        drifted: list[str] = []

        for section in set(old_config) | set(current_config):
            if section in self._DRIFT_SKIP_TOP_LEVEL:
                continue
            old_section = old_config.get(section)
            new_section = current_config.get(section)

            if section == "units":
                # Diff each unit subtree, skipping structural keys.
                old_units = old_section or {}
                new_units = new_section or {}
                for u_name in set(old_units) | set(new_units):
                    drifted.extend(
                        self._recursive_diff(
                            old_units.get(u_name, {}),
                            new_units.get(u_name, {}),
                            prefix=f"units.{u_name}.",
                            skip=self._STRUCTURAL_UNIT_KEYS,
                        )
                    )
            else:
                drifted.extend(
                    self._recursive_diff(old_section, new_section, prefix=f"{section}.", skip=set())
                )

        return drifted

    @staticmethod
    def _recursive_diff(old: object, new: object, prefix: str, skip: set[str]) -> list[str]:
        """Recursively collect changed leaf paths between two (sub)configs."""
        changes: list[str] = []

        if isinstance(old, dict) and isinstance(new, dict):
            for k in (set(old) | set(new)) - skip:
                changes.extend(
                    StateManager._recursive_diff(old.get(k), new.get(k), f"{prefix}{k}.", skip)
                )
            return changes

        if isinstance(old, list) and isinstance(new, list):
            if old != new:
                changes.append(prefix.rstrip("."))
            return changes

        # Leaf / type-mismatch comparison.
        if old != new:
            changes.append(prefix.rstrip("."))
        return changes

    def detect_structural_diff(self, current_config: dict, state: SnapshotState | dict) -> dict:
        """Compare unit topology between ``current_config`` and saved state.

        Returns a dict with keys ``"added"``, ``"removed"``, ``"modified"``.

        - ``added``: ``{unit_name: unit_type}`` — new units not in old state
        - ``removed``: ``{unit_name: unit_type}`` — units present in old state but not current
        - ``modified``: ``{unit_name: {type, changes}}`` — units present in both but with differing config
        """
        old_config = state.config if isinstance(state, SnapshotState) else state["config"]
        old_units: dict = old_config.get("units", {})
        new_units: dict = current_config.get("units", {})

        old_names = set(old_units)
        new_names = set(new_units)

        added = {n: new_units[n].get("type", "?") for n in new_names - old_names}
        removed = {n: old_units[n].get("type", "?") for n in old_names - new_names}
        modified: dict = {}

        for name in old_names & new_names:
            old_cfg = old_units[name]
            new_cfg = new_units[name]
            changes: list[str] = []

            # Type change
            if old_cfg.get("type") != new_cfg.get("type"):
                changes.append(f"type: {old_cfg.get('type')} → {new_cfg.get('type')}")

            # Connection changes (in/out)
            for key in ("in", "out", "out_vap", "out_liq"):
                ov, nv = old_cfg.get(key), new_cfg.get(key)
                if ov != nv:
                    changes.append(f"{key}: {ov!r} → {nv!r}")

            # Parameter changes — recurse into nested dicts so leaf values
            # (e.g. solver_config.batches) are reported individually rather
            # than dumping the whole dict.
            changes.extend(
                StateManager._diff_params(old_cfg, new_cfg)
            )

            if changes:
                modified[name] = {"type": new_cfg.get("type", "?"), "changes": changes}

        return {"added": added, "removed": removed, "modified": modified}

    # ------------------------------------------------------------------
    # Structural-diff helpers
    # ------------------------------------------------------------------
    @staticmethod
    def _diff_params(
        old_cfg: dict, new_cfg: dict, prefix: str = "", skip: set | None = None
    ) -> list[str]:
        """Recursively collect changed scalar/leaf params between two dicts.

        Nested dicts are descended (``solver_config.batches: 25 → 999``) so the
        structural diff reports leaf-level changes instead of whole-dict blobs.
        """
        if skip is None:
            skip = {"type", "in", "out", "out_vap", "out_liq", "provider"}
        all_keys = set(old_cfg) | set(new_cfg)
        if not prefix:
            all_keys -= skip
        changes: list[str] = []
        for k in all_keys:
            ov, nv = old_cfg.get(k), new_cfg.get(k)
            label = f"{prefix}{k}"
            if isinstance(ov, dict) and isinstance(nv, dict):
                changes.extend(
                    StateManager._diff_params(ov, nv, prefix=f"{label}.", skip=set())
                )
            elif ov != nv:
                changes.append(f"{label}: {ov} → {nv}")
        return changes

    # ------------------------------------------------------------------
    # State → stream dict conversion (for dynamic t=0 initialisation)
    # ------------------------------------------------------------------

    @staticmethod
    def state_to_stream_dicts(state: SnapshotState | dict) -> dict[str, dict]:
        """Convert a saved ``x`` vector + ``var_names`` back to stream dicts.

        Returns:
            ``{stream_name: {"T": ..., "P": ..., "flowrate": ..., "z": {...}}}``
        """
        if isinstance(state, SnapshotState):
            x: np.ndarray = np.asarray(state.x, dtype=float)
            var_names: list[str] = state.var_names
        else:
            x = np.asarray(state["x"], dtype=float)
            var_names = state.get("var_names", [])

        streams: dict[str, dict] = {}
        for i, label in enumerate(var_names):
            if "/" not in label:
                continue
            stream_name, field = label.split("/", 1)
            if stream_name not in streams:
                streams[stream_name] = {"z": {}}
            if field.startswith("z_"):
                comp = field[2:]
                streams[stream_name]["z"][comp] = float(x[i])
            else:
                streams[stream_name][field] = float(x[i])

        return streams

    # ------------------------------------------------------------------
    # Internal helpers
    # ------------------------------------------------------------------

    def _list_snapshot_dirs(self) -> list[str]:
        """Return sorted list of snapshot directory names (oldest first)."""
        if not os.path.isdir(self._snapshots_dir):
            return []
        dirs = sorted(
            d for d in os.listdir(self._snapshots_dir)
            if os.path.isdir(os.path.join(self._snapshots_dir, d))
        )
        return dirs
