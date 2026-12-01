"""FESTIM effective-settings summarizer for run provenance.

Produces an explicit, JSON-serializable summary of the mesh, time-stepping,
and solver tolerances that a :class:`~processforge.schemas.festim.festim_model.FestimModel`
will actually use — *after* inline ``festim_overrides`` have been applied by
:mod:`processforge.engine_config`.  This is recorded on the
:class:`~processforge.types.EngineOutput` provenance and in the top-level run
metadata so the acceptance criterion "run metadata records effective
mesh/solver configuration" is satisfied explicitly, not just implicitly via
``effective_config``.
"""
from __future__ import annotations

from typing import Any

import numpy as np

from processforge.schemas.festim.festim_model import (
    AfterTProfile,
    FestimModel,
    MeshConfig,
    StepsizeConfig,
)

# ---------------------------------------------------------------------------
# Mesh
# ---------------------------------------------------------------------------


def _resolve_vertices(mesh: MeshConfig) -> np.ndarray:
    """Resolve the mesh vertex coordinates (concatenating segments if needed).

    Mirrors :meth:`FestimBuildHelpers.build_mesh` but returns a numpy array
    so the summary can compute statistics (count, bounds, spacing).
    """
    if mesh.vertices is not None:
        if isinstance(mesh.vertices[0], list):
            # List of blocks — flatten.
            out: list[float] = []
            for block in mesh.vertices:
                out.extend(float(v) for v in block)
            return np.asarray(out, dtype=float)
        return np.asarray(mesh.vertices, dtype=float)
    # segments
    blocks = [
        np.linspace(seg.start, seg.stop, seg.num) for seg in (mesh.segments or [])
    ]
    return np.concatenate(blocks) if blocks else np.asarray([], dtype=float)


def _summarize_mesh(mesh: MeshConfig) -> dict[str, Any]:
    """Summarize the effective mesh: vertex count, bounds, spacing, segments."""
    arr = _resolve_vertices(mesh)
    summary: dict[str, Any] = {
        "num_vertices": int(arr.size),
    }
    if arr.size > 0:
        summary["bounds"] = [float(arr.min()), float(arr.max())]
    if arr.size >= 2:
        unique = np.unique(arr)
        if unique.size >= 2:
            diffs = np.diff(unique)
            if diffs.size:
                summary["min_spacing"] = float(diffs.min())
                summary["max_spacing"] = float(diffs.max())
    if mesh.segments is not None:
        summary["segments"] = [
            {
                "start": float(seg.start),
                "stop": float(seg.stop),
                "num": int(seg.num),
            }
            for seg in mesh.segments
        ]
    return summary


# ---------------------------------------------------------------------------
# Time-stepping
# ---------------------------------------------------------------------------


def _summarize_max_stepsize(
    value: float | AfterTProfile | None,
) -> Any | None:
    """Normalize ``max_stepsize`` (float or ``AfterTProfile``) for JSON."""
    if value is None:
        return None
    if isinstance(value, AfterTProfile):
        return {
            "type": "after_t",
            "after_t": float(value.after_t),
            "value": float(value.value),
        }
    return float(value)


def _summarize_stepsize(step: StepsizeConfig | None) -> dict[str, Any]:
    """Summarize the adaptive time-step control (empty when steady-state)."""
    if step is None:
        return {}
    out: dict[str, Any] = {
        "initial_value": float(step.initial_value),
    }
    if step.growth_factor is not None:
        out["growth_factor"] = float(step.growth_factor)
    if step.cutback_factor is not None:
        out["cutback_factor"] = float(step.cutback_factor)
    if step.target_nb_iterations is not None:
        out["target_nb_iterations"] = int(step.target_nb_iterations)
    max_ss = _summarize_max_stepsize(step.max_stepsize)
    if max_ss is not None:
        out["max_stepsize"] = max_ss
    if step.milestones is not None:
        out["milestones"] = [float(m) for m in step.milestones]
    return out


# ---------------------------------------------------------------------------
# Top-level
# ---------------------------------------------------------------------------


def summarize_effective_settings(model: FestimModel) -> dict[str, Any]:
    """Build an explicit FESTIM effective-settings summary for run provenance.

    Captures the resolved mesh (vertex count, bounds, spacing, segments),
    time-stepping (transient flag, final_time, stepsize), and solver tolerances
    (atol, rtol, max_iterations, element_degree, convergence_criterion)
    actually used by the run — i.e. after inline ``festim_overrides`` were
    applied.

    Returns a plain dict suitable for JSON serialization in the manifest
    provenance and Zarr ``run_info`` group.
    """
    return {
        "mesh": _summarize_mesh(model.mesh),
        "time_stepping": {
            "transient": bool(model.transient),
            "final_time": (
                float(model.final_time) if model.final_time is not None else None
            ),
            "stepsize": _summarize_stepsize(model.stepsize),
        },
        "solver": {
            "atol": float(model.atol),
            "rtol": float(model.rtol),
            "max_iterations": int(model.max_iterations),
            "element_degree": int(model.element_degree),
            "convergence_criterion": str(model.convergence_criterion),
        },
    }
