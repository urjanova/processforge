"""Shared pytest fixtures for the Processforge test suite."""

from __future__ import annotations

import sys

import pytest

from _festim_fakes import _FESTIM_CTRL, make_fake_festim


@pytest.fixture(autouse=True)
def _reset_festim_control():
    """Keep the fake backend's build-capture log isolated between tests."""
    yield
    _FESTIM_CTRL.reset()


@pytest.fixture
def fake_festim(monkeypatch):
    """Inject a minimal fake ``festim`` package into ``sys.modules``."""
    fake = make_fake_festim()
    monkeypatch.setitem(sys.modules, "festim", fake)
    return fake
