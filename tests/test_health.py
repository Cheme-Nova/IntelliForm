"""/health reports which commit the running build came from."""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from fastapi.testclient import TestClient

import api.main as main_module


def test_health_reports_render_commit(monkeypatch):
    monkeypatch.setenv("RENDER_GIT_COMMIT", "cf9f17e1234567890abcdef")
    body = TestClient(main_module.app).get("/health").json()
    assert body["status"] == "ok"
    assert body["commit"] == "cf9f17e"


def test_health_commit_is_null_outside_render(monkeypatch):
    monkeypatch.delenv("RENDER_GIT_COMMIT", raising=False)
    assert TestClient(main_module.app).get("/health").json()["commit"] is None
