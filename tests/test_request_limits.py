"""Optimizer requests read limits from the top level as well as from ``constraints``."""
import pytest
from pydantic import ValidationError

from api.models import BayesianRequest, MOBORequest, ParetoRequest


@pytest.mark.parametrize("model", [ParetoRequest, BayesianRequest, MOBORequest])
def test_top_level_limits_are_folded_into_constraints(model):
    req = model(vertical="personal_care", max_cost=10, min_bio=80, min_perf=0)
    assert req.constraints == {"max_cost": 10, "min_bio": 80, "min_perf": 0}


def test_top_level_limits_merge_with_nested_ones():
    req = ParetoRequest(vertical="food", max_cost=5, constraints={"min_bio": 90})
    assert req.constraints == {"min_bio": 90, "max_cost": 5}


def test_same_limit_in_both_places_is_accepted():
    req = ParetoRequest(vertical="food", min_bio=90, constraints={"min_bio": 90})
    assert req.constraints == {"min_bio": 90}


def test_conflicting_limits_are_rejected():
    with pytest.raises(ValidationError, match="min_bio given twice"):
        ParetoRequest(vertical="food", min_bio=80, constraints={"min_bio": 90})


def test_nested_only_request_is_unchanged():
    req = ParetoRequest(vertical="food", constraints={"max_cost": 4})
    assert req.constraints == {"max_cost": 4}
    assert ParetoRequest(vertical="food").constraints == {}


def test_api_applies_top_level_limits():
    from fastapi.testclient import TestClient
    from api.main import app

    r = TestClient(app).post(
        "/api/v1/optimize/pareto",
        json={"vertical": "food", "min_bio": 80, "constraints": {"min_bio": 90}},
    )
    assert r.status_code == 422
    assert "min_bio given twice" in r.text


def _pareto_limits(monkeypatch, body):
    """POST to the pareto endpoint and return the (max_cost, min_bio, min_perf) the optimizer got."""
    from fastapi.testclient import TestClient
    import api.main as main_module
    import modules.pareto_optimizer as po

    seen = {}

    def fake_run(db, max_cost, min_bio, min_perf, **kwargs):
        seen["limits"] = (max_cost, min_bio, min_perf)
        return po.ParetoResult(success=False, frontier=[], recommended=None, n_solutions=0,
                               backend="stub", error_msg="stub")

    monkeypatch.setattr(po, "run_pareto_optimization", fake_run)
    assert TestClient(main_module.app).post("/api/v1/optimize/pareto", json=body).status_code == 200
    return seen["limits"]


def test_pareto_limits_left_out_are_open(monkeypatch):
    # personal_care's vertical minimums (95% bio, perf 82) used to be applied here,
    # which no rinse-off conditioner can reach.
    assert _pareto_limits(monkeypatch, {"vertical": "personal_care"}) == (999.0, 0.0, 0.0)


def test_pareto_limits_given_are_kept(monkeypatch):
    body = {"vertical": "personal_care", "constraints": {"max_cost": 10, "min_bio": 80}, "min_perf": 70}
    assert _pareto_limits(monkeypatch, body) == (10.0, 80.0, 70.0)


def test_merge_constraints_keeps_vertical_floors_by_default():
    from api.controller import _merge_constraints

    parsed = type("Parsed", (), {"max_cost": 999.0, "min_bio": 0.0, "min_perf": 0.0})()
    _, min_bio, min_perf = _merge_constraints(parsed, {}, "personal_care")
    assert min_bio > 0 and min_perf > 0
