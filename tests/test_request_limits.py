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
