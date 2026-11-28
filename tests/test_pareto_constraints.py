"""Functional-system, regulatory and recommendation behaviour of the Pareto optimizer."""
import pandas as pd
import pytest

from modules.pareto_optimizer import run_pareto_optimization, _function_stems, _matches_function
from modules.verticals import filter_db_by_vertical

DB = pd.read_csv("data/ingredients_db.csv")


def _pool(v):
    return filter_db_by_vertical(DB, v)


@pytest.mark.parametrize("vertical,target,bounds", [
    ("food", "emulsifier", (4.0, 85.0, 0.0)),
    ("personal_care", "surfactant", (6.0, 90.0, 80.0)),
])
def test_functional_system_uses_only_target_function(vertical, target, bounds):
    pool = _pool(vertical)
    r = run_pareto_optimization(pool, *bounds, vertical=vertical, target_function=target)
    assert r.success and r.frontier
    fn = pool.set_index("Ingredient")["Function"]
    stems = _function_stems(target)
    for sol in r.frontier:
        assert all(_matches_function(fn[k], stems) for k in sol.blend), sol.blend
        assert max(sol.blend.values()) <= 72.0          # 70% cap (+ rounding slack)
        assert len(sol.blend) >= 2                       # a real blend, not one pure ingredient
        assert sol.eco_score is not None


def test_food_excludes_clean_label_avoid_and_nitrite():
    pool = _pool("food")
    r = run_pareto_optimization(pool, 4.0, 85.0, 0.0, vertical="food")
    names = {k for s in r.frontier for k in s.blend}
    assert "Sodium Nitrite" not in names
    assert any("Sodium Nitrite" in n for n in r.notes)


def test_food_function_upper_bounds_respected():
    pool = _pool("food")
    r = run_pareto_optimization(pool, 4.0, 85.0, 0.0, vertical="food")
    fn = pool.set_index("Ingredient")["Function"]
    for sol in r.frontier:
        emuls = sum(v for k, v in sol.blend.items()
                    if fn[k] == "Food Emulsifier" or str(fn[k]).startswith("Food Emulsifier/"))
        assert emuls <= 7.0, sol.blend                   # 5% limit + post-check slack


def test_unknown_function_fails_cleanly():
    r = run_pareto_optimization(_pool("food"), 4.0, 85.0, 0.0, vertical="food", target_function="warp drive")
    assert not r.success and "warp drive" in r.error_msg


def test_recommended_is_not_simply_the_cheapest():
    pool = _pool("personal_care")
    r = run_pareto_optimization(pool, 6.0, 90.0, 80.0, vertical="personal_care", target_function="surfactant")
    cheapest = min(r.frontier, key=lambda s: s.cost_per_kg)
    best_perf = max(s.perf_score for s in r.frontier)
    # balanced pick: either not the cheapest, or the cheapest is also near-best on performance
    assert r.recommended is not cheapest or cheapest.perf_score >= best_perf - 3
