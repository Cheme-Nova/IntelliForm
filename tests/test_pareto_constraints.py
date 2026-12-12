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


# ── Function tags (primary / secondary / requires) and ethoxylated flag ───────

PC_BOUNDS = (8.0, 80.0, 0.0)   # Dec 11 Run 1: emulsifier system, bio-based >= 80%


def test_emulsifier_system_uses_primary_emulsifiers_only():
    pool = _pool("personal_care")
    r = run_pareto_optimization(pool, *PC_BOUNDS, vertical="personal_care", target_function="emulsifier")
    assert r.success and r.frontier
    prim = pool.set_index("Ingredient")["Primary_Function"]
    names = {k for s in r.frontier for k in s.blend}
    assert all(_matches_function(prim[k], ["emulsif"]) for k in names), names
    # Secondary-only emulsifiers never fill the system
    for nm in ["Oleic Acid (bio)", "Cetearyl Alcohol", "Carbomer 940",
               "Polyglycerol-3", "Beeswax (refined)", "Behenyl Alcohol (cosmetic)"]:
        assert nm not in names
    assert any("Oleic Acid (bio) (needs neutralized)" in n for n in r.notes)


def test_exclude_ethoxylates_drops_flagged_without_names():
    pool = _pool("personal_care")
    flagged = set(pool.loc[pool["Ethoxylated"].astype(str).str.lower() == "true", "Ingredient"])
    assert {"Ceteareth-20", "Steareth-21", "PEG-100 Stearate"} <= flagged
    r = run_pareto_optimization(pool, *PC_BOUNDS, vertical="personal_care",
                                target_function="emulsifier", exclude_ethoxylates=True)
    assert r.success and r.frontier
    names = {k for s in r.frontier for k in s.blend}
    assert not names & flagged
    assert any(n.startswith("Excluded ethoxylates:") for n in r.notes)


def test_new_tag_columns_are_complete():
    for col in ["Primary_Function", "Secondary_Function", "Function_Requires", "Ethoxylated"]:
        assert col in DB.columns
    assert DB["Primary_Function"].notna().all()
    assert DB["Ethoxylated"].astype(str).str.lower().isin({"true", "false"}).all()
    # Function itself is untouched: Primary_Function differs only where audited
    changed = DB.loc[DB["Primary_Function"] != DB["Function"], "Ingredient"]
    assert len(changed) == 10, changed.tolist()


def test_db_without_new_columns_still_works():
    legacy = _pool("personal_care").drop(columns=["Primary_Function", "Secondary_Function",
                                                  "Function_Requires", "Ethoxylated"])
    r = run_pareto_optimization(legacy, *PC_BOUNDS, vertical="personal_care",
                                target_function="emulsifier", exclude_ethoxylates=True)
    assert r.success and r.frontier
