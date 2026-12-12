"""Finished-product templates, phase-structured optimization and completeness scoring."""
import pandas as pd
import pytest

from modules.pareto_optimizer import run_pareto_optimization
from modules.product_templates import (
    PRODUCT_TEMPLATES, WATER, classify_role, function_coverage, get_template, list_templates,
)
from modules.verticals import filter_db_by_vertical

DB = pd.read_csv("data/ingredients_db.csv")
PC = filter_db_by_vertical(DB, "personal_care")
RUN2 = dict(vertical="personal_care", exclude_ingredients=["PEG", "Ceteareth", "Steareth"])


def _run(template=None, **kw):
    args = {**RUN2, **kw}
    return run_pareto_optimization(PC, 10.0, 80.0, 0.0, product_template=template, **args)


@pytest.fixture(scope="module")
def cream():
    return _run("ow_cream")


# ── Templates ────────────────────────────────────────────────────────────────

def test_templates_are_consistent():
    for name, t in PRODUCT_TEMPLATES.items():
        assert t["product_type"] == name
        names = [p["name"] for p in t["phases"]]
        assert t["qs_phase"] in names
        roles = [r for p in t["phases"] for r in p["functions_allowed"]]
        assert len(roles) == len(set(roles)), f"{name}: a role is in two phases"
        lo = sum(p["min_pct"] for p in t["phases"] if p["name"] != t["qs_phase"] and p["required"])
        qs = next(p for p in t["phases"] if p["name"] == t["qs_phase"])
        assert lo + qs["min_pct"] <= 100, f"{name}: phase minimums exceed 100%"
    assert {t["product_type"] for t in list_templates("personal_care")} == {
        "ow_cream", "ow_lotion", "sulfate_free_shampoo"}
    assert get_template("nope") is None


@pytest.mark.parametrize("name,primary,role", [
    ("Oleic Acid (bio)", "Emollient", "oil"),
    ("Cetearyl Alcohol", "Personal Care Emollient/Thickener", "thickener"),
    ("Ceteareth-20", "Personal Care O/W Emulsifier", "emulsifier"),
    ("Phenoxyethanol", "Preservative", "preservative"),
    ("Caprylyl Glycol", "Personal Care Humectant", "humectant"),
    ("Cocamidopropyl Betaine", "Amphoteric Surfactant", "secondary_surfactant"),
    ("Coco-Glucoside", "Primary Surfactant", "surfactant"),
    ("Zinc Pyrithione", "Antidandruff Preservative", "active"),
    ("Neem Leaf Extract", "Personal Care Natural Antimicrobial", "booster"),
])
def test_classify_role(name, primary, role):
    assert classify_role(name, primary) == role


def test_booster_comes_from_secondary_function():
    assert classify_role("Caprylyl Glycol", "Personal Care Humectant", "Preservative Booster") == "booster"


# ── Acceptance: Run 2 with product_template=ow_cream ─────────────────────────

def test_cream_every_solution_inside_phase_ranges(cream):
    assert cream.success and cream.frontier, cream.error_msg
    assert cream.product_template == "ow_cream"
    for sol in cream.frontier:
        assert 60.0 - 0.05 <= sol.blend[WATER] <= 80.0 + 0.05, sol.blend
        assert abs(sum(sol.blend.values()) - 100.0) < 0.05
        cov = sol.function_coverage
        assert cov["Preservative"]["status"] == "met"
        assert 0.5 - 0.05 <= cov["Preservative"]["pct"] <= 1.5 + 0.05
        assert cov["Thickener / stabilizer"]["status"] == "met"
        assert all(c["status"] in ("met", "optional") for c in cov.values()), cov
        assert "Unassigned" not in sol.phase_breakdown


def test_cream_preservative_phase_has_a_real_preservative(cream):
    tpl_pool = PC.set_index("Ingredient")
    for sol in cream.frontier:
        ings = sol.phase_breakdown["Preservative"]
        roles = [classify_role(i, tpl_pool.loc[i, "Primary_Function"], tpl_pool.loc[i, "Secondary_Function"])
                 for i in ings]
        assert "preservative" in roles, ings


def test_cream_respects_exclusions_and_bio(cream):
    for sol in cream.frontier:
        assert not any(x in k for k in sol.blend for x in ("PEG", "Ceteareth", "Steareth"))
        assert sol.bio_pct >= 80.0 - 0.5


def test_shampoo_is_sulfate_free():
    r = _run("sulfate_free_shampoo")
    assert r.success and r.frontier, r.error_msg
    assert any("Sodium Coco-Sulfate" in n for n in r.notes)
    for sol in r.frontier:
        assert not any("Sulfate" in k for k in sol.blend), sol.blend
        assert sol.function_coverage["Primary surfactant"]["status"] == "met"


# ── Acceptance: Run 2 without a template ─────────────────────────────────────

def test_no_template_scores_against_default_and_caps():
    r = _run(None)
    assert r.success and r.frontier
    assert r.product_template == "ow_cream"
    for sol in r.frontier:                  # no blend has water, so every one is capped
        assert sol.perf_score <= 40.0
        assert sol.function_coverage["Water"]["status"] == "unmet"
    assert any(n.startswith("No product_template given") for n in r.notes)
    assert any(n.startswith("Recommended blend is missing:") and "Water" in n for n in r.notes)


def test_surfactant_concentrate_scores_low():
    # Dec 11 Run 2's top pick
    blend = {"Lauryl Glucoside (and) Glycerol": 62.6, "Rhamnolipid (biosurfactant)": 36.9, "Sal Butter": 0.5}
    from modules.product_templates import adjusted_performance
    cov, completeness, unmet = function_coverage(blend, PC, get_template("ow_cream"))
    assert {"Water", "Preservative", "Emulsifier"} <= set(unmet)
    assert adjusted_performance(83.4, completeness, unmet, get_template("ow_cream")) <= 40.0


# ── Modes that must not change ───────────────────────────────────────────────

def test_functional_system_has_no_coverage():
    r = run_pareto_optimization(PC, 8.0, 80.0, 0.0, vertical="personal_care", target_function="emulsifier")
    assert r.success and r.product_template is None
    assert all(s.function_coverage is None for s in r.frontier)


def test_vertical_without_template_unchanged():
    pool = filter_db_by_vertical(DB, "food")
    r = run_pareto_optimization(pool, 4.0, 85.0, 0.0, vertical="food")
    assert r.product_template is None
    assert all(s.function_coverage is None for s in r.frontier)


def test_template_and_target_function_conflict():
    r = run_pareto_optimization(PC, 10.0, 80.0, 0.0, vertical="personal_care",
                                target_function="emulsifier", product_template="ow_cream")
    assert not r.success and "not both" in r.error_msg


def test_unknown_template():
    r = _run("ag_ec")
    assert not r.success and "ow_cream" in r.error_msg
