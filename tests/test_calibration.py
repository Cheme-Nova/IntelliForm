"""Calibration round: design, fit and calibrated prediction for the conditioner template."""
import numpy as np
import pandas as pd
import pytest

from modules.calibration import design_calibration_set, fit_calibration, predict_calibrated
from modules.product_templates import WATER, get_template

DB = pd.read_csv("data/ingredients_db.csv")
TEMPLATE = get_template("rinse_off_conditioner")
VARIED = ["Cationic surfactant", "Fatty alcohol", "Conditioning oils / esters", "Conditioning additives"]
# A frontier conditioner (silicone- and synthetic-polymer-free), used as the reference
REFERENCE = {
    "Water": 91.43, "Behenyl Alcohol (cosmetic)": 3.04, "Squalene (plant-derived)": 2.98,
    "Behenamidopropyl Dimethylamine": 1.0, "Caprylhydroxamic Acid": 0.57,
    "Olivoyl Hydrolyzed Oat Protein": 0.43, "Rice Protein (hydrolyzed)": 0.38, "Lactic Acid (bio)": 0.07,
    "Saccharide Isomerate": 0.05, "Hydroxyethyl Iminodiacetic Acid": 0.04, "Hyaluronic Acid (low MW)": 0.01,
}


@pytest.fixture(scope="module")
def design():
    return design_calibration_set(DB, TEMPLATE, REFERENCE, varied_phases=VARIED, n=10, seed=0)


def _levels(design):
    return np.array([[f["levels"][p] for p in VARIED] for f in design.formulas])


def _truth(L):
    # Stand-in for lab data in tests only: log-viscosity linear in cationic and fatty alcohol
    return np.exp(7.0 + 0.3 * L[:, 0] + 0.25 * L[:, 1])


def test_design_is_feasible_and_spans_every_range(design):
    assert [f["id"] for f in design.formulas] == [f"CAL-{i:02d}" for i in range(1, 11)]
    water = {p["name"]: p for p in TEMPLATE["phases"]}["Water"]
    for f in design.formulas:
        assert sum(f["blend"].values()) == pytest.approx(100.0, abs=0.05)
        assert water["min_pct"] <= f["blend"][WATER] <= water["max_pct"]
    L = _levels(design)
    for j, p in enumerate(VARIED):
        lo, hi = design.varied[p]
        assert L[:, j].min() == pytest.approx(lo) and L[:, j].max() == pytest.approx(hi), p
    assert set(design.ingredients) == set(REFERENCE) - {WATER}


def test_design_keeps_phase_ratios_and_fixed_phases(design):
    for f in design.formulas:
        b = f["blend"]
        # Two proteins in the additives phase keep the reference ratio
        if b.get("Olivoyl Hydrolyzed Oat Protein", 0) > 0:
            assert b["Olivoyl Hydrolyzed Oat Protein"] / b["Rice Protein (hydrolyzed)"] == pytest.approx(0.43 / 0.38, rel=0.02)
        assert b["Caprylhydroxamic Acid"] == pytest.approx(0.57)       # preservative not varied


def test_design_is_reproducible(design):
    again = design_calibration_set(DB, TEMPLATE, REFERENCE, varied_phases=VARIED, n=10, seed=0)
    assert [f["blend"] for f in again.formulas] == [f["blend"] for f in design.formulas]


def test_exact_linear_data_is_recovered(design):
    m = fit_calibration(design, {"viscosity_cp": _truth(_levels(design))}, ridge=1e-8)
    r = predict_calibrated(m, REFERENCE, DB, TEMPLATE)
    assert r["in_domain"], r["reasons"]
    expected = float(np.exp(7.0 + 0.3 * 1.0 + 0.25 * 3.04))
    p = r["predictions"]["viscosity_cp"]
    assert p["value"] == pytest.approx(expected, rel=1e-3)
    assert p["low"] <= p["value"] <= p["high"]


def test_intervals_cover_noisy_data(design):
    rng = np.random.default_rng(3)
    L = _levels(design)
    hits = trials = 0
    for _ in range(40):
        y = _truth(L) * np.exp(rng.normal(0, 0.15, len(L)))
        m = fit_calibration(design, {"viscosity_cp": y})
        r = predict_calibrated(m, REFERENCE, DB, TEMPLATE, level=0.8)
        p = r["predictions"]["viscosity_cp"]
        new = float(np.exp(7.0 + 0.3 * 1.0 + 0.25 * 3.04 + rng.normal(0, 0.15)))
        hits += p["low"] <= new <= p["high"]
        trials += 1
    assert hits / trials >= 0.6        # jackknife+ worst case is 1 - 2*alpha


def test_out_of_domain_gives_reasons_not_numbers(design):
    m = fit_calibration(design, {"viscosity_cp": _truth(_levels(design))})
    other = dict(REFERENCE)
    other["Cetyl Alcohol (bio)"] = other.pop("Behenyl Alcohol (cosmetic)")
    r = predict_calibrated(m, other, DB, TEMPLATE)
    assert not r["in_domain"] and not r["predictions"]
    assert any("Cetyl Alcohol (bio)" in x for x in r["reasons"])


def test_unlogged_property_and_input_checks(design):
    L = _levels(design)
    wet = 40 + 10 * L[:, 0]
    m = fit_calibration(design, {"wet_combing_reduction_pct": wet}, ridge=1e-8)
    p = predict_calibrated(m, REFERENCE, DB, TEMPLATE)["predictions"]["wet_combing_reduction_pct"]
    assert p["value"] == pytest.approx(50.0, abs=0.1)
    with pytest.raises(ValueError, match="one per design formula"):
        fit_calibration(design, {"viscosity_cp": [1.0] * 9})
    with pytest.raises(ValueError, match="positive"):
        fit_calibration(design, {"viscosity_cp": [0.0] * 10})


def test_choose_palette_takes_the_most_used_ingredient():
    from modules.calibration import choose_palette
    blends = [
        {"Water": 90, "Behenyl Alcohol (cosmetic)": 4, "Behentrimonium Chloride": 2},
        {"Water": 90, "Behenyl Alcohol (cosmetic)": 4, "Behenamidopropyl Dimethylamine": 2},
        {"Water": 90, "Cetearyl Alcohol": 4, "Behenamidopropyl Dimethylamine": 2},
    ]
    pal = choose_palette(blends, DB, TEMPLATE, ["Cationic surfactant", "Fatty alcohol", "Humectant"])
    assert pal == {"Cationic surfactant": "Behenamidopropyl Dimethylamine",
                   "Fatty alcohol": "Behenyl Alcohol (cosmetic)"}   # unused phase left out


def test_palette_candidates_are_all_in_the_calibrated_domain():
    from modules.calibration import palette_pool
    from modules.pareto_optimizer import run_pareto_optimization
    from modules.verticals import filter_db_by_vertical

    palette = {"Cationic surfactant": "Behenamidopropyl Dimethylamine",
               "Fatty alcohol": "Behenyl Alcohol (cosmetic)",
               "Conditioning oils / esters": "Helianthus Annuus (Sunflower) Oil",
               "Conditioning additives": "Olivoyl Hydrolyzed Oat Protein",
               "Preservative": "Caprylhydroxamic Acid", "pH adjuster": "Citric Acid"}
    pc = filter_db_by_vertical(DB, "personal_care")
    r = run_pareto_optimization(palette_pool(pc, palette), 999.0, 0.0, 0.0, vertical="personal_care",
                                product_template="rinse_off_conditioner")
    assert r.success and r.frontier, r.error_msg
    d = design_calibration_set(DB, TEMPLATE, r.recommended.blend, varied_phases=VARIED, n=10, seed=0)
    m = fit_calibration(d, {"viscosity_cp": _truth(_levels(d))})
    for sol in r.frontier:
        assert set(sol.blend) - {WATER} <= set(palette.values())
        out = predict_calibrated(m, sol.blend, DB, TEMPLATE)
        assert out["in_domain"], out["reasons"]
    with pytest.raises(ValueError, match="not in the pool"):
        palette_pool(pc, {"Fatty alcohol": "Not An Ingredient"})


def test_prepare_study_arm_is_reproducible_and_hashed():
    from modules.calibration import prepare_study_arm
    a = prepare_study_arm(seed=0)
    b = prepare_study_arm(seed=0)
    assert a["sha256"] == b["sha256"] and len(a["sha256"]) == 64
    assert len(a["calibration_design"]) == 10 and len(a["shortlist"]) == 5
    assert set(a["palette"]) == {"Cationic surfactant", "Fatty alcohol", "Conditioning oils / esters",
                                 "Conditioning additives", "Preservative", "pH adjuster"}
    allowed = set(a["palette"].values()) | {WATER}
    for f in a["shortlist"] + a["calibration_design"]:
        assert set(f["blend"]) <= allowed
    cal = {tuple(sorted(f["blend"].items())) for f in a["calibration_design"]}
    assert not any(tuple(sorted(s["blend"].items())) in cal for s in a["shortlist"])
