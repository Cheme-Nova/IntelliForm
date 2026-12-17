"""Quat biocides and anionic surfactants inactivate each other; the optimizer must not pair them."""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from modules.interaction_checker import check_interactions

# The low-odor hard-surface cleaner the live API returned on 2026-12-16.
REPORTED_CLEANER = {
    "Water": 93.7,
    "Methyl Soyate": 5.2,
    "Sodium Lauryl Sulfate (industrial)": 0.8,
    "Methyl Esters Sulfonate (MES)": 0.2,
    "Sodium Gluconate (industrial)": 0.1,
    "Benzethonium Chloride": 0.02,
}
NONIONIC_QUAT = {"Water": 97.0, "Coco-Glucoside": 2.0, "Alkyl Dimethyl Benzyl Ammonium Cl": 0.2}
NO_QUAT = {"Water": 97.0, "Sodium Lauryl Sulfate (industrial)": 1.0, "Caprylic Acid (bio)": 0.1}


def _blocking(blend):
    return [f for f in check_interactions(blend, "industrial").flags if f.blocking]


def test_reported_cleaner_is_flagged():
    pairs = {(f.ingredient_a, f.ingredient_b) for f in _blocking(REPORTED_CLEANER)}
    assert ("Benzethonium Chloride", "Sodium Lauryl Sulfate (industrial)") in pairs
    assert ("Benzethonium Chloride", "Methyl Esters Sulfonate (MES)") in pairs


def test_db_quats_and_anionics_are_recognised():
    for quat in ["Quaternary Ammonium (industrial)", "Didecyl Dimethyl Ammonium Chloride",
                 "Alkyl Dimethyl Benzyl Ammonium Cl", "Benzethonium Chloride"]:
        for anionic in ["Linear Alkylbenzene Sulfonate (LAS)", "Sodium Lauryl Ether Sulfate (industrial)",
                        "Alpha Olefin Sulfonate (AOS)", "Secondary Alkane Sulfonate (SAS)",
                        "Sodium Cocoyl Sarcosinate"]:
            assert _blocking({quat: 0.2, anionic: 2.0}), (quat, anionic)


def test_quat_with_nonionic_or_inorganic_sulfate_is_fine():
    assert not _blocking(NONIONIC_QUAT)
    assert not _blocking(NO_QUAT)
    assert not _blocking({"Benzethonium Chloride": 0.2, "Sodium Sulfate Anhydrous": 5.0,
                          "Magnesium Sulfate (agri)": 1.0})


def _stub(monkeypatch, frontiers):
    import modules.pareto_optimizer as po

    calls = []

    def fake_core(db, max_cost, min_bio, min_perf, **kwargs):
        calls.append(kwargs.get("exclude_ingredients") or [])
        blends = frontiers[min(len(calls), len(frontiers)) - 1]
        sols = [po.ParetoSolution(blend=b, cost_per_kg=1.0, bio_pct=50.0, perf_score=50.0,
                                  eco_score=None, solution_id=i) for i, b in enumerate(blends)]
        return po.ParetoResult(success=bool(sols), frontier=sols, recommended=sols[0] if sols else None,
                               n_solutions=len(sols), backend="stub")

    monkeypatch.setattr(po, "_run_pareto_core", fake_core)
    return po, calls


def test_pareto_reoptimizes_without_the_quat(monkeypatch):
    po, calls = _stub(monkeypatch, [[REPORTED_CLEANER, NO_QUAT], [NO_QUAT]])
    r = po.run_pareto_optimization(pd.DataFrame(), 6.0, 0.0, 0.0, vertical="industrial")

    assert r.success
    assert calls == [[], ["Benzethonium Chloride"]]
    assert [s.blend for s in r.frontier] == [NO_QUAT]
    assert all(s.safety["blocking"] == 0 for s in r.frontier)
    assert any(n.startswith("Compatibility:") and "Benzethonium Chloride" in n for n in r.notes)


def test_pareto_withholds_quat_anionic_blend_left_after_retries(monkeypatch):
    po, _ = _stub(monkeypatch, [[REPORTED_CLEANER, NO_QUAT]] * 10)
    r = po.run_pareto_optimization(pd.DataFrame(), 6.0, 0.0, 0.0, vertical="industrial")

    assert r.success
    assert [s.blend for s in r.frontier] == [NO_QUAT]
