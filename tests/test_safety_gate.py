"""Regression tests for the Industrial bleach blend reported by a user.

The public app returned D-Limonene + Corn Ethanol + Sodium Metasilicate + Sodium
Hypochlorite with "Safety: No conflicts", even when the brief said "no bleach,
no ethanol, no d-limonene".
"""
import os
import sys

import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from modules.interaction_checker import check_interactions
from modules.optimizer import OptResult

REPORTED_BLEND = {
    "D-Limonene": 41.2,
    "Corn Ethanol (industrial)": 38.7,
    "Sodium Metasilicate": 10.1,
    "Sodium Hypochlorite": 10.0,
}


def test_reported_blend_is_flagged_critical():
    report = check_interactions(REPORTED_BLEND, "industrial")

    assert not report.safe
    pairs = {(f.ingredient_a, f.ingredient_b) for f in report.flags if f.severity == "CRITICAL"}
    assert ("Sodium Hypochlorite", "Corn Ethanol (industrial)") in pairs
    assert ("Sodium Hypochlorite", "D-Limonene") in pairs


def test_bleach_rules_apply_in_every_vertical():
    for vertical in ("industrial", "fabric_laundry", "personal_care", None):
        report = check_interactions({"Sodium Hypochlorite": 5, "Citric Acid": 2}, vertical)
        assert report.critical_count >= 1, vertical


def test_nitric_acid_with_organic_solvent_is_critical():
    report = check_interactions({"Nitric Acid (industrial)": 49, "Methyl Soyate": 47}, "industrial")
    assert report.critical_count == 1


def test_ordinary_degreaser_is_not_flagged():
    report = check_interactions(
        {"D-Limonene": 40, "Corn Ethanol (industrial)": 40, "Sodium Metasilicate": 20}, "industrial"
    )
    assert report.safe


def test_extract_excluded_terms():
    from api.controller import extract_excluded_terms

    assert extract_excluded_terms("Degreaser. No bleach, no ethanol, and no d-limonene.") == [
        "bleach", "ethanol", "d-limonene",
    ]
    assert extract_excluded_terms("phosphate-free, without ammonia or chlorine") == [
        "ammonia", "chlorine", "phosphate",
    ]
    assert extract_excluded_terms("low odor, no residue, under $6/kg") == ["residue"]


def test_apply_exclusions_uses_synonyms_and_word_boundaries():
    from api.controller import apply_exclusions

    db = pd.DataFrame({
        "Ingredient": ["Sodium Hypochlorite", "Corn Ethanol (industrial)", "Monoethanolamine (MEA)",
                       "D-Limonene", "Sodium Percarbonate", "Methyl Soyate"],
        "Function": ["Industrial Disinfectant/Bleach", "Industrial Solvent", "Industrial pH Adjuster",
                     "Industrial Solvent", "Oxidizing Agent/Bleach", "Industrial Bio-Solvent"],
    })
    kept, dropped = apply_exclusions(db, ["bleach", "ethanol", "d-limonene"])

    assert set(kept["Ingredient"]) == {"Monoethanolamine (MEA)", "Methyl Soyate"}
    assert "Sodium Hypochlorite" in dropped


def _industrial_db():
    rows = [
        ("D-Limonene", 2.4, 100, 92, "Industrial Solvent"),
        ("Corn Ethanol (industrial)", 1.0, 95, 76, "Industrial Solvent"),
        ("Sodium Metasilicate", 0.9, 0, 88, "Industrial Cleaner/Builder"),
        ("Sodium Hypochlorite", 0.8, 0, 88, "Industrial Disinfectant/Bleach"),
        ("Methyl Soyate", 1.2, 100, 80, "Industrial Bio-Solvent"),
    ]
    return pd.DataFrame(
        [{"Ingredient": n, "Cost_USD_kg": c, "Bio_based_pct": b, "Performance_Score": p,
          "Function": f, "Vertical": "industrial", "REACH_Flag": "Green"} for n, c, b, p, f in rows]
    )


def _patch_controller(monkeypatch, controller_module, pools_seen):
    def fake_run_optimization(db, max_cost, min_bio, min_perf, max_concentration=1.0, vertical="all"):
        names = list(db["Ingredient"])
        pools_seen.append(names)
        # Mimic the real optimizer: the cheapest pool picks the bleach blend when bleach is available.
        blend = {k: v for k, v in REPORTED_BLEND.items() if k in names}
        if "Sodium Hypochlorite" not in names:
            blend = {n: round(100 / len(names), 1) for n in names}
        return OptResult(success=bool(blend), blend=blend, cost_per_kg=1.5, bio_pct=78.0,
                         perf_score=85.0, status="Optimal", vertical=vertical)

    monkeypatch.setenv("LLM_PROVIDER", "regex")
    monkeypatch.setattr(controller_module, "load_db", _industrial_db)
    monkeypatch.setattr(controller_module, "filter_db_by_vertical", lambda db, vertical: db)
    monkeypatch.setattr(controller_module, "run_optimization", fake_run_optimization)
    for name in ("compute_ecometrics", "get_blend_report", "generate_vertical_regulatory_report",
                 "predict_stability", "calculate_carbon_credits", "run_certification_oracle",
                 "score_blend_solvents", "comptox_screen_blend"):
        monkeypatch.setattr(controller_module, name, lambda *a, **k: None)
    monkeypatch.setattr(controller_module, "run_agent_swarm", lambda result, parsed: [])
    monkeypatch.setattr(controller_module.memory, "record", lambda *a, **k: None)


def test_controller_never_returns_a_critical_blend(monkeypatch):
    import api.controller as controller_module

    pools = []
    _patch_controller(monkeypatch, controller_module, pools)
    response = controller_module.controller.run(
        "General-purpose hard-surface cleaner concentrate for industrial maintenance, low odor, under $6/kg.",
        "industrial", 1000, "single", {},
    )

    blend = response["result"]["blend"]
    assert "Sodium Hypochlorite" not in blend
    assert response["meta"]["safety_removed"] == ["Sodium Hypochlorite"]
    assert response["interactions"]["critical_count"] == 0
    assert len(pools) == 2


def test_controller_honours_brief_exclusions(monkeypatch):
    import api.controller as controller_module

    pools = []
    _patch_controller(monkeypatch, controller_module, pools)
    response = controller_module.controller.run(
        "Industrial degreaser concentrate. No bleach, no ethanol, no d-limonene. Under $6/kg.",
        "industrial", 1000, "single", {},
    )

    assert set(pools[0]) == {"Sodium Metasilicate", "Methyl Soyate"}
    assert set(response["result"]["blend"]) <= {"Sodium Metasilicate", "Methyl Soyate"}
    assert response["meta"]["excluded_terms"] == ["bleach", "ethanol", "d-limonene"]


def test_controller_withholds_blend_when_safety_check_errors(monkeypatch):
    import api.controller as controller_module

    _patch_controller(monkeypatch, controller_module, [])
    monkeypatch.setattr(controller_module, "check_interactions",
                        lambda *a, **k: (_ for _ in ()).throw(RuntimeError("boom")))
    response = controller_module.controller.run(
        "Hard-surface cleaner, under $6/kg.", "industrial", 1000, "single", {},
    )

    assert response["result"]["success"] is False
    assert response["result"]["status"] == "SafetyBlocked"
    assert response["result"]["blend"] == {}


def test_refine_keeps_original_exclusions(monkeypatch):
    import api.controller as controller_module

    pools = []
    _patch_controller(monkeypatch, controller_module, pools)
    first = controller_module.controller.run(
        "Industrial degreaser. No bleach, no ethanol, no d-limonene.", "industrial", 1000, "single", {},
    )
    controller_module.controller.refine(first, "make it cheaper", "industrial", 1000, "single")

    assert "Sodium Hypochlorite" not in pools[-1]
    assert "Corn Ethanol (industrial)" not in pools[-1]


def test_static_regulatory_agent_makes_no_manufacturing_claim():
    from modules.agents import _swarm_fallback
    from modules.llm_parser import ParseResult

    result = OptResult(success=True, blend=REPORTED_BLEND, cost_per_kg=1.5, bio_pct=78,
                       perf_score=85, status="Optimal", vertical="industrial")
    parsed = ParseResult.__new__(ParseResult)
    parsed.application_type = "industrial"
    text = " ".join(_swarm_fallback(result, parsed))

    assert "immediate" not in text.lower()
    assert "not a safety or regulatory clearance" in text


# ── Pareto optimizer gate (covers /optimize/pareto, the Lab and controller pareto mode) ──

def _pareto_stub(monkeypatch, frontiers):
    """Make _run_pareto_core return the given frontiers in turn, recording each call's exclusions."""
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


NITRIC = {"Nitric Acid (industrial)": 49.2, "Methyl Soyate": 47.2, "Sodium Metasilicate": 3.6}
SAFE = {"Methyl Soyate": 60.0, "Sodium Metasilicate": 40.0}


def test_pareto_reoptimizes_without_the_oxidizer(monkeypatch):
    po, calls = _pareto_stub(monkeypatch, [[NITRIC, SAFE], [SAFE]])
    r = po.run_pareto_optimization(pd.DataFrame(), 6.0, 0.0, 0.0, vertical="industrial",
                                   exclude_ingredients=["bleach"])

    assert r.success
    assert calls == [["bleach"], ["bleach", "Nitric Acid (industrial)"]]
    assert all(s.safety["critical"] == 0 for s in r.frontier)
    assert r.recommended.blend == SAFE
    assert any(n.startswith("Safety: critical interaction") for n in r.notes)


def test_pareto_withholds_solutions_still_unsafe_after_retries(monkeypatch):
    po, _ = _pareto_stub(monkeypatch, [[NITRIC, SAFE]] * 10)
    # The stub ignores exclusions, so the nitric blend survives every retry and must be dropped.
    r = po.run_pareto_optimization(pd.DataFrame(), 6.0, 0.0, 0.0, vertical="industrial")

    assert r.success
    assert [s.blend for s in r.frontier] == [SAFE]
    assert r.recommended.blend == SAFE
    assert r.n_solutions == 1


def test_pareto_fails_when_every_solution_is_unsafe(monkeypatch):
    po, _ = _pareto_stub(monkeypatch, [[REPORTED_BLEND]] * 10)
    r = po.run_pareto_optimization(pd.DataFrame(), 6.0, 0.0, 0.0, vertical="industrial")

    assert not r.success
    assert r.frontier == [] and r.recommended is None
    assert "critical" in r.error_msg


def test_pareto_fails_closed_when_check_errors(monkeypatch):
    import modules.interaction_checker as ic

    po, _ = _pareto_stub(monkeypatch, [[SAFE]])
    monkeypatch.setattr(ic, "check_interactions", lambda *a, **k: (_ for _ in ()).throw(RuntimeError("boom")))
    r = po.run_pareto_optimization(pd.DataFrame(), 6.0, 0.0, 0.0, vertical="industrial")

    assert not r.success and r.frontier == []


def test_pareto_endpoint_expands_exclusion_synonyms(monkeypatch):
    from fastapi.testclient import TestClient
    import api.main as main_module
    import modules.pareto_optimizer as po

    seen = {}

    def fake_run(db, *args, **kwargs):
        seen["names"] = set(db["Ingredient"])
        return po.ParetoResult(success=False, frontier=[], recommended=None, n_solutions=0,
                               backend="stub", error_msg="stub")

    monkeypatch.setattr(po, "run_pareto_optimization", fake_run)
    resp = TestClient(main_module.app).post("/api/v1/optimize/pareto", json={
        "vertical": "industrial", "exclude_ingredients": ["bleach"],
    })

    assert resp.status_code == 200
    assert seen["names"] and not any("hypochlorite" in n.lower() for n in seen["names"])


# ── Bayesian and MOBO gate: unsafe sampled candidates are dropped before selection ──

def _candidates(*blends):
    return [(b, 1.0, 50.0, 80.0) for b in blends]


def _stub_sampler(monkeypatch, module, cands):
    monkeypatch.setattr(module, "sample_feasible_candidates_with_relaxation", lambda *a, **k: list(cands))


def test_screen_candidates():
    from modules.bayesian_optimizer import screen_candidates

    safe, err = screen_candidates(_candidates(REPORTED_BLEND, SAFE, NITRIC), "industrial")
    assert [c[0] for c in safe] == [SAFE] and err is None

    safe, err = screen_candidates(_candidates(REPORTED_BLEND), "industrial")
    assert safe == [] and "critical" in err


def test_bayesian_never_selects_an_unsafe_candidate(monkeypatch):
    import modules.bayesian_optimizer as bo

    # The unsafe blends score best on the objective, so they would win without the gate.
    _stub_sampler(monkeypatch, bo, _candidates(REPORTED_BLEND, NITRIC, SAFE))
    monkeypatch.setattr(bo, "_composite_objective", lambda b, db: 0.1 if b == SAFE else 0.9)
    result, state = bo.run_bayesian_optimization(_industrial_db(), 6.0, 0.0, 0.0, vertical="industrial")

    assert result.success and result.blend == SAFE
    assert state.blend_history == [SAFE]


def test_bayesian_fails_when_every_candidate_is_unsafe(monkeypatch):
    import modules.bayesian_optimizer as bo

    _stub_sampler(monkeypatch, bo, _candidates(REPORTED_BLEND, NITRIC))
    result, state = bo.run_bayesian_optimization(_industrial_db(), 6.0, 0.0, 0.0, vertical="industrial")

    assert not result.success and result.blend == {}
    assert "critical" in result.error_msg
    assert state.blend_history == []


def test_mobo_never_selects_an_unsafe_candidate(monkeypatch):
    import modules.mobo_optimizer as mo

    monkeypatch.setattr(mo, "MOBO_OK", True)
    monkeypatch.setattr(mo, "_reference_point", lambda *a: None)       # torch-only helpers
    monkeypatch.setattr(mo, "_hypervolume", lambda *a: 0.0)
    monkeypatch.setattr(mo, "_objective_vector", lambda b, db, c, bio, p: (50.0, [0.0, 0.0, 0.0, 0.0]))
    monkeypatch.setattr(mo, "_blend_to_features", lambda b, db, cols: __import__("numpy").zeros(1))
    _stub_sampler(monkeypatch, mo, _candidates(REPORTED_BLEND, NITRIC, SAFE))

    for _ in range(5):  # random exploration picks any candidate, so try several draws
        result, _state = mo.run_mobo_optimization(_industrial_db(), 6.0, 0.0, 0.0, vertical="industrial")
        assert result.success and result.blend == SAFE


# ── Industrial "auto" builds a complete product from a template ──

def test_select_product_template():
    from api.controller import _select_product_template as pick

    assert pick("industrial", "auto", "Hard-surface cleaner concentrate") == "hd_degreaser"
    assert pick("industrial", "auto", "Ready-to-use trigger spray cleaner") == "hard_surface_cleaner"
    assert pick("industrial", "auto", "Non-aqueous solvent degreaser") == "solvent_degreaser"
    assert pick("industrial", "single", "Hard-surface cleaner") is None
    assert pick("personal_care", "auto", "Body wash") is None


def test_low_odor_brief_drops_terpene_solvents():
    from api.controller import _apply_brief_filters

    filtered = _apply_brief_filters(_industrial_db(), "Low-odor hard-surface cleaner")
    assert "D-Limonene" not in set(filtered["Ingredient"])
    assert "Methyl Soyate" in set(filtered["Ingredient"])


def test_low_odor_brief_drops_peracetic_acid():
    from api.controller import _apply_brief_filters

    db = _industrial_db()
    if "Peracetic Acid" not in set(db["Ingredient"]):
        import pandas as pd
        db = pd.concat([db, db.iloc[[0]].assign(Ingredient="Peracetic Acid")], ignore_index=True)
    filtered = _apply_brief_filters(db, "Low-odor hard-surface cleaner")
    assert "Peracetic Acid" not in set(filtered["Ingredient"])
    assert "Peracetic Acid" in set(_apply_brief_filters(db, "Hard-surface cleaner")["Ingredient"])


def test_industrial_auto_uses_the_degreaser_template(monkeypatch):
    import api.controller as controller_module
    import modules.pareto_optimizer as po

    _patch_controller(monkeypatch, controller_module, [])
    seen = {}

    def fake_pareto(db, max_cost, min_bio, min_perf, **kwargs):
        seen.update(kwargs)
        sol = po.ParetoSolution(blend={"Water": 85.0, "Methyl Soyate": 15.0}, cost_per_kg=0.4,
                                bio_pct=15.0, perf_score=86.0, eco_score=None, solution_id=0)
        return po.ParetoResult(success=True, frontier=[sol], recommended=sol, n_solutions=1, backend="stub")

    monkeypatch.setattr(controller_module, "run_pareto_optimization", fake_pareto)
    response = controller_module.controller.run(
        "Degreaser concentrate, no bleach.", "industrial", 1000, "auto", {},
    )

    assert seen["product_template"] == "hd_degreaser"
    assert response["result"]["blend"]["Water"] == 85.0
    assert response["meta"]["product_template"] == "hd_degreaser"


# ── Concentrated oxidizers / caustics, and complete products from the Pareto API ──

LIVE_PERACID = {"Peracetic Acid": 84.2, "Sodium Metasilicate": 8.4, "Methyl Soyate": 4.9,
                "Potassium Carbonate (industrial)": 2.5}
LIVE_CAUSTIC = {"Methyl Soyate (industrial)": 45.1, "Potassium Hydroxide": 23.8, "Soy Methyl Ester": 21.1,
                "Sodium Metasilicate": 6.3, "Methyl Soyate": 2.7, "Pine Oil": 1.1}


def test_concentrated_peracid_and_caustic_blends_are_critical():
    assert check_interactions(LIVE_PERACID, "industrial").critical_count >= 2
    assert check_interactions(LIVE_CAUSTIC, "industrial").critical_count >= 1
    assert check_interactions({"Hydrogen Peroxide 35% (industrial)": 40, "Methyl Soyate": 60},
                              "industrial").critical_count == 1


def test_sanitizer_and_ph_adjust_levels_are_not_flagged():
    degreaser = {"Water": 85.0, "Methyl Soyate": 10.0, "Alkyl Glucoside (industrial C8-C16)": 3.0,
                 "Sodium Metasilicate": 1.0, "Peracetic Acid": 0.2, "Potassium Hydroxide": 0.8}
    oxygen_cleaner = {"Water": 80.0, "Hydrogen Peroxide 35% (industrial)": 10.0,
                      "Alkyl Glucoside (industrial C8-C16)": 5.0, "Sodium Carbonate": 5.0}
    assert check_interactions(degreaser, "industrial").safe
    assert check_interactions(oxygen_cleaner, "industrial").critical_count == 0


def _capture_pareto_endpoint(monkeypatch):
    import modules.pareto_optimizer as po

    seen = {}

    def fake_run(db, *args, **kwargs):
        seen.update(kwargs)
        return po.ParetoResult(success=False, frontier=[], recommended=None, n_solutions=0,
                               backend="stub", error_msg="stub")

    monkeypatch.setattr(po, "run_pareto_optimization", fake_run)
    return seen


def test_pareto_endpoint_builds_complete_product_by_default(monkeypatch):
    from fastapi.testclient import TestClient
    import api.main as main_module

    seen = _capture_pareto_endpoint(monkeypatch)
    client = TestClient(main_module.app)

    client.post("/api/v1/optimize/pareto", json={"vertical": "industrial"})
    assert seen["product_template"] == "hd_degreaser"

    client.post("/api/v1/optimize/pareto", json={"vertical": "industrial", "target_function": "surfactant"})
    assert seen["product_template"] is None

    client.post("/api/v1/optimize/pareto", json={"vertical": "industrial", "require_complete_product": False})
    assert seen["product_template"] is None


def test_controller_pareto_mode_builds_complete_product():
    from api.controller import _select_product_template as pick

    assert pick("food", "pareto", "Plant milk emulsifier") == "plant_based_beverage"
    assert pick("food", "auto", "Plant milk emulsifier") is None
