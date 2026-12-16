"""Pareto honours the stated limits; process and reformulation notes make no unbacked claims."""
import inspect

import pandas as pd

import modules.pareto_optimizer as po
import modules.reformulation_intelligence as ri
from modules.process_model import build_process

DB = pd.read_csv("data/ingredients_db.csv")
SAFE = {"Water": 88.0, "Methyl Soyate": 10.0, "Sodium Citrate": 2.0}


def _stub_core(monkeypatch, sols):
    def fake_core(db, max_cost, min_bio, min_perf, **kwargs):
        frontier = [po.ParetoSolution(blend=dict(SAFE), cost_per_kg=c, bio_pct=b, perf_score=p,
                                      eco_score=None, solution_id=i) for i, (c, b, p) in enumerate(sols)]
        return po.ParetoResult(success=True, frontier=frontier, recommended=frontier[0],
                               n_solutions=len(frontier), backend="stub")
    monkeypatch.setattr(po, "_run_pareto_core", fake_core)


def test_pareto_withholds_solutions_below_the_stated_minimum(monkeypatch):
    # The MCP run on 2026-12-16 returned 84.9% bio-based against an 85% minimum.
    _stub_core(monkeypatch, [(0.35, 84.9, 89.0), (0.30, 86.0, 80.0), (0.40, 90.0, 74.6), (6.2, 95.0, 90.0)])
    r = po.run_pareto_optimization(pd.DataFrame(), 6.0, 85.0, 75.0, vertical="industrial")

    assert r.success
    assert [(s.bio_pct, s.perf_score) for s in r.frontier] == [(86.0, 80.0)]
    assert r.recommended is r.frontier[0] and r.n_solutions == 1
    assert any(n.startswith("Limits: withheld 3 solution(s)") for n in r.notes)


def test_pareto_fails_when_nothing_meets_the_limits(monkeypatch):
    _stub_core(monkeypatch, [(0.35, 84.9, 89.0)])
    r = po.run_pareto_optimization(pd.DataFrame(), 6.0, 85.0, 0.0, vertical="industrial")
    assert not r.success and r.frontier == []
    assert "limits" in r.error_msg


def _mix_note(blend):
    model = build_process(blend, DB, "blending", 500, "pilot")
    return next(s.notes for s in model.steps if s.name == "Low-shear mixing")


def test_mixing_note_mentions_thickener_only_when_present():
    assert "thickener" not in _mix_note(SAFE)
    assert "thickener" in _mix_note({**SAFE, "Water": 87.7, "Xanthan Gum": 0.3})


def test_reformulation_notes_do_not_assert_registry_status():
    src = inspect.getsource(ri)
    assert "REACH registered" not in src
    assert "Safer Choice listed" not in src
