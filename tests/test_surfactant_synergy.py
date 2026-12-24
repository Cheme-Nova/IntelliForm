"""Surfactant synergy (regular-solution theory) in the exact Pareto solver."""
import math

import numpy as np
import pandas as pd
import pytest

from modules.pareto_optimizer import run_pareto_optimization
from modules.surfactant_synergy import (MAX_BONUS, ionic_class, mixed_cmc_ratio, pair_coefficient,
                                        synergy_bonus, synergy_terms)
from modules.verticals import filter_db_by_vertical

DB = pd.read_csv("data/ingredients_db.csv")


@pytest.mark.parametrize("beta", [0.0, -1.5, -3.0, -5.0])
def test_rst_solver_matches_closed_form_at_equimolar(beta):
    assert mixed_cmc_ratio(beta) == pytest.approx(math.exp(beta / 4), rel=1e-9)


def test_rst_synergy_is_largest_near_equimolar():
    assert mixed_cmc_ratio(-3, 0.5) < mixed_cmc_ratio(-3, 0.2) < 1.0


def test_credit_is_max_bonus_times_cmc_reduction_for_a_5050_binary():
    terms = synergy_terms(["Sodium Lauryl Sulfate", "Cocamidopropyl Betaine"], ["surfactant"] * 2)
    assert synergy_bonus([0.5, 0.5], terms) == pytest.approx(MAX_BONUS * (1 - math.exp(-5 / 4)))
    assert synergy_bonus([1.0, 0.0], terms) == 0.0
    assert pair_coefficient(0.0) == 0.0


@pytest.mark.parametrize("name,func,cls", [
    ("Sodium Laureth Sulfate", "surfactant", "anionic"),
    ("Cocamidopropyl Betaine", "surfactant", "amphoteric"),
    ("Decyl Glucoside", "surfactant", "nonionic"),
    ("Cetrimonium Chloride", "conditioning surfactant", "cationic"),
    ("Sodium Sulfate", "filler", None),            # not a surfactant
])
def test_ionic_class(name, func, cls):
    assert ionic_class(name, func) == cls


def test_spreading_mass_over_grades_earns_no_extra_credit():
    names = ["Sodium Lauryl Sulfate", "Sodium Laureth Sulfate", "Cocamidopropyl Betaine"]
    terms = synergy_terms(names, ["surfactant"] * 3)
    assert synergy_bonus([0.5, 0.0, 0.5], terms) == pytest.approx(synergy_bonus([0.25, 0.25, 0.5], terms))


@pytest.mark.parametrize("vertical", ["personal_care", "fabric_laundry"])
def test_exact_frontier_with_synergy(vertical):
    pool = filter_db_by_vertical(DB, vertical)
    off = run_pareto_optimization(pool, 999, 0, 0, vertical=vertical, target_function="surfactant")
    on = run_pareto_optimization(pool, 999, 0, 0, vertical=vertical, target_function="surfactant",
                                 surfactant_synergy=True)
    assert on.backend == "exact_milp" and on.success
    assert max(s.perf_score for s in on.frontier) > max(s.perf_score for s in off.frontier)
    assert all(s.synergy_bonus is not None and 0 <= s.synergy_bonus <= MAX_BONUS + 1e-6 for s in on.frontier)
    assert all(s.synergy_bonus is None for s in off.frontier)
    assert on.provenance["surfactant_synergy"] is True
    # Reported performance is recomputed from the blend, not taken from the solver's auxiliaries.
    names = list(pool["Ingredient"])
    fcol = "Primary_Function" if "Primary_Function" in pool.columns else "Function"
    terms = synergy_terms(names, pool[fcol].astype(str).tolist())
    perf = dict(zip(names, pool["Performance_Score"]))
    for s in on.frontier:
        x = np.array([s.blend.get(nm, 0.0) / 100 for nm in names])
        assert s.perf_score == pytest.approx(sum(perf[k] * v / 100 for k, v in s.blend.items())
                                             + synergy_bonus(x, terms), abs=0.15)


def test_synergy_is_deterministic():
    pool = filter_db_by_vertical(DB, "fabric_laundry")
    runs = [run_pareto_optimization(pool, 999, 0, 0, vertical="fabric_laundry", target_function="surfactant",
                                    surfactant_synergy=True) for _ in range(2)]
    assert [s.blend for s in runs[0].frontier] == [s.blend for s in runs[1].frontier]


def test_synergy_not_applied_without_a_surfactant_system():
    pool = filter_db_by_vertical(DB, "fabric_laundry")
    r = run_pareto_optimization(pool, 999, 0, 0, vertical="fabric_laundry", surfactant_synergy=True)
    assert any("not applied" in n for n in r.notes)
    assert all(s.synergy_bonus is None for s in r.frontier)
