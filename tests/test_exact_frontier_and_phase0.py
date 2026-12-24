"""Exact MOMILP frontier, substance grouping, and the Phase-0 correctness fixes
(safety regression suite, carbon-passport data quality, vessel sizing, lookup)."""
import pandas as pd
import pytest

from modules.pareto_optimizer import run_pareto_optimization
from modules.substance_registry import substance_key, chemical_family, grade_groups, family_groups
from modules.verticals import filter_db_by_vertical

DB = pd.read_csv("data/ingredients_db.csv")
LAUNDRY = filter_db_by_vertical(DB, "fabric_laundry")


def _laundry(**kw):
    return run_pareto_optimization(LAUNDRY, 999, 0, 0, vertical="fabric_laundry",
                                   target_function="surfactant", **kw)


def _dominates(a, b):
    ge = (a.cost_per_kg <= b.cost_per_kg and a.bio_pct >= b.bio_pct and a.perf_score >= b.perf_score)
    gt = (a.cost_per_kg < b.cost_per_kg or a.bio_pct > b.bio_pct or a.perf_score > b.perf_score)
    return ge and gt


# ── Exact frontier ────────────────────────────────────────────────────────────

def test_functional_system_uses_exact_backend_and_is_deterministic():
    r1, r2 = _laundry(), _laundry()
    assert r1.success and r1.backend == "exact_milp"
    assert [s.blend for s in r1.frontier] == [s.blend for s in r2.frontier]
    assert r1.recommended.blend == r2.recommended.blend
    assert r1.provenance["deterministic"] is True
    assert r1.provenance["pool_sha256"] == r2.provenance["pool_sha256"]


def _meets_registry_rules(sol, cap=70.0):
    names = list(sol.blend)
    fam_ok = all(sum(sol.blend[names[i]] for i in m) <= cap + 0.01 for m in family_groups(names).values())
    return not grade_groups(names) and fam_ok and len(names) <= 10 and min(sol.blend.values()) >= 0.49


def test_no_nsga3_point_dominates_the_exact_frontier():
    exact, ga = _laundry(), _laundry(solver="nsga3")
    assert ga.backend == "nsga3"
    # NSGA-III does not know the registry rules; it stacks grades of one substance.
    assert any(not _meets_registry_rules(g) for g in ga.frontier)
    comparable = [g for g in ga.frontier if _meets_registry_rules(g)]
    for g in comparable:
        assert not any(_dominates(g, e) for e in exact.frontier), g


def test_exact_frontier_is_internally_nondominated():
    r = _laundry()
    for a in r.frontier:
        assert not any(_dominates(b, a) for b in r.frontier if b is not a)


def test_one_grade_per_substance_and_family_caps():
    r = _laundry()
    for sol in r.frontier:
        names = list(sol.blend)
        assert not grade_groups(names), sol.blend                # no two grades of one substance
        for fam, members in family_groups(names).items():
            assert sum(sol.blend[names[i]] for i in members) <= 70.0 + 0.01, (fam, sol.blend)
        assert max(sol.blend.values()) <= 70.0 + 0.01
        assert min(sol.blend.values()) >= 0.5 - 0.01             # minimum dose
        assert 2 <= len(sol.blend) <= 10
        assert abs(sum(sol.blend.values()) - 100) < 0.1


def test_exact_infeasibility_is_reported_not_handed_to_a_heuristic():
    r = run_pareto_optimization(LAUNDRY, 0.01, 100, 100, vertical="fabric_laundry", target_function="surfactant")
    assert not r.success and r.backend == "exact_milp"
    assert "proves" in r.error_msg


def test_unknown_solver_is_rejected():
    r = _laundry(solver="simplex-ish")
    assert not r.success and "Unknown solver" in r.error_msg


# ── Substance registry ────────────────────────────────────────────────────────

@pytest.mark.parametrize("name,key", [
    ("Lecithin (food grade)", "lecithin"),
    ("Sodium Laureth Sulfate (fabric)", "sodium laureth sulfate"),
    ("Sodium Lauryl Ether Sulfate (laundry)", "sodium laureth sulfate"),
    ("SLES 3EO (laundry)", "sodium laureth sulfate 3eo"),
    ("Alkyl Polyglucose C12-14 (fabric)", "alkyl polyglucoside c12-14"),
    ("Antifungal Active Zinc Pyrithione", "zinc pyrithione"),
    ("Caprylic Acid (bio)", "caprylic acid"),
])
def test_substance_key(name, key):
    assert substance_key(name) == key


def test_chain_length_grades_stay_distinct():
    assert substance_key("Alkyl Polyglycoside C8-10") != substance_key("Alkyl Polyglycoside C12-16")
    assert chemical_family("Alkyl Polyglycoside C8-10") == chemical_family("Lauryl Glucoside") == "alkyl polyglucoside"
    assert chemical_family("SLES 7EO (laundry)") == "alkyl ether sulfate"
    assert chemical_family("Sodium Lauryl Sulfate (fabric)") == "alkyl sulfate"


# ── Safety regression suite: these four must always fire ─────────────────────

@pytest.mark.parametrize("blend,severity", [
    ({"Sodium Lauryl Sulfate": 12, "Cetrimonium Chloride": 3, "Water": 85}, "HIGH"),
    ({"Zinc Pyrithione": 1, "Behentrimonium Chloride": 2, "Water": 97}, "MEDIUM"),
    ({"Methylparaben": 0.2, "Polysorbate 80": 3, "Water": 96.8}, "MEDIUM"),
    ({"Sodium Hypochlorite": 5, "Citric Acid": 2, "Water": 93}, "CRITICAL"),
])
def test_incompatibility_regression_suite(blend, severity):
    from modules.interaction_checker import check_interactions
    flags = check_interactions(blend, "personal_care").flags
    assert any(f.severity == severity for f in flags), blend


# ── Carbon passport data quality ─────────────────────────────────────────────

def test_passport_flags_unresolved_and_gives_water_no_credit():
    from modules.carbon_passport import generate_carbon_passport, UNRESOLVED_PROXY_EF
    p = generate_carbon_passport({"Unobtainium Ester XQ-9": 50, "Lecithin": 50}, DB, use_simulation=False)
    assert p.data_quality["unresolved_ingredients"] == ["Unobtainium Ester XQ-9"]
    assert p.data_quality["matched_by_substance"]["Lecithin"].startswith("Lecithin")
    assert p.carbon_intensity_grade.endswith("(provisional)")
    fake = next(e for e in p.ingredient_emissions if e.ingredient == "Unobtainium Ester XQ-9")
    assert fake.emission_factor == UNRESOLVED_PROXY_EF and fake.avoided_emissions == 0
    assert all(o["ingredient"] != "Unobtainium Ester XQ-9" for o in p.reduction_opportunities)

    w = generate_carbon_passport({"Sodium Lauryl Sulfate": 12, "Water": 88}, DB, use_simulation=False)
    water = next(e for e in w.ingredient_emissions if e.ingredient == "Water")
    assert water.avoided_emissions == 0
    assert w.avoided_emissions <= w.total_pcf
    assert w.data_quality["unresolved_ingredients"] == []


def test_builtin_passport_does_not_cite_ecoinvent():
    from modules.carbon_passport import generate_carbon_passport
    p = generate_carbon_passport({"Water": 90, "Glycerol": 10}, DB, use_simulation=False)
    if p.computation_engine == "builtin_factors":
        assert "ecoinvent 3.9" not in p.methodology and "not ecoinvent" in p.methodology


# ── Digital twin vessel sizing ───────────────────────────────────────────────

def test_one_tonne_batch_needs_more_than_a_pilot_vessel():
    from modules.digital_twin import _scale_tier, _vessel_text
    assert _scale_tier(500) == "pilot"
    assert _scale_tier(1000) == "production"
    assert "1.33 m³" in _vessel_text("production", 1000)
    assert _scale_tier(1) == "lab"


# ── Ingredient lookup ────────────────────────────────────────────────────────

def test_lookup_normalises_and_does_not_cache_transient_errors(monkeypatch):
    from modules import pubchem, gsrs
    pubchem._CACHE.clear()
    monkeypatch.setattr(gsrs, "lookup", lambda q: None)      # no network in tests
    sent = []

    def busy(query):
        sent.append(query)
        raise RuntimeError("PubChem HTTP Error 503 PUGREST.ServerBusy")

    monkeypatch.setattr(pubchem, "_get_compounds", busy)
    r = pubchem.lookup("Caprylic Acid (bio)")
    assert "503" in r.error and "Caprylic Acid (bio)" not in pubchem._CACHE

    class C:
        cid, synonyms, molecular_weight = 379, ["124-07-2"], "144.21"
        isomeric_smiles, iupac_name, molecular_formula, inchikey = "CCCCCCCC(=O)O", "octanoic acid", "C8H16O2", "X"

    sent.clear()
    monkeypatch.setattr(pubchem, "_get_compounds", lambda q: sent.append(q) or ([C()] if q == "caprylic acid" else []))
    r = pubchem.lookup("Caprylic Acid (bio)")
    assert r.cas == "124-07-2" and r.query == "caprylic acid" and sent == ["Caprylic Acid (bio)", "caprylic acid"]

    monkeypatch.setattr(pubchem, "_get_compounds", lambda q: [])
    r = pubchem.lookup("Xanthan Gum")
    assert r.substance_type == "uvcb/polymer" and "GSRS" in r.error
    pubchem._CACHE.clear()
