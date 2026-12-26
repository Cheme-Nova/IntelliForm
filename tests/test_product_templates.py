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
        # A role may be in two phases only when name filters split it between them
        roles = [r for p in t["phases"] if not p.get("include_name_patterns")
                 for r in p["functions_allowed"]]
        assert len(roles) == len(set(roles)), f"{name}: a role is in two phases"
        lo = sum(p["min_pct"] for p in t["phases"] if p["name"] != t["qs_phase"] and p["required"])
        qs = next(p for p in t["phases"] if p["name"] == t["qs_phase"])
        assert lo + qs["min_pct"] <= 100, f"{name}: phase minimums exceed 100%"
    assert {t["product_type"] for t in list_templates("personal_care")} == {
        "ow_cream", "ow_lotion", "sulfate_free_shampoo", "rinse_off_conditioner"}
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


@pytest.fixture(scope="module")
def conditioner():
    return run_pareto_optimization(PC, 999.0, 0.0, 0.0, vertical="personal_care",
                                   product_template="rinse_off_conditioner")


def test_conditioner_is_silicone_free(conditioner):
    r = conditioner
    assert r.success and r.frontier, r.error_msg
    excluded = next(n for n in r.notes if n.startswith("Excluded by rinse_off_conditioner"))
    # Caught by function label, not by name
    assert "Bis-PEG-18 Methyl Ether Dimethyl Silane" in excluded
    sil = PC[PC["Primary_Function"].fillna("").str.contains("silicone", case=False)
             | PC["Ingredient"].str.contains("methicone|silox|silane|silicone", case=False)]["Ingredient"]
    for sol in r.frontier:
        assert not set(sol.blend) & set(sil), sol.blend


def test_conditioner_has_cationic_surfactant_and_fatty_alcohol(conditioner):
    t = get_template("rinse_off_conditioner")
    ranges = {p["name"]: p for p in t["phases"]}
    for sol in conditioner.frontier:
        for ph, c in sol.function_coverage.items():
            if ranges[ph]["required"]:
                assert c["status"] == "met", (ph, c, sol.blend)
        cat = sol.phase_breakdown["Cationic surfactant"]
        assert cat and not any("Guar" in k or "Polyquaternium" in k for k in cat), cat
        assert all("Alcohol" in k for k in sol.phase_breakdown["Fatty alcohol"])
        assert not any("Alcohol" in k for k in sol.phase_breakdown.get("Conditioning oils / esters", {}))


def test_function_exclusion_drops_silicone_labels():
    from modules.product_templates import template_pool
    pool, dropped = template_pool(PC, get_template("rinse_off_conditioner"))
    assert "Magnesium Aluminum Silicate" in set(pool["Ingredient"])  # a silicate, not a silicone
    assert "PEG-12 Dimethicone" in dropped


SYNTHETIC_POLYMERS = ["Carbomer 940", "Carbomer 980", "Acrylates/C10-30 Crosspolymer",
                      "Sodium Acrylate/Sodium Acryloyl Dimethyl Taurate Copolymer", "Polyquaternium-7"]
PLANT_POLYMERS = ["Polyquaternium-10", "Guar Hydroxypropyltrimonium Chloride", "Xanthan Gum",
                  "Hydroxyethyl Cellulose", "Sodium Hyaluronate Crosspolymer",
                  "Cassia Hydroxypropyltrimonium Chloride", "Starch Hydroxypropyltrimonium Chloride"]


def test_conditioner_drops_synthetic_polymers_keeps_plant_polymers():
    from modules.product_templates import template_pool
    pool, dropped = template_pool(PC, get_template("rinse_off_conditioner"))
    kept = set(pool["Ingredient"])
    assert set(SYNTHETIC_POLYMERS) <= set(dropped)
    assert not set(SYNTHETIC_POLYMERS) & kept
    assert set(PLANT_POLYMERS) <= kept


def test_conditioner_frontier_has_no_synthetic_polymers(conditioner):
    for sol in conditioner.frontier:
        assert not set(sol.blend) & set(SYNTHETIC_POLYMERS), sol.blend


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


def test_no_vertical_has_no_coverage():
    r = run_pareto_optimization(PC, 10.0, 80.0, 0.0)
    assert r.product_template is None
    assert all(s.function_coverage is None for s in r.frontier)


def test_template_and_target_function_conflict():
    r = run_pareto_optimization(PC, 10.0, 80.0, 0.0, vertical="personal_care",
                                target_function="emulsifier", product_template="ow_cream")
    assert not r.success and "not both" in r.error_msg


def test_unknown_template():
    r = _run("no_such_product")
    assert not r.success and "ow_cream" in r.error_msg and "ag_ec" in r.error_msg


# ── Step 4: every vertical ───────────────────────────────────────────────────

from modules.product_templates import DEFAULT_TEMPLATE_BY_VERTICAL  # noqa: E402

VERTICALS = ["personal_care", "industrial", "fabric_laundry", "agricultural",
             "paint_coatings", "pharmaceutical", "food"]


def test_every_vertical_has_three_templates_and_a_default():
    for v in VERTICALS:
        names = {t["product_type"] for t in list_templates(v)}
        assert len(names) >= 3, v
        assert DEFAULT_TEMPLATE_BY_VERTICAL[v] in names


@pytest.mark.parametrize("name,primary,vertical,role", [
    ("Polyethylene Glycol 400", "Pharma Solubilizer", "pharmaceutical", "solvent"),
    ("Microcrystalline Cellulose PH102", "Pharma Filler/Disintegrant", "pharmaceutical", "filler"),
    ("Magnesium Stearate (pharma)", "Pharma Lubricant", "pharmaceutical", "lubricant"),
    ("Sodium Metasilicate", "Industrial Cleaner/Builder", "industrial", "builder"),
    ("Sodium Xylenesulfonate", "Industrial Hydrotrope", "industrial", "coupling"),
    ("Protease (subtilisin)", "Stain Removal Enzyme", "fabric_laundry", "enzyme"),
    ("Fragrance (citrus bio)", "Fabric/Personal Care Fragrance", "fabric_laundry", "fragrance"),
    ("Titanium Dioxide (rutile)", "Paint/Coatings Pigment/Opacifier", "paint_coatings", "pigment"),
    ("Cobalt Dryer", "Paint/Coatings Drier", "paint_coatings", "drier"),
    ("Tocopherols Mixed (food)", "Food Antioxidant", "food", "active"),
    ("Pea Protein Isolate", "Food Protein/Emulsifier", "food", "protein"),
    ("Methylated Seed Oil", "Agri MSO Adjuvant", "agricultural", "adjuvant"),
])
def test_classify_role_other_verticals(name, primary, vertical, role):
    assert classify_role(name, primary, vertical=vertical) == role


def _template_run(name, max_cost=999.0, min_bio=0.0, min_perf=0.0):
    t = get_template(name)
    pool = filter_db_by_vertical(DB, t["vertical"])
    return t, run_pareto_optimization(pool, max_cost, min_bio, min_perf, vertical=t["vertical"],
                                      product_template=name)


@pytest.mark.parametrize("name", [n for n, t in PRODUCT_TEMPLATES.items() if t["vertical"] != "personal_care"])
def test_every_template_builds_complete_blends(name):
    t, r = _template_run(name)
    assert r.success and r.frontier, r.error_msg
    ranges = {p["name"]: p for p in t["phases"]}
    for sol in r.frontier:
        assert abs(sum(sol.blend.values()) - 100.0) < 0.2
        assert (WATER in sol.blend) == t["water_based"]
        for ph, c in sol.function_coverage.items():
            if ranges[ph]["required"]:
                assert c["status"] == "met", (name, ph, c)
            assert c["status"] in ("met", "optional"), (name, ph, c)


def test_non_water_qs_phase_takes_the_remainder():
    t, r = _template_run("ag_ec")
    qs = next(p for p in t["phases"] if p["name"] == t["qs_phase"])
    for sol in r.frontier:
        total = sum(sol.phase_breakdown[t["qs_phase"]].values())
        assert qs["min_pct"] - 0.6 <= total <= qs["max_pct"] + 0.6


def test_tablet_filler_has_no_oils():
    _t, r = _template_run("ir_tablet")
    for sol in r.frontier:
        assert not any("oil" in k.lower() or "triglycer" in k.lower() for k in sol.blend)


def test_infeasible_targets_say_what_is_reachable():
    _t, r = _template_run("latex_paint_interior", min_bio=60.0, min_perf=80.0)
    assert not r.success and "Best reachable" in r.error_msg


# ── HLB matching (O/W emulsions) ─────────────────────────────────────────────

from modules.process_model import hlb_balance, ingredient_props  # noqa: E402


@pytest.mark.parametrize("template", ["ow_cream", "ow_lotion"])
def test_emulsifier_hlb_matches_oil_phase(template):
    r = _run(template)
    assert r.success and r.frontier
    tol = PRODUCT_TEMPLATES[template]["hlb_match"]
    for sol in r.frontier:
        h, req = hlb_balance(ingredient_props(sol.blend, PC))
        assert h is not None and req is not None
        assert abs(h - req) <= tol["tolerance"] + 0.05, (sol.blend, h, req)
        assert h >= tol["min_hlb"] - 0.05, (sol.blend, h)
    assert any("HLB" in n for n in r.notes)


def test_recommended_cream_has_no_hlb_risk():
    from modules.digital_twin import simulate_manufacturing
    r = _run("ow_cream")
    d = simulate_manufacturing(r.recommended.blend, DB, batch_kg=1000, product_template="ow_cream")
    assert not any("HLB" in x.factor for x in d.scale_up_risks)


def test_cream_has_a_real_ph_adjuster(cream):
    for sol in cream.frontier:
        assert sol.function_coverage["pH adjuster"]["status"] == "met"
        phase = sol.phase_breakdown["pH adjuster"]
        adj = sum(v for k, v in phase.items() if classify_role(
            k, DB.drop_duplicates("Ingredient").set_index("Ingredient").loc[k, "Primary_Function"]) == "ph_adjuster")
        assert adj >= 0.5 * sum(phase.values()) - 0.01, phase


def test_recommended_cream_has_no_ph_risk(cream):
    from modules.digital_twin import simulate_manufacturing
    d = simulate_manufacturing(cream.recommended.blend, DB, batch_kg=1000, product_template="ow_cream")
    assert not any("pH" in x.factor for x in d.scale_up_risks), [x.factor for x in d.scale_up_risks]


def test_food_emulsifiers_have_hlb_data():
    food = filter_db_by_vertical(DB, "food")
    props = [p for p in ingredient_props({n: 1.0 for n in food["Ingredient"]}, food) if p.role == "emulsifier"]
    known = {p.name for p in props if p.hlb is not None}
    assert {"Lecithin (food grade)", "Mono/Diglycerides (food)", "DATEM",
            "SSL (Sodium Stearoyl Lactylate)", "Sucrose Cocoate"} <= known
    assert len(known) >= 13


def test_beverage_hlb_matched_when_it_has_oil():
    t, r = _template_run("plant_based_beverage")
    assert r.success and r.frontier
    tol = t["hlb_match"]
    food = filter_db_by_vertical(DB, "food")
    for sol in r.frontier:
        if not sol.phase_breakdown.get("Oil"):
            continue
        h, req = hlb_balance(ingredient_props(sol.blend, food))
        assert h is not None and abs(h - req) <= tol["tolerance"] + 0.05 and h >= tol["min_hlb"] - 0.05


def test_food_oils_have_required_hlb_data():
    food = filter_db_by_vertical(DB, "food")
    oils = {p.name: p for p in ingredient_props({n: 1.0 for n in food["Ingredient"]}, food) if p.role == "oil"}
    for name in ("Caprylic Acid (food)", "Capric Acid (food)", "Arachidic Acid (food)",
                 "Behenic Acid (food)", "Medium Chain Fatty Acid Blend"):
        assert "required HLB" not in oils[name].defaulted, name


def test_plant_based_beverage_has_no_animal_ingredients():
    import re
    _t, r = _template_run("plant_based_beverage")
    assert r.success and r.frontier
    animal = re.compile(r"whey|casein|\begg\b|albumen|gelatin|omega-3", re.I)
    for sol in r.frontier:
        assert not [k for k in sol.blend if animal.search(k)], sol.blend
    assert any("Whey Protein Isolate" in n for n in r.notes)


def test_preservatives_weak_at_target_ph_are_excluded(cream):
    for sol in cream.frontier:
        assert not {"Sodium Benzoate", "Levulinic Acid (bio)"} & set(sol.blend), sol.blend
    assert any("not effective at target pH" in n for n in cream.notes)


def test_no_template_uses_iodine_as_a_preservative():
    """PVP-iodine tints products and stains surfaces and fabric; no biocide phase may pick it."""
    import re
    from modules.product_templates import PRODUCT_TEMPLATES

    for name, tpl in PRODUCT_TEMPLATES.items():
        for phase in tpl["phases"]:
            if "biocide" not in phase["functions_allowed"]:
                continue
            pats = phase.get("exclude_name_patterns") or []
            assert any(re.search(p, "Iodine (PVP-I industrial)", re.I) for p in pats), (name, phase["name"])


@pytest.mark.parametrize("name,role", [
    ("Behenamidopropyl Dimethylamine", "conditioning"),
    ("Isoamyl Laurate", "oil"),
    ("Hemisqualane (bio)", "oil"),
    ("Heptyl Undecylenate", "oil"),
    ("Coco-Caprylate/Caprate", "oil"),
    ("Cassia Hydroxypropyltrimonium Chloride", "conditioning"),
    ("Starch Hydroxypropyltrimonium Chloride", "conditioning"),
])
def test_plant_silicone_replacements_fit_the_conditioner(name, role):
    from modules.product_templates import assign_roles, template_pool
    row = PC[PC["Ingredient"] == name]
    assert len(row) == 1, name
    assert assign_roles(row).iloc[0] == role
    pool, _ = template_pool(PC, get_template("rinse_off_conditioner"))
    assert name in set(pool["Ingredient"])
