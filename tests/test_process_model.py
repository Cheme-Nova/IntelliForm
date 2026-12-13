"""Composition-aware digital twin and carbon passport energy."""
import json

import pandas as pd
import pytest

from modules.carbon_passport import generate_carbon_passport, passport_to_json
from modules.digital_twin import compare_scales, simulate_manufacturing
from modules.process_model import grid_region_for

DB = pd.read_csv("data/ingredients_db.csv")

CREAM = {"Water": 70, "Glycerol": 4, "Sal Butter": 8, "Caprylic/Capric Triglyceride": 8,
         "Glyceryl Stearate SE": 4, "Cetearyl Alcohol": 3, "Sodium Benzoate": 0.5,
         "Potassium Sorbate": 0.3, "Retinol (Vitamin A)": 0.2, "Sodium Hyaluronate": 0.5,
         "Xanthan Gum": 0.3, "Citric Acid": 0.2}
RUN2 = {"Lauryl Glucoside (and) Glycerol": 62.6, "Rhamnolipid (biosurfactant)": 36.9, "Sal Butter": 0.5}


def _sim(blend=CREAM, **kw):
    kw.setdefault("product_template", "ow_cream")
    return simulate_manufacturing(blend, DB, **kw)


def _risks(r):
    return {x.factor: x.risk_level for x in r.scale_up_risks}


# ── Spec acceptance: ow_cream simulation ─────────────────────────────────────

def test_cream_has_heat_emulsify_cool_steps():
    r = _sim(batch_kg=500)
    names = " | ".join(s.name for s in r.process_steps)
    assert r.manufacturing_process == "emulsification" and r.composition_aware
    assert "Heat aqueous phase" in names and "Heat oil phase" in names
    assert "High-shear emulsification" in names and "Controlled cooling" in names
    assert all(s.energy_kwh >= 0 for s in r.process_steps)
    assert sum(s.energy_kwh for s in r.process_steps) < r.energy_kwh_per_batch   # + fixed energy


def test_co2_per_kg_differs_lab_vs_production():
    lab, prod = _sim(batch_kg=1), _sim(batch_kg=10000)
    assert lab.co2_kg_per_kg != prod.co2_kg_per_kg
    assert lab.energy_kwh_per_kg > prod.energy_kwh_per_kg       # small equipment is less efficient


def test_co2_per_kg_differs_india_vs_us():
    us, india = _sim(batch_kg=1000, production_country="US"), _sim(batch_kg=1000, production_country="India")
    assert us.energy_kwh_per_kg == india.energy_kwh_per_kg
    assert india.co2_kg_per_kg > us.co2_kg_per_kg
    assert india.grid_region == "India" and us.grid_region == "US"


def test_cooling_takes_longer_at_scale():
    def cool(r):
        return sum(s.duration_min for s in r.process_steps if "ool" in s.name)
    assert cool(_sim(batch_kg=10000)) > 5 * cool(_sim(batch_kg=1))


# ── Process temperature and phase placement ──────────────────────────────────

def test_process_temperature_follows_highest_melting_solid():
    r = _sim(batch_kg=100)
    assert r.process_temperature_C == 70.0       # Glyceryl Stearate SE melts at 60 °C
    liquid_only = {"Water": 80, "Glycerol": 4, "Caprylic/Capric Triglyceride": 10,
                   "Sucrose Laurate": 4, "Phenoxyethanol": 1, "Xanthan Gum": 1}
    assert _sim(liquid_only, batch_kg=100).process_temperature_C == 45.0


def test_heat_sensitive_active_goes_in_cooldown():
    r = _sim(batch_kg=100)
    cooldown = [s for s in r.process_steps if s.name.startswith("Add cool-down phase")]
    assert cooldown and "Retinol (Vitamin A)" in cooldown[0].notes
    assert "Heat damage to heat-sensitive ingredient" not in _risks(r)


def test_heat_sensitive_lipid_is_flagged():
    blend = dict(CREAM, **{"Coenzyme Q10": 0.5})   # melts at 49 °C, degrades above 60 °C
    assert _risks(_sim(blend, batch_kg=100)).get("Heat damage to heat-sensitive ingredient") == "High"


# ── Risks ────────────────────────────────────────────────────────────────────

def test_hlb_mismatch_flagged():
    assert _risks(_sim(batch_kg=100)).get("Emulsion instability (HLB mismatch)") == "High"
    matched = dict(CREAM, **{"Glyceryl Stearate SE": 1.5, "Sucrose Laurate": 2.5})
    assert "Emulsion instability (HLB mismatch)" not in _risks(_sim(matched, batch_kg=100))


def test_shear_sensitive_and_preservative_ph_risks():
    risks = _risks(_sim(batch_kg=100))
    assert risks.get("Shear-sensitive ingredient in the homogenizer") == "Medium"   # sodium hyaluronate
    assert risks.get("Preservative at the edge of its pH range") == "Medium"         # benzoate at pH 5.5
    assert _risks(_sim(batch_kg=100, target_ph=6.5)).get("Preservative ineffective at final pH") == "High"


def test_viscosity_risk_only_at_scale():
    thick = dict(CREAM, **{"Xanthan Gum": 1.0, "Cetearyl Alcohol": 5.0})
    assert "Viscosity build-up limits heat transfer" not in _risks(_sim(thick, batch_kg=1))
    assert "Viscosity build-up limits heat transfer" in _risks(_sim(thick, batch_kg=10000))


# ── Run 3 repeated and backward compatibility ────────────────────────────────

def test_run3_co2_no_longer_constant():
    c = compare_scales(RUN2, DB, manufacturing_process="blending", scales_kg=[1, 50, 1000, 10000])
    co2 = [t.co2_kg_per_kg for t in c.tiers]
    assert len(set(co2)) == 4
    assert all(t.composition_aware for t in c.tiers)


def test_process_from_template_not_vertical():
    shampoo = {"Water": 80, "Coco-Glucoside": 12, "Cocamidopropyl Betaine": 4,
               "Xanthan Gum": 0.8, "Sodium Benzoate": 0.5, "Citric Acid": 0.3}
    r = simulate_manufacturing(shampoo, DB, batch_kg=500, vertical="personal_care",
                               product_template="sulfate_free_shampoo")
    assert r.manufacturing_process == "blending"


def test_other_processes_keep_per_kg_model():
    r = simulate_manufacturing({"Microcrystalline Cellulose": 100}, DB, batch_kg=500,
                               manufacturing_process="granulation")
    assert not r.composition_aware and r.energy_kwh_per_batch == pytest.approx(0.45 * 500)


@pytest.mark.parametrize("country,grid", [("India", "India"), ("United States", "US"),
                                          ("Germany", "EU"), ("Brazil", "Global"), (None, "US")])
def test_grid_region_for(country, grid):
    assert grid_region_for(country) == grid


# ── Carbon passport ──────────────────────────────────────────────────────────

def _pp(**kw):
    return json.loads(passport_to_json(generate_carbon_passport(CREAM, DB, batch_kg=1000, **kw)))


def test_passport_uses_simulated_energy():
    p = _pp(product_template="ow_cream")
    sim = _sim(batch_kg=1000)
    assert p["cbam"]["manufacturing_energy_kwh_per_kg"] == pytest.approx(sim.energy_kwh_per_kg, rel=1e-3)
    assert p["cbam"]["manufacturing_energy_source"].startswith("digital twin (emulsification")


def test_passport_scope2_follows_country_and_can_opt_out():
    us = _pp(product_template="ow_cream", production_country="US")["carbon_footprint"]
    india = _pp(product_template="ow_cream", production_country="India")["carbon_footprint"]
    assert india["scope_2_kgco2eq_per_kg"] > us["scope_2_kgco2eq_per_kg"]
    legacy = _pp(manufacturing_process="emulsification", use_simulation=False)
    assert legacy["cbam"]["manufacturing_energy_kwh_per_kg"] == 0.35
