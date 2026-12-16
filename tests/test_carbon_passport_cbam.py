"""CBAM scope and ISO 14067 reporting rules for the carbon passport."""
import json
import pandas as pd
from modules.carbon_passport import generate_carbon_passport, passport_to_json

DB = pd.read_csv("data/ingredients_db.csv")
EMULSIFIER = {"Mono/Diglycerides (food)": 66, "Lecithin (food grade)": 15.2,
              "SSL (Sodium Stearoyl Lactylate)": 8.1, "Dipotassium Phosphate (food)": 8,
              "Acetylated Monoglycerides": 2.7}


def _pp(blend, **kw):
    return json.loads(passport_to_json(generate_carbon_passport(blend, DB, batch_kg=200, **kw)))


def test_food_emulsifier_is_outside_cbam():
    c = _pp(EMULSIFIER)["cbam"]
    assert c["cbam_applicable"] is False and c["carbon_price_applicable"] is None
    assert c["cn_code"] is None and c["production_site"] == "Not specified"


def test_explicit_cbam_cn_code_in_scope():
    c = _pp(EMULSIFIER, cn_code="3102 30")["cbam"]
    assert c["cbam_applicable"] is True and c["carbon_price_applicable"] > 0


def test_excluded_cn_code_3105_60():
    assert _pp(EMULSIFIER, cn_code="3105 60 00")["cbam"]["cbam_applicable"] is False


def test_nitrogen_fertiliser_inferred_but_potassic_and_organic_not():
    assert _pp({"Urea Ammonium Nitrate": 60, "Di-Ammonium Phosphate": 40})["cbam"]["cbam_applicable"] is True
    assert _pp({"Potassium Sulfate (agri)": 60, "Fish Hydrolysate": 40})["cbam"]["cbam_applicable"] is False


def test_grade_uses_total_pcf_not_net():
    cf = _pp(EMULSIFIER)["carbon_footprint"]
    assert "net_pcf_note" in cf
    assert _pp(EMULSIFIER)["cbam"]["net_emissions_tco2e_per_tonne"] == cf["total_pcf_kgco2eq_per_kg"]


def test_production_site_passthrough():
    c = _pp(EMULSIFIER, production_site="ChemRich LLC, NJ", production_country="US")["cbam"]
    assert c["production_site"] == "ChemRich LLC, NJ" and c["production_country"] == "US"


def test_passport_does_not_claim_iso_14067_conformance():
    audit = _pp(EMULSIFIER)["audit"]
    assert audit["iso_14067_compliant"] is False
    assert "Not a verified ISO 14067 claim" in audit["iso_14067_note"]


def test_passport_has_no_unsourced_industry_comparison():
    cf = _pp(EMULSIFIER)["carbon_footprint"]
    assert cf["vs_industry_average"] is None
    assert "no sourced average" in cf["vs_industry_average_note"]
