"""Literature emission factors (data/emission_factors_sourced.csv) in the carbon passport."""
import pandas as pd
import pytest

from modules.carbon_passport import generate_carbon_passport, _sourced_factor

DB = pd.read_csv("data/ingredients_db.csv")
SRC = pd.read_csv("data/emission_factors_sourced.csv")


def test_table_is_complete_and_cited():
    assert set(SRC["origin"]) <= {"any", "oleo", "petro"}
    assert SRC["source"].str.contains("doi:10.1007/s11367-017-1384-x").all()
    assert SRC["ef_kgco2e_per_kg_active"].between(-2, 6).all()


@pytest.mark.parametrize("name,bio,ef", [
    ("Sodium Laureth Sulfate (fabric)", 78, 1.185),   # oleo AES 2EO, SLE 6
    ("Sodium Laureth Sulfate (fabric)", 10, 2.428),   # petro AES 2EO, SLE 7
    ("SLES 3EO (laundry)", 78, 1.185),
    ("Sodium Lauryl Sulfate (pharma)", 78, 1.629),    # SLE 5
    ("Cocamidopropyl Betaine", 82, 2.455),            # SLE 28
    ("Cocamide DEA", 82, -0.887),                     # SLE 16
])
def test_factor_lookup(name, bio, ef):
    assert _sourced_factor(name, bio)["ef_kgco2e_per_kg_active"] == ef


@pytest.mark.parametrize("name", ["SLES 7EO (laundry)", "Ammonium Laureth Sulfate", "Lauryl Alcohol Ethoxylate"])
def test_no_factor_outside_what_the_source_measured(name):
    assert _sourced_factor(name, 78) is None


def test_passport_uses_and_reports_literature_factor():
    p = generate_carbon_passport({"Cocamidopropyl Betaine": 10, "Water": 90}, DB, use_simulation=False)
    capb = next(e for e in p.ingredient_emissions if e.ingredient == "Cocamidopropyl Betaine")
    assert capb.emission_factor == 2.455 and "Schowanek" in capb.ef_source
    assert "Cocamidopropyl Betaine" in p.data_quality["literature_factors"]


def test_unresolved_ingredient_never_gets_a_literature_factor():
    p = generate_carbon_passport({"Sodium Laureth Sulfate XQ-9 Imaginary": 50, "Water": 50}, DB,
                                 use_simulation=False)
    assert p.data_quality["unresolved_ingredients"] == ["Sodium Laureth Sulfate XQ-9 Imaginary"]
    assert p.data_quality["literature_factors"] == {}


def test_las_is_petrochemical():
    # LAS is made from linear alkylbenzene (petroleum); the catalog had it at 65% bio-based.
    las = DB[DB["Ingredient"] == "Linear Alkylbenzene Sulfonate (LAS)"].iloc[0]
    assert las["Bio_based_pct"] == 0 and las["Renewability_Score"] == 0
