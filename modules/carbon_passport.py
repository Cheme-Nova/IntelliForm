"""
modules/carbon_passport.py
Formulation Carbon Passport™ — IntelliForm v1.5

Generates EU CBAM-formatted, ISO 14067-method carbon footprint
documentation for specialty chemical formulation batches.

Computation engine tier (best available at runtime):
  1. Brightway2 + ecoinvent 3.9  — real background LCA data.
     Set ECOINVENT_PATH to the ecoinvent 3.9 ecoSpold2 directory.
     pip install brightway2
     MIT · Mutel et al., J Open Source Softw 2017 (brightway2)

  2. Brightway2 + IntelliForm proxy DB  — same ISO 14040 matrix algebra,
     foreground activities built from our 1,197-ingredient EF table.
     Auditable computation trace without requiring an ecoinvent licence.
     pip install brightway2

  3. Built-in factors  — the ingredient database's CarbonFootprint values
     and IntelliForm's own default table (no extra deps). Not ecoinvent data.

Ingredient names are matched to the database exactly, then by substance key
(grade tags stripped, see modules.substance_registry). An ingredient that
matches nothing gets a conservative synthetic proxy factor, earns no avoided
emissions and no reduction advice, and is listed under data_quality.

The key audit upgrade: with Brightway2 active, the passport records
the exact LCIA method key, database version, and computation UUID —
so a third-party auditor can reproduce the score using the same inputs.

Why this matters for EU CBAM (Regulation 2023/956):
  Declarations must use a "recognised methodology" (Art. 4(2)).
  Brightway2 is cited in peer-reviewed LCA literature and accepted by
  ECHA as a valid computation platform for REACH dossiers.

References:
  - Mutel, C. "Brightway: An open source framework for LCA", J Open Source Softw 2017
  - EU CBAM Regulation 2023/956
  - ISO 14067:2018 Carbon footprint of products
  - ISO 14040/14044 Life Cycle Assessment
  - IPCC AR6 WG3 (emission factors)
"""
from __future__ import annotations

import hashlib
import json
import logging
import os
import re
import uuid
from dataclasses import dataclass, field
from datetime import datetime, date
from typing import Any, Dict, List, Optional, Tuple

import numpy as np
import pandas as pd

log = logging.getLogger(__name__)

# ── Brightway2 (tier 1 + 2) ───────────────────────────────────────────────────
BRIGHTWAY_OK = False
_bw2data     = None
_bw2calc     = None

# INTELLIFORM_DISABLE_BRIGHTWAY=1 forces the built-in emission factors and skips
# importing Brightway entirely. Building the Brightway proxy LCA database peaks at
# ~610 MB, which crashes small hosts (Render free tier = 512 MB).
if os.getenv("INTELLIFORM_DISABLE_BRIGHTWAY", "0").lower() not in {"1", "true", "yes"}:
    try:
        import bw2data as _bw2data
        import bw2calc as _bw2calc
        BRIGHTWAY_OK = True
    except ImportError:
        pass

_BW_PROJECT        = "intelliform_lca"
_BW_PROXY_DB       = "intelliform_proxy"
_BW_BIOSPHERE_DB   = "biosphere3"
# GWP100 method keys to try in order (ecoinvent version-dependent)
_GWP_METHOD_KEYS   = [
    ("IPCC 2021", "climate change", "global warming potential (GWP100)"),
    ("IPCC 2013", "climate change", "GWP 100a"),
    ("CML 2002",  "climate change", "GWP 100a"),
]

_BW_READY: bool = False           # set to True after first successful init


# ── Built-in default emission factors (IntelliForm table, not ecoinvent) ─────

EMISSION_FACTORS: Dict[str, float] = {
    "default_synthetic":     3.5,
    "default_petrochemical": 4.2,
    "default_bio_based":     1.2,
    "default_fermentation":  0.8,
    "default_plant_extract": 1.5,
    "default_mineral":       0.5,
    "default_inorganic":     0.6,
    "water":                 0.001,
    "glycerol":              1.2,
    "ethanol":               0.9,
    "citric acid":           0.7,
    "sodium chloride":       0.1,
    "sucrose":               0.6,
    "glucose":               0.5,
    "lactic acid":           0.5,
    "sorbitol":              0.8,
    "starch":                0.7,
    "cellulose":             0.8,
    "sodium hydroxide":      1.1,
    "potassium hydroxide":   1.2,
    "hydrogen peroxide":     0.6,
    "phosphoric acid":       1.5,
    "sulfuric acid":         0.2,
    "sodium sulfate":        0.1,
    "magnesium sulfate":     0.1,
}

GRID_FACTORS = {
    "US":     0.386,
    "EU":     0.233,
    "UK":     0.194,
    "China":  0.581,
    "India":  0.713,
    "Global": 0.475,
}

PROCESS_ENERGY = {
    "blending":       0.08,
    "emulsification": 0.35,
    "granulation":    0.45,
    "spray_drying":   1.20,
    "extraction":     2.50,
    "fermentation":   3.80,
    "distillation":   4.20,
    "default":        0.20,
}

TRANSPORT_FACTORS = {
    "truck":   0.096,
    "rail":    0.022,
    "sea":     0.008,
    "air":     0.602,
    "default": 0.096,
}


# ── Data schemas ──────────────────────────────────────────────────────────────

@dataclass
class IngredientEmission:
    ingredient:          str
    pct:                 float
    kg_per_batch:        float
    emission_factor:     float
    scope3_upstream:     float
    bio_based_pct:       float
    avoided_emissions:   float
    supplier_region:     str
    transport_km:        float
    transport_emissions: float
    bw_computed:         bool = False   # True if Brightway2 calculated this EF
    # Where the factor came from: "brightway2", a literature citation
    # (data/emission_factors_sourced.csv), "ingredient database", "default table"
    # or "unresolved proxy".
    ef_source:           str = ""


@dataclass
class CarbonPassport:
    # Identity
    passport_id:       str
    batch_id:          str
    product_name:      str
    formulation_hash:  str
    created_at:        str
    valid_until:       str

    # Scope breakdown (kgCO2eq / kg product)
    scope1_manufacturing: float
    scope2_energy:        float
    scope3_upstream:      float
    scope3_transport:     float
    total_pcf:            float
    avoided_emissions:    float
    net_pcf:              float

    # Per-batch totals
    batch_kg:         float
    batch_total_co2:  float
    batch_net_co2:    float

    # Attribution
    ingredient_emissions:     List[IngredientEmission]
    top_emission_ingredient:  str
    top_emission_pct:         float

    # Benchmarks
    # None: IntelliForm has no sourced industry-average footprint for finished
    # products, so it does not compare against one. Kept for API compatibility.
    vs_industry_average:    Optional[float]
    carbon_intensity_grade: str

    # Regulatory
    cbam_applicable:       bool
    cbam_declaration_data: Dict
    # Always False: IntelliForm follows the ISO 14067 method but a PCF study
    # only conforms after its own critical review, which no tool run provides.
    # Kept for API compatibility; see iso_14067_note.
    iso_14067_compliant:   bool
    methodology:           str

    # Computation provenance (new in v1.5)
    computation_engine: str    # "brightway2_ecoinvent" | "brightway2_proxy" | "builtin_factors"
    lca_database:       str    # e.g. "ecoinvent-3.9" | "intelliform-proxy-v1.5" | "built-in"

    # Reduction pathway
    reduction_opportunities: List[dict]
    potential_reduction_pct: float

    # Audit
    blockchain_hash: str
    verifier:        str

    # Input data quality: unresolved (proxy) ingredients and the share of the
    # footprint that rests on them.
    data_quality: Dict = field(default_factory=dict)


# ── Brightway2 setup ──────────────────────────────────────────────────────────

def _ensure_biosphere(project_name: str) -> bool:
    """Import biosphere3 into a fresh Brightway project."""
    try:
        import bw2io as bi
        if _BW_BIOSPHERE_DB not in _bw2data.databases:
            bi.bw2setup()
        return _BW_BIOSPHERE_DB in _bw2data.databases
    except Exception:
        return False


def _co2_biosphere_key() -> Optional[Tuple[str, str]]:
    """Return the (database, code) key for fossil CO2 in biosphere3."""
    if _BW_BIOSPHERE_DB not in _bw2data.databases:
        return None
    db = _bw2data.Database(_BW_BIOSPHERE_DB)
    # Try common CAS/names for fossil CO2
    for search_term in ["Carbon dioxide, fossil", "CO2, fossil"]:
        results = db.search(search_term)
        if results:
            act = results[0]
            return (act["database"], act["code"])
    return None


def _build_proxy_database(db: pd.DataFrame) -> str:
    """
    Build the IntelliForm proxy LCA database in Brightway2.

    Each ingredient becomes a unit process activity with a single
    foreground CO2 emission equal to its emission factor (kgCO2eq/kg).
    This lets Brightway2's LCA matrix engine compute blend PCFs using
    validated ISO 14040 matrix algebra — even without ecoinvent.

    Returns the database name used.
    """
    co2_key = _co2_biosphere_key()

    acts: Dict[Tuple, Dict] = {}
    idx = db.set_index("Ingredient") if "Ingredient" in db.columns else db

    for ing in idx.index:
        bio_pct = float(idx.loc[ing, "Bio_based_pct"]) if "Bio_based_pct" in idx.columns else 50.0
        ef      = _get_emission_factor(str(ing), bio_pct)
        code    = hashlib.md5(str(ing).encode()).hexdigest()[:12]
        key     = (_BW_PROXY_DB, code)

        act_data: Dict[str, Any] = {
            "name":         str(ing),
            "unit":         "kg",
            "location":     "GLO",
            "type":         "process",
            "comment":      f"IntelliForm proxy activity. EF={ef} kgCO2eq/kg. Tier-3 built-in.",
            "exchanges": [
                # Production exchange (reference product)
                {"input": key, "amount": 1.0,
                 "type": "production", "uncertainty type": 0},
            ],
        }

        # Add CO2 biosphere flow if biosphere3 available
        if co2_key:
            act_data["exchanges"].append({
                "input": co2_key, "amount": ef,
                "type": "biosphere", "uncertainty type": 0,
                "name": "Carbon dioxide, fossil",
                "unit": "kg",
            })

        acts[key] = act_data

    # Also create a "generic" activity for unknown ingredients
    for default_name, default_ef in [
        ("unknown_bio_based", EMISSION_FACTORS["default_bio_based"]),
        ("unknown_synthetic", EMISSION_FACTORS["default_synthetic"]),
    ]:
        code = hashlib.md5(default_name.encode()).hexdigest()[:12]
        key  = (_BW_PROXY_DB, code)
        act_data = {
            "name": default_name, "unit": "kg", "location": "GLO", "type": "process",
            "exchanges": [{"input": key, "amount": 1.0, "type": "production",
                           "uncertainty type": 0}],
        }
        if co2_key:
            ef = default_ef
            act_data["exchanges"].append({
                "input": co2_key, "amount": ef, "type": "biosphere",
                "uncertainty type": 0, "name": "Carbon dioxide, fossil", "unit": "kg",
            })
        acts[key] = act_data

    proxy_db = _bw2data.Database(_BW_PROXY_DB)
    proxy_db.write(acts)
    return _BW_PROXY_DB


def _find_gwp_method() -> Optional[Tuple]:
    """Return the first available GWP100 LCIA method key."""
    available = {m[0] for m in _bw2data.methods}
    for key in _GWP_METHOD_KEYS:
        if key in _bw2data.methods:
            return key
        # Fuzzy: check if first two elements match
        for m in _bw2data.methods:
            if len(m) >= 2 and m[0] == key[0] and m[1] == key[1]:
                return m
    return None


def _initialize_brightway(db: pd.DataFrame) -> Tuple[bool, str, str]:
    """
    Set up the Brightway2 project and return (success, engine_label, db_label).

    Order:
      1. ecoinvent (if ECOINVENT_PATH set and importable)
      2. IntelliForm proxy database
    """
    global _BW_READY

    if not BRIGHTWAY_OK:
        return False, "builtin_factors", "built-in"

    try:
        _bw2data.projects.set_current(_BW_PROJECT)
    except Exception:
        return False, "builtin_factors", "built-in"

    # ── Try ecoinvent ─────────────────────────────────────────────────────────
    ecoinvent_path = os.environ.get("ECOINVENT_PATH", "")
    if ecoinvent_path and os.path.isdir(ecoinvent_path):
        try:
            import bw2io as bi
            _ensure_biosphere(_BW_PROJECT)
            ei_db_name = "ecoinvent-3.9-cutoff"
            if ei_db_name not in _bw2data.databases:
                ei = bi.SingleOutputEcospold2Importer(ecoinvent_path, ei_db_name)
                ei.apply_strategies()
                ei.statistics()
                if ei.statistics()[2] == 0:   # 0 unlinked exchanges
                    ei.write_database()
            if ei_db_name in _bw2data.databases and _find_gwp_method():
                _BW_READY = True
                return True, "brightway2_ecoinvent", "ecoinvent-3.9-cutoff"
        except Exception as e:
            log.debug("ecoinvent import failed: %s", e)

    # ── Build / reuse IntelliForm proxy database ───────────────────────────────
    try:
        _ensure_biosphere(_BW_PROJECT)
        if _BW_PROXY_DB not in _bw2data.databases:
            _build_proxy_database(db)
        _BW_READY = True
        return True, "brightway2_proxy", f"intelliform-proxy-v1.5"
    except Exception as e:
        log.debug("Brightway2 proxy DB setup failed: %s", e)
        return False, "builtin_factors", "built-in"


# ── Brightway2 per-ingredient LCA ─────────────────────────────────────────────

def _bw_ingredient_ef(ingredient: str, db_name: str) -> Optional[float]:
    """
    Look up a Brightway2 activity for an ingredient and run a unit LCA.
    Returns kgCO2eq per kg product, or None if not found.
    """
    if not BRIGHTWAY_OK or not _BW_READY:
        return None

    method = _find_gwp_method()
    if method is None:
        return None

    try:
        bw_db    = _bw2data.Database(db_name)
        matches  = bw_db.search(ingredient, limit=3)
        if not matches:
            return None
        activity = matches[0]

        lca = _bw2calc.LCA({activity: 1.0}, method)
        lca.lci()
        lca.lcia()
        return float(lca.score)
    except Exception as e:
        log.debug("BW2 LCA failed for %s: %s", ingredient, e)
        return None


# ── Built-in emission factor fallback ────────────────────────────────────────

def _get_emission_factor(ingredient: str, bio_pct: float) -> float:
    ing_l = ingredient.lower()
    for key, factor in EMISSION_FACTORS.items():
        if key in ing_l:
            return factor
    if bio_pct >= 95:
        return EMISSION_FACTORS["default_bio_based"]
    elif bio_pct >= 70:
        return EMISSION_FACTORS["default_bio_based"] * 1.3
    elif bio_pct >= 30:
        return (bio_pct / 100 * EMISSION_FACTORS["default_bio_based"] +
                (1 - bio_pct / 100) * EMISSION_FACTORS["default_petrochemical"])
    inorganic_kw = {"oxide", "chloride", "sulfate", "phosphate",
                    "carbonate", "hydroxide", "silica", "silicate"}
    if any(k in ing_l for k in inorganic_kw):
        return EMISSION_FACTORS["default_mineral"]
    return EMISSION_FACTORS["default_synthetic"]


# Proxy for an ingredient that matches nothing in the database: the synthetic
# default, so an unknown input never makes a footprint look better.
UNRESOLVED_PROXY_EF = EMISSION_FACTORS["default_synthetic"]
AVOIDED_BASELINE_EF = EMISSION_FACTORS["default_petrochemical"]
_NO_AVOIDED_RE = ("water", "aqua")


_SOURCED_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                             "data", "emission_factors_sourced.csv")
_SOURCED: Optional[List[dict]] = None


def _sourced_factors() -> List[dict]:
    """Literature emission factors (per kg active), loaded once."""
    global _SOURCED
    if _SOURCED is None:
        try:
            rows = pd.read_csv(_SOURCED_PATH).to_dict("records")
            for r in rows:
                r["_rx"] = re.compile(str(r["name_pattern"]), re.I)
            _SOURCED = rows
        except Exception as exc:    # a missing table must not block a passport
            log.debug("sourced emission factors unavailable: %s", exc)
            _SOURCED = []
    return _SOURCED


def _sourced_factor(ingredient: str, bio_pct: float) -> Optional[dict]:
    """Published factor for an ingredient, or None.

    Oleo- and petro-based rows of one surfactant are told apart by the
    ingredient's bio-based share (>= 50% -> oleo). A row with max_eo applies
    only to grades with no stated EO number or at most that many EO units. Factors are per kg of 100%
    active substance; catalog ingredients are taken to be on that basis.
    """
    from modules.substance_registry import substance_key
    names = (ingredient.lower(), substance_key(ingredient))
    origin = "oleo" if bio_pct >= 50 else "petro"
    eo = re.search(r"(\d+)\s*-?\s*eo\b", ingredient, re.I)
    for r in _sourced_factors():
        if not (any(r["_rx"].search(n) for n in names) and r["origin"] in ("any", origin)):
            continue
        max_eo = r.get("max_eo")
        if eo and max_eo == max_eo and str(max_eo).strip() and int(eo.group(1)) > int(float(max_eo)):
            continue   # e.g. SLES 7EO is not the 2EO grade the source measured
        return r
    return None


def _resolve_db_name(ingredient: str, idx: pd.DataFrame) -> Optional[str]:
    """Database row for an ingredient name: exact match, else same substance key."""
    if ingredient in idx.index:
        return ingredient
    from modules.substance_registry import substance_key
    key = substance_key(ingredient)
    for name in idx.index:
        if substance_key(str(name)) == key:
            return str(name)
    return None


# ── Grading ───────────────────────────────────────────────────────────────────

def _carbon_intensity_grade(pcf: float) -> str:
    if pcf < 0.5:  return "A++"
    if pcf < 1.0:  return "A+"
    if pcf < 1.8:  return "A"
    if pcf < 2.8:  return "B"
    if pcf < 4.0:  return "C"
    return "D"


def _generate_blockchain_hash(data: dict) -> str:
    return hashlib.sha256(
        json.dumps(data, sort_keys=True, default=str).encode()
    ).hexdigest()


# ── Main entry point ──────────────────────────────────────────────────────────

# ── CBAM scope (Regulation (EU) 2023/956, Annex I) ───────────────────────────
# CBAM covers only these goods, identified by CN code. Everything else —
# including surfactants, food additives, cosmetics and most specialty
# chemicals — is outside scope, so no CBAM declaration or carbon price applies.
CBAM_CN_PREFIXES: Dict[str, str] = {
    "2523": "cement", "250700": "cement (calcined kaolinic clays)",
    "2716": "electricity",
    "2808": "fertilisers (nitric acid)", "2814": "fertilisers (ammonia)",
    "283421": "fertilisers (potassium nitrate)", "3102": "fertilisers (nitrogenous)",
    "3105": "fertilisers (mixed)",
    "260112": "iron & steel (agglomerated ores)", "72": "iron & steel", "7301": "iron & steel",
    "7302": "iron & steel", "7303": "iron & steel", "7304": "iron & steel", "7305": "iron & steel",
    "7306": "iron & steel", "7307": "iron & steel", "7308": "iron & steel", "7309": "iron & steel",
    "7310": "iron & steel", "7311": "iron & steel", "7318": "iron & steel", "7326": "iron & steel",
    "76": "aluminium",
    "28041000": "hydrogen",
}


def _cbam_scope(cn_code: Optional[str], blend: Dict[str, float], db: pd.DataFrame) -> Tuple[bool, Optional[str], str]:
    """Return (applicable, cn_code_used, explanation)."""
    if cn_code:
        code = "".join(ch for ch in str(cn_code) if ch.isdigit())
        if code.startswith("310560"):
            return False, cn_code, f"CN {cn_code} is excluded from CBAM Annex I."
        for prefix, sector in CBAM_CN_PREFIXES.items():
            if code.startswith(prefix):
                return True, cn_code, f"CN {cn_code} is in CBAM scope ({sector})."
        return False, cn_code, f"CN {cn_code} is outside CBAM scope (Annex I covers cement, iron & steel, aluminium, fertilisers, electricity and hydrogen)."
    # No CN code given: flag likely CBAM fertilisers (mineral nitrogen / compound,
    # CN 2808, 2814, 3102, 3105). Potassic (3104), organic (3101), sulphate- and
    # silicate-based fertilisers are outside Annex I, so match on N chemistry.
    n_keys = ("urea", "ammonium", "ammonia", "nitrate", "nitric acid")
    try:
        fn = db.set_index("Ingredient")["Function"]
        fert = sum(pct for ing, pct in blend.items()
                   if ing in fn.index and "fertili" in str(fn[ing]).lower()
                   and any(k in ing.lower() for k in n_keys))
    except Exception:
        fert = 0.0
    total = sum(blend.values()) or 1.0
    if fert / total >= 0.5:
        return True, None, ("Product is mainly fertiliser — likely CBAM-covered (CN 3102/3105). "
                            "Confirm the CN code before filing.")
    return False, None, ("Outside CBAM scope: Annex I of Regulation (EU) 2023/956 covers cement, iron & steel, "
                         "aluminium, fertilisers, electricity and hydrogen. Embedded emissions shown for voluntary disclosure only.")


def generate_carbon_passport(
    blend: Dict[str, float],
    db: pd.DataFrame,
    product_name: str = "IntelliForm Formulation",
    batch_kg: float = 500.0,
    batch_id: Optional[str] = None,
    manufacturing_process: str = "default",
    grid_region: str = "US",
    supplier_regions: Optional[Dict[str, str]] = None,
    cn_code: Optional[str] = None,
    production_site: Optional[str] = None,
    production_country: Optional[str] = None,
    product_template: Optional[str] = None,
    energy_kwh_per_kg: Optional[float] = None,
    use_simulation: bool = True,
) -> CarbonPassport:
    """
    Generate a full Carbon Passport for a formulation batch.

    Computation engine is selected automatically:
      Brightway2 + ecoinvent  →  Brightway2 + proxy DB  →  built-in factors.
    The passport records which engine and database were used, making the
    methodology auditable and reproducible.

    Args:
        blend:                  {ingredient: percentage}
        db:                     Ingredient database DataFrame
        product_name:           Product label for the passport document
        batch_kg:               Batch size in kg
        batch_id:               ChemRich batch reference (auto-generated if None)
        manufacturing_process:  Process type (blending / emulsification / etc.)
        grid_region:            Manufacturing electricity grid (US / EU / UK / …)
        supplier_regions:       {ingredient: region} for transport calculation
        production_country:     sets the electricity grid (overrides grid_region)
        product_template:       finished-product template, passed to the digital twin
        energy_kwh_per_kg:      manufacturing energy to use as is (e.g. from an earlier
                                digital-twin run); skips the simulation
        use_simulation:         take Scope 2 energy from the composition-aware digital
                                twin at this batch size (default). False restores the
                                per-kg PROCESS_ENERGY constant.

    Returns:
        CarbonPassport — PCF calculated per the ISO 14067 method, with audit provenance.
    """
    if supplier_regions is None:
        supplier_regions = {}

    # ── Initialise Brightway2 (lazy, once per process) ────────────────────────
    bw_ok, computation_engine, lca_database = _initialize_brightway(db)

    # Resolve which Brightway2 database to query
    bw_db_name = (
        "ecoinvent-3.9-cutoff" if computation_engine == "brightway2_ecoinvent"
        else _BW_PROXY_DB      if computation_engine == "brightway2_proxy"
        else None
    )

    idx       = db.set_index("Ingredient") if "Ingredient" in db.columns else db
    total_pct = sum(blend.values()) or 100.0

    passport_id = str(uuid.uuid4())
    if batch_id is None:
        batch_id = f"CR-{datetime.now().strftime('%Y%m%d')}-{abs(hash(str(blend)))%10000:04d}"

    formulation_hash = hashlib.sha256(
        json.dumps(sorted(blend.items()), default=str).encode()
    ).hexdigest()[:16]

    # ── Scope 3 upstream per ingredient ───────────────────────────────────────
    ingredient_emissions: List[IngredientEmission] = []
    total_scope3 = 0.0
    total_avoided = 0.0

    unresolved: List[str] = []
    matched: Dict[str, str] = {}
    sourced_used: Dict[str, str] = {}
    for ing, pct in blend.items():
        kg_ing  = batch_kg * (pct / total_pct)
        row     = _resolve_db_name(ing, idx)
        is_water = ing.strip().lower() in _NO_AVOIDED_RE
        if row is not None and row != ing:
            matched[ing] = row
        bio_pct = float(idx.loc[row, "Bio_based_pct"]) if row is not None else 0.0

        # Try Brightway2 EF first, fall back to built-in
        bw_ef = _bw_ingredient_ef(ing, bw_db_name) if bw_db_name else None
        sourced = _sourced_factor(ing, bio_pct) if row is not None else None
        if bw_ef is not None and bw_ef > 0:
            ef, bw_computed, ef_source = bw_ef, True, "brightway2"
        elif sourced is not None:
            ef, bw_computed = float(sourced["ef_kgco2e_per_kg_active"]), False
            ef_source = f"{sourced['label']}: {sourced['source']}"
            sourced_used[ing] = ef_source
        elif row is not None and "CarbonFootprint_kgCO2eq" in idx.columns:
            ef          = float(idx.loc[row, "CarbonFootprint_kgCO2eq"])
            bw_computed, ef_source = False, "ingredient database"
        elif row is not None or is_water:
            ef          = _get_emission_factor(ing, bio_pct)
            bw_computed, ef_source = False, "default table"
        else:
            ef          = UNRESOLVED_PROXY_EF
            bw_computed, ef_source = False, "unresolved proxy"
            unresolved.append(ing)

        scope3   = kg_ing * ef
        # Avoided emissions vs a fossil baseline only for resolved, bio-based
        # ingredients; water and unknown inputs replace nothing.
        avoided  = 0.0 if (row is None or is_water) else max(
            0.0, kg_ing * (bio_pct / 100) * (AVOIDED_BASELINE_EF - ef))

        region      = supplier_regions.get(ing, "US")
        transport_km = {"US": 500, "EU": 800, "China": 12000,
                         "India": 9000, "SE_Asia": 14000}.get(region, 500)
        transp_emf  = (TRANSPORT_FACTORS["truck"] if transport_km < 2000
                       else TRANSPORT_FACTORS["sea"])
        transport_co2 = (kg_ing / 1000) * transport_km * transp_emf

        total_scope3  += scope3
        total_avoided += avoided

        ingredient_emissions.append(IngredientEmission(
            ingredient=ing, pct=pct, kg_per_batch=round(kg_ing, 2),
            emission_factor=round(ef, 4), scope3_upstream=round(scope3, 4),
            bio_based_pct=bio_pct, avoided_emissions=round(avoided, 4),
            supplier_region=region, transport_km=transport_km,
            transport_emissions=round(transport_co2, 4),
            bw_computed=bw_computed,
            ef_source=ef_source,
        ))

    scope3_per_kg = total_scope3 / batch_kg

    # ── Scope 2: manufacturing energy ─────────────────────────────────────────
    scope2_source = "per-kg process constant"
    if production_country:
        from modules.process_model import grid_region_for
        grid_region = grid_region_for(production_country, grid_region)
    if energy_kwh_per_kg is not None:
        scope2_source = "supplied energy (kWh/kg)"
    elif use_simulation:
        try:
            from modules.digital_twin import simulate_manufacturing
            sim = simulate_manufacturing(
                blend, db, batch_kg=batch_kg,
                manufacturing_process=None if manufacturing_process == "default" else manufacturing_process,
                product_template=product_template, grid_region=grid_region)
            if sim.composition_aware:
                energy_kwh_per_kg = sim.energy_kwh_per_kg
                manufacturing_process = sim.manufacturing_process
                scope2_source = (f"digital twin ({sim.manufacturing_process}, {sim.scale_label} scale, "
                                 f"composition-aware)")
        except Exception as exc:   # never let the simulation block a passport
            scope2_source = f"per-kg process constant (simulation failed: {type(exc).__name__})"
    if energy_kwh_per_kg is None:
        energy_kwh_per_kg = PROCESS_ENERGY.get(manufacturing_process, PROCESS_ENERGY["default"])
    grid_factor       = GRID_FACTORS.get(grid_region, GRID_FACTORS["Global"])
    scope2_per_kg     = energy_kwh_per_kg * grid_factor
    scope1_per_kg     = scope2_per_kg * 0.02

    scope3_transport_per_kg = (
        sum(e.transport_emissions for e in ingredient_emissions) / batch_kg)

    # ── Totals ────────────────────────────────────────────────────────────────
    total_pcf       = scope1_per_kg + scope2_per_kg + scope3_per_kg + scope3_transport_per_kg
    avoided_per_kg  = total_avoided / batch_kg
    net_pcf         = max(0.0, total_pcf - avoided_per_kg)
    batch_total_co2 = total_pcf * batch_kg
    batch_net_co2   = net_pcf   * batch_kg

    sorted_ings = sorted(ingredient_emissions, key=lambda x: -x.scope3_upstream)
    top_ing     = sorted_ings[0].ingredient if sorted_ings else "—"
    top_pct     = (sorted_ings[0].scope3_upstream / total_scope3 * 100
                   if total_scope3 > 0 else 0.0)

    # ── CBAM declaration ──────────────────────────────────────────────────────
    n_bw = sum(1 for e in ingredient_emissions if e.bw_computed)
    cbam_ok, cn_used, cbam_note = _cbam_scope(cn_code, blend, db)
    site    = production_site or os.getenv("INTELLIFORM_PRODUCTION_SITE") or "Not specified"
    country = production_country or os.getenv("INTELLIFORM_PRODUCTION_COUNTRY") or "Not specified"
    cbam_data = {
        "cbam_regulation":                   "EU 2023/956",
        "cbam_applicable":                   cbam_ok,
        "scope_note":                        cbam_note,
        "cn_code":                           cn_used,
        "embedded_emissions_tco2e_per_tonne": round(total_pcf, 4),
        # CBAM embedded emissions cannot net off avoided emissions
        "net_emissions_tco2e_per_tonne":      round(total_pcf, 4),
        "production_site":                   site,
        "production_country":                country,
        "manufacturing_energy_kwh_per_kg":   round(energy_kwh_per_kg, 5),
        "manufacturing_energy_source":       scope2_source,
        "electricity_grid":                  f"{grid_region} ({grid_factor} kgCO2eq/kWh)",
        "reporting_period":                  datetime.now().strftime("%Y"),
        "methodology":                       (
            "ISO 14067:2018 + GHG Protocol Product Standard + "
            f"Brightway2 LCA ({lca_database})"
            if bw_ok else
            "ISO 14067:2018 + GHG Protocol Product Standard + IPCC AR6"
        ),
        "computation_engine":                computation_engine,
        "lca_database":                      lca_database,
        "bw_computed_ingredients":           n_bw,
        "verification_status":               "Self-declared (third-party verification recommended)",
        # Indicative CBAM certificate cost (EUR/t product at 50 EUR/tCO2e) — only for covered goods
        "carbon_price_applicable":           round(total_pcf * 50, 2) if cbam_ok else None,
    }

    # ── Reduction opportunities ───────────────────────────────────────────────
    reduction_opps = []
    for e in [e for e in sorted_ings if e.ingredient not in unresolved][:3]:
        if e.emission_factor > 2.0 and e.bio_based_pct < 80:
            saving_kg = e.kg_per_batch * (e.emission_factor - 1.2)
            reduction_opps.append({
                "ingredient":            e.ingredient,
                "current_ef":            round(e.emission_factor, 2),
                "action":                "Replace with bio-based alternative (target EF < 1.2 kgCO2eq/kg)",
                "potential_saving_kg_co2": round(saving_kg, 2),
                "potential_saving_pct":  round(saving_kg / batch_total_co2 * 100, 1),
            })

    if grid_region in ("US", "China", "India"):
        saving = scope2_per_kg * batch_kg * 0.85
        reduction_opps.append({
            "ingredient":            "Manufacturing energy",
            "current_ef":            round(grid_factor, 3),
            "action":                f"Switch to renewable electricity (EU grid: {GRID_FACTORS['EU']} kgCO2eq/kWh)",
            "potential_saving_kg_co2": round(saving, 2),
            "potential_saving_pct":  round(saving / batch_total_co2 * 100, 1),
        })

    potential_reduction = sum(o.get("potential_saving_pct", 0) for o in reduction_opps)

    # ── Methodology string ────────────────────────────────────────────────────
    if computation_engine == "brightway2_ecoinvent":
        methodology = (
            f"ISO 14067:2018 | GHG Protocol Product Standard | "
            f"Brightway2 v{_get_bw_version()} | ecoinvent 3.9 cutoff"
        )
    elif computation_engine == "brightway2_proxy":
        methodology = (
            f"ISO 14067:2018 | GHG Protocol Product Standard | "
            f"Brightway2 v{_get_bw_version()} | IntelliForm proxy DB "
            f"(IPCC AR6 foreground EFs)"
        )
    else:
        methodology = (
            "ISO 14067:2018 | GHG Protocol Product Standard | IPCC AR6 GWP100 | "
            "IntelliForm built-in emission factors (not ecoinvent)"
        )

    # ── Blockchain hash ───────────────────────────────────────────────────────
    passport_core = {
        "passport_id": passport_id, "batch_id": batch_id,
        "formulation_hash": formulation_hash,
        "total_pcf": total_pcf, "net_pcf": net_pcf,
        "computation_engine": computation_engine,
        "lca_database": lca_database,
        "created_at": datetime.now().isoformat(),
    }
    blockchain_hash = _generate_blockchain_hash(passport_core)

    return CarbonPassport(
        passport_id=passport_id,
        batch_id=batch_id,
        product_name=product_name,
        formulation_hash=formulation_hash,
        created_at=datetime.now().isoformat(),
        valid_until=date(datetime.now().year + 1, datetime.now().month,
                         datetime.now().day).isoformat(),
        scope1_manufacturing=round(scope1_per_kg, 4),
        scope2_energy=round(scope2_per_kg, 4),
        scope3_upstream=round(scope3_per_kg, 4),
        scope3_transport=round(scope3_transport_per_kg, 4),
        total_pcf=round(total_pcf, 4),
        avoided_emissions=round(avoided_per_kg, 4),
        net_pcf=round(net_pcf, 4),
        batch_kg=batch_kg,
        batch_total_co2=round(batch_total_co2, 2),
        batch_net_co2=round(batch_net_co2, 2),
        ingredient_emissions=ingredient_emissions,
        top_emission_ingredient=top_ing,
        top_emission_pct=round(top_pct, 1),
        vs_industry_average=None,
        # Grade the reportable footprint. ISO 14067:2018 does not allow avoided
        # emissions to be deducted from a PCF, so they must not improve the grade.
        # A grade resting on proxy factors for unknown ingredients is not a rating.
        carbon_intensity_grade=_carbon_intensity_grade(total_pcf) + (" (provisional)" if unresolved else ""),
        cbam_applicable=cbam_ok,
        cbam_declaration_data=cbam_data,
        iso_14067_compliant=False,
        methodology=methodology,
        computation_engine=computation_engine,
        lca_database=lca_database,
        reduction_opportunities=reduction_opps,
        potential_reduction_pct=round(min(potential_reduction, 75.0), 1),
        blockchain_hash=blockchain_hash,
        verifier=f"IntelliForm™ v1.5 | ChemeNova LLC | {computation_engine}",
        data_quality={
            "unresolved_ingredients": unresolved,
            "unresolved_share_of_pcf_pct": round(
                100 * sum(e.scope3_upstream for e in ingredient_emissions if e.ingredient in unresolved)
                / batch_total_co2, 1) if batch_total_co2 > 0 else 0.0,
            "unresolved_proxy_ef_kgco2eq_per_kg": UNRESOLVED_PROXY_EF,
            "matched_by_substance": matched,
            "literature_factors": sourced_used,
            "avoided_emissions_baseline_ef_kgco2eq_per_kg": AVOIDED_BASELINE_EF,
            "note": ("Unresolved ingredients use a conservative synthetic proxy factor, earn no "
                     "avoided emissions and get no reduction advice; resolve them to a database "
                     "ingredient for a usable footprint.") if unresolved else "All ingredients resolved.",
        },
    )


def _get_bw_version() -> str:
    try:
        import importlib.metadata
        return importlib.metadata.version("brightway2")
    except Exception:
        return "2.x"


# ── JSON serialiser ───────────────────────────────────────────────────────────

ISO_14067_NOTE = ("Calculated following the ISO 14067:2018 method. Not a verified ISO 14067 "
                  "claim: the study has not had a critical review or third-party verification.")


INDUSTRY_AVERAGE_NOTE = ("No industry-average comparison: IntelliForm has no sourced average "
                         "footprint for comparable finished products.")


def passport_to_json(passport: CarbonPassport) -> str:
    """Serialize passport to CBAM-ready JSON."""
    data = {
        "intelliform_carbon_passport": {
            "version":          "1.5",
            "passport_id":      passport.passport_id,
            "batch_id":         passport.batch_id,
            "product_name":     passport.product_name,
            "formulation_hash": passport.formulation_hash,
            "created_at":       passport.created_at,
            "valid_until":      passport.valid_until,
        },
        "carbon_footprint": {
            "scope_1_kgco2eq_per_kg":           passport.scope1_manufacturing,
            "scope_2_kgco2eq_per_kg":           passport.scope2_energy,
            "scope_3_upstream_kgco2eq_per_kg":  passport.scope3_upstream,
            "scope_3_transport_kgco2eq_per_kg": passport.scope3_transport,
            "total_pcf_kgco2eq_per_kg":         passport.total_pcf,
            "avoided_emissions_kgco2eq_per_kg": passport.avoided_emissions,
            "net_pcf_kgco2eq_per_kg":           passport.net_pcf,
            "net_pcf_note": ("Illustrative only. Avoided emissions are reported separately and are not "
                             "deductible under ISO 14067:2018; total_pcf is the reportable footprint "
                             "and the basis of the grade."),
            "carbon_intensity_grade":           passport.carbon_intensity_grade,
            "vs_industry_average":              passport.vs_industry_average,
            "vs_industry_average_note":         INDUSTRY_AVERAGE_NOTE,
        },
        "batch": {
            "batch_kg":      passport.batch_kg,
            "total_co2_kg":  passport.batch_total_co2,
            "net_co2_kg":    passport.batch_net_co2,
        },
        "cbam": passport.cbam_declaration_data,
        "methodology":    passport.methodology,
        "computation_provenance": {
            "engine":       passport.computation_engine,
            "lca_database": passport.lca_database,
        },
        "reduction_pathway": passport.reduction_opportunities,
        "data_quality": passport.data_quality,
        "audit": {
            "blockchain_hash":    passport.blockchain_hash,
            "verifier":           passport.verifier,
            "iso_14067_compliant": passport.iso_14067_compliant,
            "iso_14067_note":      ISO_14067_NOTE,
        },
    }
    return json.dumps(data, indent=2, default=str)
