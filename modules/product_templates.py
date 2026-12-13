"""
modules/product_templates.py
Finished-product templates: the phases a product must have and the weight-%
range of each. The Pareto optimizer picks ingredients and ratios only inside
those phases (see pareto_optimizer._run_template_nsga3), and function
coverage scores any blend against a template.

Each ingredient gets one *role* from its Primary_Function (and, for
preservative boosters, its Secondary_Function); a phase lists the roles it
accepts. Water is not in the ingredient database: template mode adds it as
the q.s. phase.

The ranges are starting values for formulator review, not validated limits.
"""
from copy import deepcopy
import re
from typing import Dict, List, Optional, Tuple

import pandas as pd

WATER = "Water"
WATER_COST_USD_KG = 0.01       # deionized process water

# ── Roles ─────────────────────────────────────────────────────────────────────

ROLES = [
    "water", "humectant", "oil", "emulsifier", "thickener", "preservative",
    "booster", "active", "ph_adjuster", "chelator", "surfactant",
    "secondary_surfactant", "conditioning", "fragrance", "other",
]

_OIL = ("emollient", "oil", "butter", "wax", "squal", "silicone", "volatile")
_ACTIVE = ("active", "antioxid", "extract", "sooth", "brighten", "peptide",
           "vitamin", "exfoliant", "aha", "pha", "heal", "anti-", "retin",
           "barrier", "calming", "hydrator", "filler", "exopolysacch", "sugar",
           "antidandruff", "antifungal", "astringent", "skin conditioning")


def classify_role(name: str, primary: str, secondary: str = "") -> str:
    """Map an ingredient to one phase role. Order matters: the first rule
    that fires wins, and most rules look only at the first segment of the
    Primary_Function label (the part before '/')."""
    nm = str(name or "").strip().lower()
    lab = str(primary or "").lower().replace("o/w", "o-w").replace("w/o", "w-o")
    sec = str(secondary or "").lower()
    seg0 = lab.split("/")[0]

    if nm == WATER.lower():
        return "water"
    if "preservative boost" in sec or "preservative boost" in lab:
        return "booster"
    # Natural antimicrobials support a preservative system but cannot anchor it.
    if "natural preserv" in seg0 or "natural antimicrobial" in seg0:
        return "booster"
    if "antidandruff" in seg0:
        return "active"
    if "silicone surfactant" in seg0:
        return "conditioning"
    if "foam booster" in seg0 or ("surfactant" in lab and (
            "amphoteric" in lab or "betaine" in nm or "sultaine" in nm)):
        return "secondary_surfactant"
    if any(s in lab for s in ("surfactant", "cleanser", "sulfonate")):
        return "surfactant"
    if "emulsif" in seg0:
        return "emulsifier"
    if "preserv" in seg0:
        return "preservative"
    if any(s in seg0 for s in ("thicken", "gum", "rheolog", "gelling")):
        return "thickener"
    if "thicken" in lab and "emollient" in seg0:      # fatty alcohols / stearic acid
        return "thickener"
    if "chelat" in seg0 or "sequestr" in seg0:
        return "chelator"
    if re.search(r"\bph\b", seg0) or "buffer" in seg0 or "neutraliz" in seg0:
        return "ph_adjuster"
    if any(s in seg0 for s in ("humect", "nmf", "osmolyte")) or ("solvent" in seg0 and "humect" in lab):
        return "humectant"
    if "fragrance" in seg0 or "essential oil" in seg0:
        return "fragrance"
    if any(s in seg0 for s in _OIL):
        return "oil"
    if "condition" in seg0:
        return "conditioning"
    if any(s in lab for s in _ACTIVE):
        return "active"
    return "other"


def assign_roles(db: pd.DataFrame) -> pd.Series:
    prim = db["Primary_Function"] if "Primary_Function" in db.columns else db["Function"]
    sec = db["Secondary_Function"] if "Secondary_Function" in db.columns else pd.Series("", index=db.index)
    return pd.Series([classify_role(n, p, s) for n, p, s in
                      zip(db["Ingredient"], prim.fillna(""), sec.fillna(""))], index=db.index)


# ── Templates ─────────────────────────────────────────────────────────────────

def _phase(name, roles, lo, hi, required, max_ingredients=3, anchor=None):
    p = {"name": name, "functions_allowed": list(roles), "min_pct": lo, "max_pct": hi,
         "required": required, "max_ingredients": max_ingredients}
    if anchor:
        # At least `share` of the phase must come from `roles` (e.g. a real
        # preservative, not boosters alone).
        p["anchor"] = {"functions": list(anchor[0]), "min_share": anchor[1]}
    return p


_PRESERVATIVE = _phase("Preservative", ["preservative", "booster"], 0.5, 1.5, True, max_ingredients=2,
                       anchor=(["preservative"], 0.5))
_PH = _phase("pH adjuster", ["ph_adjuster", "chelator"], 0.0, 0.5, False, max_ingredients=2)

PRODUCT_TEMPLATES: Dict[str, dict] = {
    "ow_cream": {
        "product_type": "ow_cream",
        "label": "O/W cream",
        "vertical": "personal_care",
        "qs_phase": "Water",
        "process": "emulsification",
        "water_based": True,
        "target_ph": 5.5,
        "phases": [
            _phase("Water", ["water"], 60.0, 80.0, True, max_ingredients=1),
            _phase("Humectant", ["humectant"], 2.0, 8.0, True, max_ingredients=2),
            _phase("Oil", ["oil"], 8.0, 25.0, True, max_ingredients=4),
            _phase("Emulsifier", ["emulsifier"], 2.0, 7.0, True, max_ingredients=2),
            _phase("Thickener / stabilizer", ["thickener"], 0.2, 3.0, True, max_ingredients=2),
            deepcopy(_PRESERVATIVE),
            _phase("Actives", ["active"], 0.0, 5.0, False),
            deepcopy(_PH),
        ],
    },
    "ow_lotion": {
        "product_type": "ow_lotion",
        "label": "O/W lotion",
        "vertical": "personal_care",
        "qs_phase": "Water",
        "process": "emulsification",
        "water_based": True,
        "target_ph": 5.5,
        "phases": [
            _phase("Water", ["water"], 70.0, 88.0, True, max_ingredients=1),
            _phase("Humectant", ["humectant"], 2.0, 6.0, True, max_ingredients=2),
            _phase("Oil", ["oil"], 3.0, 12.0, True, max_ingredients=4),
            _phase("Emulsifier", ["emulsifier"], 1.5, 4.0, True, max_ingredients=2),
            _phase("Thickener / stabilizer", ["thickener"], 0.1, 1.5, True, max_ingredients=2),
            deepcopy(_PRESERVATIVE),
            _phase("Actives", ["active"], 0.0, 3.0, False),
            deepcopy(_PH),
        ],
    },
    "sulfate_free_shampoo": {
        "product_type": "sulfate_free_shampoo",
        "label": "Sulfate-free shampoo",
        "vertical": "personal_care",
        "qs_phase": "Water",
        "process": "blending",
        "water_based": True,
        "target_ph": 5.5,
        "exclude_name_patterns": [r"\bsulfate\b", r"\bsulphate\b"],
        "phases": [
            _phase("Water", ["water"], 65.0, 85.0, True, max_ingredients=1),
            _phase("Primary surfactant", ["surfactant"], 6.0, 14.0, True),
            _phase("Secondary surfactant", ["secondary_surfactant"], 2.0, 6.0, True, max_ingredients=2),
            _phase("Conditioning", ["conditioning"], 0.0, 2.0, False, max_ingredients=2),
            _phase("Thickener", ["thickener"], 0.2, 2.0, True, max_ingredients=2),
            _phase("Humectant", ["humectant"], 0.0, 3.0, False, max_ingredients=2),
            deepcopy(_PRESERVATIVE),
            _phase("Actives", ["active"], 0.0, 1.0, False, max_ingredients=2),
            deepcopy(_PH),
        ],
    },
}

# What a finished product means for a vertical when no template is given.
DEFAULT_TEMPLATE_BY_VERTICAL = {"personal_care": "ow_cream"}

# Score cap for a water-based template blend missing water or a preservative.
MISSING_ESSENTIAL_CAP = 40.0


def list_templates(vertical: Optional[str] = None) -> List[dict]:
    return [deepcopy(t) for t in PRODUCT_TEMPLATES.values()
            if vertical is None or t["vertical"] == vertical]


def get_template(name: str) -> Optional[dict]:
    t = PRODUCT_TEMPLATES.get(str(name or "").strip().lower())
    return deepcopy(t) if t else None


def default_template_for(vertical: Optional[str]) -> Optional[dict]:
    key = DEFAULT_TEMPLATE_BY_VERTICAL.get(vertical or "")
    return get_template(key) if key else None


def template_pool(pool: pd.DataFrame, template: dict) -> Tuple[pd.DataFrame, List[str]]:
    """Drop ingredients the template excludes by name (e.g. sulfates)."""
    pats = template.get("exclude_name_patterns") or []
    if not pats:
        return pool, []
    rx = re.compile("|".join(pats), re.I)
    drop = pool["Ingredient"].astype(str).str.contains(rx)
    return pool[~drop], sorted(pool.loc[drop, "Ingredient"].tolist())


# ── Coverage scoring ──────────────────────────────────────────────────────────

def phase_breakdown(blend: Dict[str, float], db: pd.DataFrame, template: dict) -> Dict[str, Dict[str, float]]:
    """{phase name: {ingredient: wt%}}; ingredients no phase accepts go under 'Unassigned'."""
    idx = db.drop_duplicates("Ingredient").set_index("Ingredient")
    role_of = {}
    for ing in blend:
        if ing == WATER:
            role_of[ing] = "water"
        elif ing in idx.index:
            row = idx.loc[ing]
            role_of[ing] = classify_role(ing, row.get("Primary_Function", row.get("Function", "")),
                                         row.get("Secondary_Function", ""))
        else:
            role_of[ing] = "other"
    out: Dict[str, Dict[str, float]] = {p["name"]: {} for p in template["phases"]}
    for ing, pct in blend.items():
        phase = next((p["name"] for p in template["phases"] if role_of[ing] in p["functions_allowed"]),
                     "Unassigned")
        out.setdefault(phase, {})[ing] = round(float(pct), 2)
    return out


def function_coverage(blend: Dict[str, float], db: pd.DataFrame, template: dict) -> Tuple[dict, float, List[str]]:
    """Score a blend against a template.

    Returns (coverage, completeness, unmet):
      coverage:     {phase: {functions, pct, min_pct, max_pct, required, status}}
                    status is met / unmet / over_max for required phases, and
                    optional / over_max for optional ones.
      completeness: share of required phases at or above their minimum (0-1).
      unmet:        names of required phases below their minimum.
    """
    breakdown = phase_breakdown(blend, db, template)
    coverage, unmet = {}, []
    n_req = 0
    for p in template["phases"]:
        pct = round(sum(breakdown.get(p["name"], {}).values()), 2)
        if pct > p["max_pct"] + 0.05:
            status = "over_max"
        elif p["required"]:
            status = "met" if pct >= p["min_pct"] - 0.05 and pct > 0 else "unmet"
        else:
            status = "optional"
        if p["required"]:
            n_req += 1
            if status == "unmet":
                unmet.append(p["name"])
        coverage[p["name"]] = {
            "functions": p["functions_allowed"], "pct": pct,
            "min_pct": p["min_pct"], "max_pct": p["max_pct"],
            "required": p["required"], "status": status,
        }
    if breakdown.get("Unassigned"):
        coverage["Unassigned"] = {"functions": [], "pct": round(sum(breakdown["Unassigned"].values()), 2),
                                  "min_pct": 0.0, "max_pct": 0.0, "required": False, "status": "not_in_template"}
    completeness = (n_req - len(unmet)) / n_req if n_req else 1.0
    return coverage, completeness, unmet


def adjusted_performance(perf: float, completeness: float, unmet: List[str], template: dict) -> float:
    """Multiply by completeness; cap at MISSING_ESSENTIAL_CAP when a water-based
    product lacks water or a preservative."""
    score = perf * completeness
    if template.get("water_based"):
        essentials = {template["qs_phase"]} | {p["name"] for p in template["phases"]
                                               if "preservative" in p["functions_allowed"]}
        if essentials & set(unmet):
            score = min(score, MISSING_ESSENTIAL_CAP)
    return round(score, 1)
