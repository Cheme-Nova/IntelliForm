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
    "secondary_surfactant", "conditioning", "fragrance",
    # other verticals
    "solvent", "coupling", "builder", "enzyme", "bleach", "bleach_activator",
    "optical_brightener", "anti_redeposition", "softener", "defoamer", "biocide",
    "corrosion_inhibitor", "dispersant", "wetting", "pigment", "extender", "binder",
    "coalescent", "drier", "additive", "monomer", "filler", "disintegrant", "lubricant",
    "glidant", "film_coat", "sweetener", "acidulant", "flavor", "color", "protein",
    "fiber", "fortifier", "dough_conditioner", "glazing", "adjuvant", "fertilizer",
    "ointment_base", "other",
]

_OIL = ("emollient", "oil", "butter", "wax", "squal", "silicone", "volatile")
_ACTIVE = ("active", "antioxid", "extract", "sooth", "brighten", "peptide",
           "vitamin", "exfoliant", "heal", "anti-", "retin",
           "barrier", "calming", "hydrator", "filler", "exopolysacch", "sugar",
           "antidandruff", "antifungal", "astringent", "skin conditioning")


def _classify_personal_care(name: str, primary: str, secondary: str = "") -> str:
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
    if any(s in lab for s in _ACTIVE) or re.search(r"\b(aha|pha)\b", lab):
        return "active"
    return "other"


# Roles for the other verticals, matched in order against the label with its
# vertical prefix removed (first the part before '/', then the whole label).
# Each stem is a regular expression.
_VERTICAL_PREFIX = re.compile(
    r"^(personal care|pharma/food|pharma/agri|pharma/personal care|food/pharma|fabric/personal care|"
    r"pharma|food|fabric|industrial|paint/coatings|paint|coatings|agri|agricultural)\s+")
_OTHER_RULES: List[Tuple[str, Tuple[str, ...]]] = [
    ("additive", ("encapsulant",)),
    ("fragrance", ("fragrance", "perfume")),
    ("active", ("antioxid",)),
    ("oil", ("lipid",)),
    ("solvent", ("solubiliz",)),
    ("enzyme", ("enzyme", "protease", "amylase", "lipase", "cellulase", "mannanase", "pectinase")),
    ("bleach_activator", ("bleach activator", "bleach catalyst")),
    ("bleach", ("bleach", "oxidizing", r"\boxidant")),
    ("optical_brightener", ("brightener", r"\boba\b")),
    ("anti_redeposition", ("redeposition", "anti-greying", "soil release", "dye transfer", "soil anti")),
    ("softener", ("softener",)),
    ("builder", ("builder", "filler/sodium", "sodium source", "cleaner")),
    ("defoamer", ("defoam", "antifoam")),
    ("biocide", ("biocide", "sanitizer", "disinfect")),
    ("corrosion_inhibitor", ("corrosion", "passivat", "scale inhib", "scale/corrosion")),
    ("coupling", ("hydrotrope", "coupling")),
    ("ointment_base", ("ointment", "petrolatum")),
    ("solvent", ("solvent", "cosolvent", "degreaser", "reactive diluent")),
    ("ph_adjuster", ("descal", "etching", "ph adjuster", "ph neutraliz", "ph modifier", "buffer", "saponifier")),
    ("dispersant", ("dispers",)),
    ("wetting", ("wetting", "superwetter", "leveling")),
    ("pigment", ("pigment", "opacifier")),
    ("extender", ("extender", "flatting", "matting")),
    ("coalescent", ("coalesc", "plasticizer")),
    ("drier", ("drier",)),
    ("monomer", ("monomer", "crosslink")),
    ("film_coat", ("film coat", "tablet coat", "enteric", "capsule", "sustained release film")),
    ("binder", ("binder", "resin", "alkyd", "latex", "pud", "film former")),
    ("additive", (r"\buv\b", "weather", "slip", "surface modifier", r"\bwax")),
    ("disintegrant", ("disintegrant",)),
    ("lubricant", ("lubricant",)),
    ("glidant", ("glidant", "flow aid", "anticaking")),
    ("thickener", ("rheolog", "thicken", "heur", "hase", "viscosifier", "viscosity", "gelling",
                   "gel base", "suspending", "stabilizer", "modified starch", "stabilized starch",
                   "electrolyte", "mucoadhesive", "matrix former", "controlled release matrix")),
    ("sweetener", ("sweeten", "sugar alcohol")),
    ("filler", ("filler", r"\bdci\b", "bulking", "carrier", "excipient/vehicle")),
    ("acidulant", ("acidul", "leavening")),
    ("flavor", ("flavor", "taste", "cooling agent")),
    ("color", ("color",)),
    ("emulsifier", ("emulsif", "saponin")),
    ("protein", ("protein",)),
    ("fiber", ("fiber", "prebiotic")),
    ("fortifier", ("fortif", "mineral", "supplement")),
    ("dough_conditioner", ("dough", "bread improver", "yeast nutrient")),
    ("glazing", ("glazing", "release agent")),
    ("adjuvant", ("adjuvant", "spreader", "sticker")),
    ("fertilizer", ("fertiliz", "micronutrient", "humate", "soil amendment", "soil condition",
                    "soil acidifier", "chelate")),
    ("secondary_surfactant", ("amphoteric", "foam booster", "foam stabilizer")),
    ("surfactant", ("surfactant",)),
    ("chelator", ("chelat", "sequestr")),
    ("preservative", ("preserv", "antimicrob", "bacteriocin", "antifungal")),
    ("humectant", ("humect",)),
    ("oil", (r"\boil\b", "lipid", r"\bmct\b", "fatty acid", "vehicle")),
    ("active", ("active", "insecticid", "fungicid", "pesticid", "herbicid", "biocontrol", "entomopath",
                "miticid", "acaricid", "molluscicid", "repellent", "growth", "biostimul", "elicitor",
                "auxin", "particle film", "antacid", "laxative", "analgesic", "antiseptic", "mucolytic",
                "alkaloid", "expander", "functional", "probiotic", "adaptogen", "nootropic", "extract",
                "antioxid", "vitamin", "nsaid", "counterirritant", "bioavailability", "complex",
                "suffocant", "desiccant", "bactericid", "stimulant")),
]


def _classify_other_vertical(nm: str, lab: str) -> str:
    lab = _VERTICAL_PREFIX.sub("", lab.strip())
    seg0 = lab.split("/")[0]
    for text in (seg0, lab):
        for role, stems in _OTHER_RULES:
            if any(re.search(st, text) for st in stems):
                return role
    return "other"


def classify_role(name: str, primary: str, secondary: str = "", vertical: Optional[str] = None) -> str:
    """Map an ingredient to one phase role. Personal-care (and unknown-vertical)
    ingredients use the personal-care rules; the other verticals use their own
    rule table first, then fall back to the personal-care rules."""
    if vertical and vertical != "personal_care" and str(name or "").strip().lower() != WATER.lower():
        lab = str(primary or "").lower().replace("o/w", "o-w").replace("w/o", "w-o")
        role = _classify_other_vertical(str(name or "").lower(), lab)
        if role != "other":
            return role
    return _classify_personal_care(name, primary, secondary)


def assign_roles(db: pd.DataFrame) -> pd.Series:
    prim = db["Primary_Function"] if "Primary_Function" in db.columns else db["Function"]
    sec = db["Secondary_Function"] if "Secondary_Function" in db.columns else pd.Series("", index=db.index)
    vert = db["Vertical"] if "Vertical" in db.columns else pd.Series(None, index=db.index)
    return pd.Series([classify_role(n, p, s, v) for n, p, s, v in
                      zip(db["Ingredient"], prim.fillna(""), sec.fillna(""), vert)], index=db.index)


# ── Templates ─────────────────────────────────────────────────────────────────

def _phase(name, roles, lo, hi, required, max_ingredients=3, anchor=None, include=None, exclude=None):
    p = {"name": name, "functions_allowed": list(roles), "min_pct": lo, "max_pct": hi,
         "required": required, "max_ingredients": max_ingredients}
    if include:
        # Only ingredients whose name matches one of these patterns (e.g. oil-
        # soluble actives for an EC, waterborne binders for a latex paint).
        p["include_name_patterns"] = list(include)
    if exclude:
        p["exclude_name_patterns"] = list(exclude)
    if anchor:
        # At least `share` of the phase must come from `roles` (e.g. a real
        # preservative, not boosters alone).
        p["anchor"] = {"functions": list(anchor[0]), "min_share": anchor[1]}
    return p


# Silicones, by name and by function label: a name-only list missed
# "Bis-PEG-18 Methyl Ether Dimethyl Silane" (labelled "Silicone Humectant").
_SILICONE_NAMES = [r"silicone", r"methicone", r"silox", r"silane", r"silyl", r"siloxy"]
_SILICONE_FUNCTIONS = [r"silicone"]
# Fully synthetic polymers (carbomers, acrylates, synthetic polyquaterniums,
# plastics) for silicone-free / microplastic-free briefs. Plant polymers (gums,
# cellulose ethers, cationic guar, cassia and starch) and cellulose-based
# Polyquaternium-10 stay; ethoxylates have their own exclude_ethoxylates switch.
_SYNTHETIC_POLYMER_NAMES = [r"carbomer", r"acrylat", r"acryloyl", r"acrylamide",
                            r"polyquaternium-(?!10\b)\d+", r"\bnylon",
                            r"polyethylene\b(?!\s+glycol)", r"polypropylene\b(?!\s+glycol)",
                            r"polystyrene", r"polyvinyl", r"vinylpyrrolidone", r"\bpvp\b",
                            r"polyurethane"]
# Cationic surfactants (alkyl quats, amidoamines, esterquats) form the lamellar
# gel network with fatty alcohols; cationic polymers (guar, polyquaternium)
# deposit but cannot build it, so they are additives, not the anchor.
_CATIONIC_SURFACTANT = [r"(?:cet|behen|stear|cetear)trimonium", r"amidopropyl dimethylamine", r"esterquat"]
_FATTY_ALCOHOL = [r"\b(?:cetyl|stearyl|cetearyl|behenyl) alcohol"]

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
        # Emulsifier system HLB within ±2 of the oil phase's required HLB, and
        # at least 8: below that an emulsifier system favours W/O (Griffin)
        "hlb_match": {"tolerance": 2.0, "min_hlb": 8.0},
        "phases": [
            _phase("Water", ["water"], 60.0, 80.0, True, max_ingredients=1),
            _phase("Humectant", ["humectant"], 2.0, 8.0, True, max_ingredients=2),
            _phase("Oil", ["oil"], 8.0, 25.0, True, max_ingredients=4),
            _phase("Emulsifier", ["emulsifier"], 2.0, 7.0, True, max_ingredients=2),
            _phase("Thickener / stabilizer", ["thickener"], 0.2, 3.0, True, max_ingredients=2),
            deepcopy(_PRESERVATIVE),
            _phase("Actives", ["active"], 0.0, 5.0, False),
            # Required: holds the target pH that pH-dependent preservatives need.
            # At least half from a real pH adjuster, not a chelator alone.
            _phase("pH adjuster", ["ph_adjuster", "chelator"], 0.05, 0.5, True, max_ingredients=2,
                   anchor=(["ph_adjuster"], 0.5)),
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
        "hlb_match": {"tolerance": 2.0, "min_hlb": 8.0},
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
    "rinse_off_conditioner": {
        "product_type": "rinse_off_conditioner",
        "label": "Rinse-off hair conditioner (silicone- and synthetic-polymer-free)",
        "vertical": "personal_care",
        "qs_phase": "Water",
        "process": "emulsification",
        "water_based": True,
        # Acidic, so the hair surface stays cationic-receptive and the amidoamine
        # is protonated.
        "target_ph": 4.0,
        "exclude_name_patterns": _SILICONE_NAMES + _SYNTHETIC_POLYMER_NAMES,
        "exclude_function_patterns": _SILICONE_FUNCTIONS,
        "phases": [
            _phase("Water", ["water"], 75.0, 92.0, True, max_ingredients=1),
            _phase("Cationic surfactant", ["conditioning"], 1.0, 3.0, True, max_ingredients=2,
                   include=_CATIONIC_SURFACTANT),
            # Fatty alcohols are tagged thickener or (behenyl) oil; either way they
            # belong here, not in the oil phase.
            _phase("Fatty alcohol", ["thickener", "oil"], 3.0, 8.0, True, max_ingredients=2,
                   include=_FATTY_ALCOHOL),
            _phase("Conditioning oils / esters", ["oil"], 0.0, 3.0, False, max_ingredients=2,
                   exclude=_FATTY_ALCOHOL),
            # Cationic polymers, proteins, panthenol
            _phase("Conditioning additives", ["conditioning"], 0.0, 1.0, False, max_ingredients=2,
                   exclude=_CATIONIC_SURFACTANT),
            _phase("Humectant", ["humectant"], 0.0, 3.0, False, max_ingredients=2),
            deepcopy(_PRESERVATIVE),
            _phase("pH adjuster", ["ph_adjuster", "chelator"], 0.05, 0.5, True, max_ingredients=2,
                   anchor=(["ph_adjuster"], 0.5)),
        ],
    },
}

# ── Other verticals ───────────────────────────────────────────────────────────

_WATERBORNE_BINDER = [r"emulsion", r"latex", r"acrylic", r"vinyl", r"\bvae\b", r"\bpud\b", r"dispersion",
                      r"waterborne", r"polyurethane"]
_EC_ACTIVE = [r"\boil\b", r"pyreth", r"azadirachtin", r"extract", r"eugenol", r"thymol", r"carvacrol",
              r"citronell", r"geraniol", r"limonene", r"capsaicin", r"garlic", r"cinnamald"]
# Iodine sanitizers (PVP-I) tint the product and stain surfaces and fabric, so they
# are never a sensible in-can preservative for cleaners, laundry or coatings.
_NO_IODINE = [r"iodine"]
_AG_SALTS = [r"sulfate", r"nitrate", r"rosin"]
_NOT_ORAL = [r"thiomersal", r"benzalkonium", r"acetone", r"dichloromethane", r"hexane", r"methanol",
             r"isopropyl", r"ethyl acetate", r"myristicin"]

_MORE_TEMPLATES: Dict[str, dict] = {
    # Industrial
    "hd_degreaser": {
        "product_type": "hd_degreaser", "label": "Heavy-duty aqueous degreaser", "vertical": "industrial",
        "qs_phase": "Water", "process": "blending", "water_based": True,
        "phases": [
            _phase("Water", ["water"], 55.0, 90.0, True, max_ingredients=1),
            _phase("Surfactants", ["surfactant", "secondary_surfactant", "wetting"], 3.0, 12.0, True),
            _phase("Solvent / coupler", ["solvent", "coupling"], 3.0, 15.0, True, max_ingredients=2),
            _phase("Builder", ["builder"], 1.0, 8.0, True, max_ingredients=2),
            _phase("Chelator", ["chelator"], 0.5, 3.0, True, max_ingredients=1),
            _phase("Corrosion inhibitor", ["corrosion_inhibitor"], 0.0, 1.0, False, max_ingredients=1),
            _phase("pH adjuster", ["ph_adjuster"], 0.0, 3.0, False, max_ingredients=1),
            _phase("Defoamer", ["defoamer"], 0.0, 0.3, False, max_ingredients=1),
            _phase("Preservative", ["biocide", "preservative"], 0.0, 0.2, False, max_ingredients=1, exclude=_NO_IODINE),
        ],
    },
    "hard_surface_cleaner": {
        "product_type": "hard_surface_cleaner", "label": "Hard-surface cleaner (ready to use)",
        "vertical": "industrial", "qs_phase": "Water", "process": "blending", "water_based": True,
        "phases": [
            _phase("Water", ["water"], 85.0, 98.0, True, max_ingredients=1),
            _phase("Surfactants", ["surfactant", "secondary_surfactant", "wetting"], 1.0, 6.0, True, max_ingredients=2),
            _phase("Solvent / coupler", ["solvent", "coupling"], 0.5, 6.0, True, max_ingredients=2),
            _phase("Chelator", ["chelator"], 0.1, 1.0, True, max_ingredients=1),
            _phase("Builder", ["builder"], 0.0, 2.0, False, max_ingredients=1),
            _phase("pH adjuster", ["ph_adjuster"], 0.0, 1.0, False, max_ingredients=1),
            _phase("Preservative", ["biocide", "preservative"], 0.02, 0.3, True, max_ingredients=1, exclude=_NO_IODINE),
        ],
    },
    "solvent_degreaser": {
        "product_type": "solvent_degreaser", "label": "Solvent degreaser (non-aqueous)",
        "vertical": "industrial", "qs_phase": "Solvent", "process": "blending", "water_based": False,
        "phases": [
            _phase("Solvent", ["solvent"], 75.0, 98.0, True, max_ingredients=2),
            _phase("Surfactant / emulsifier", ["surfactant", "emulsifier"], 1.0, 15.0, True, max_ingredients=2),
            _phase("Coupler", ["coupling"], 0.0, 5.0, False, max_ingredients=1),
            _phase("Corrosion inhibitor", ["corrosion_inhibitor"], 0.0, 1.0, False, max_ingredients=1),
        ],
    },
    # Fabric & laundry
    "laundry_liquid": {
        "product_type": "laundry_liquid", "label": "Liquid laundry detergent", "vertical": "fabric_laundry",
        "qs_phase": "Water", "process": "blending", "water_based": True,
        "phases": [
            _phase("Water", ["water"], 45.0, 80.0, True, max_ingredients=1),
            _phase("Surfactants", ["surfactant"], 8.0, 25.0, True),
            _phase("Secondary surfactant", ["secondary_surfactant"], 0.0, 4.0, False, max_ingredients=1),
            _phase("Builder", ["builder"], 0.5, 5.0, True, max_ingredients=2),
            _phase("Chelator", ["chelator"], 0.2, 2.0, True, max_ingredients=1),
            _phase("Enzymes", ["enzyme"], 0.2, 2.0, True),
            _phase("Anti-redeposition", ["anti_redeposition", "dispersant"], 0.2, 2.0, True, max_ingredients=2),
            _phase("Optical brightener", ["optical_brightener"], 0.0, 0.3, False, max_ingredients=1),
            _phase("Solvent / hydrotrope", ["solvent", "coupling", "humectant"], 0.0, 8.0, False, max_ingredients=2),
            _phase("Fragrance", ["fragrance"], 0.0, 1.0, False, max_ingredients=1),
            _phase("Preservative", ["preservative", "biocide"], 0.0, 0.3, False, max_ingredients=1, exclude=_NO_IODINE),
            _phase("pH adjuster", ["ph_adjuster"], 0.0, 2.0, False, max_ingredients=1),
        ],
    },
    "fabric_softener": {
        "product_type": "fabric_softener", "label": "Fabric softener (rinse-added)", "vertical": "fabric_laundry",
        "qs_phase": "Water", "process": "blending", "water_based": True,
        "phases": [
            _phase("Water", ["water"], 80.0, 95.0, True, max_ingredients=1),
            _phase("Softener", ["softener"], 3.0, 15.0, True, max_ingredients=2),
            _phase("Fragrance", ["fragrance"], 0.2, 1.5, True, max_ingredients=1),
            _phase("Emulsifier", ["emulsifier", "surfactant"], 0.0, 2.0, False, max_ingredients=1),
            _phase("Viscosity control", ["thickener"], 0.0, 0.5, False, max_ingredients=1),
            _phase("Preservative", ["preservative", "biocide"], 0.0, 0.2, False, max_ingredients=1, exclude=_NO_IODINE),
            _phase("pH adjuster", ["ph_adjuster"], 0.0, 0.3, False, max_ingredients=1),
        ],
    },
    "laundry_powder": {
        "product_type": "laundry_powder", "label": "Powder laundry detergent", "vertical": "fabric_laundry",
        "qs_phase": "Builder / filler", "process": "blending", "water_based": False,
        "phases": [
            _phase("Builder / filler", ["builder", "filler"], 30.0, 80.0, True),
            _phase("Surfactants", ["surfactant"], 8.0, 25.0, True),
            _phase("Bleach", ["bleach"], 0.0, 20.0, False, max_ingredients=1),
            _phase("Bleach activator", ["bleach_activator"], 0.0, 5.0, False, max_ingredients=1),
            _phase("Enzymes", ["enzyme"], 0.3, 2.0, True),
            _phase("Anti-redeposition", ["anti_redeposition", "dispersant"], 0.5, 3.0, True, max_ingredients=2),
            _phase("Optical brightener", ["optical_brightener"], 0.0, 0.3, False, max_ingredients=1),
            _phase("Fragrance", ["fragrance"], 0.0, 0.5, False, max_ingredients=1),
        ],
    },
    # Agricultural
    "ag_ec": {
        "product_type": "ag_ec", "label": "Emulsifiable concentrate (EC)", "vertical": "agricultural",
        "qs_phase": "Solvent / carrier oil", "process": "blending", "water_based": False,
        "phases": [
            _phase("Solvent / carrier oil", ["solvent", "oil", "adjuvant"], 40.0, 85.0, True, max_ingredients=2,
                   exclude=_AG_SALTS),
            _phase("Active", ["active"], 5.0, 45.0, True, max_ingredients=2, include=_EC_ACTIVE),
            _phase("Emulsifiers", ["emulsifier", "surfactant"], 5.0, 15.0, True, max_ingredients=2),
        ],
    },
    "ag_oil_adjuvant": {
        "product_type": "ag_oil_adjuvant", "label": "Oil adjuvant (crop oil / MSO type)", "vertical": "agricultural",
        "qs_phase": "Oil", "process": "blending", "water_based": False,
        "phases": [
            _phase("Oil", ["oil", "adjuvant", "solvent"], 75.0, 92.0, True, max_ingredients=2, exclude=_AG_SALTS),
            _phase("Surfactant / emulsifier", ["surfactant", "emulsifier"], 8.0, 25.0, True, max_ingredients=2),
        ],
    },
    "ag_sl_biostimulant": {
        "product_type": "ag_sl_biostimulant", "label": "Soluble liquid biostimulant (SL)", "vertical": "agricultural",
        "qs_phase": "Water", "process": "blending", "water_based": True,
        "phases": [
            _phase("Water", ["water"], 50.0, 95.0, True, max_ingredients=1),
            _phase("Biostimulant / nutrients", ["fertilizer", "active"], 5.0, 45.0, True,
                   include=[r"humic", r"fulvic", r"kelp", r"seaweed", r"amino", r"vinegar", r"compost",
                            r"vermi", r"worm", r"silicate", r"sulfate", r"nitrate", r"phosphate", r"chelate",
                            r"boric", r"molasses", r"chitosan", r"triacontanol"]),
            _phase("Chelator", ["chelator"], 0.0, 5.0, False, max_ingredients=1),
            _phase("Wetter / adjuvant", ["surfactant", "wetting", "adjuvant"], 0.0, 2.0, False, max_ingredients=1,
                   exclude=_AG_SALTS + [r"\boil\b", r"concentrate"]),
            _phase("Preservative", ["preservative", "biocide"], 0.0, 0.5, False, max_ingredients=1, exclude=_NO_IODINE),
        ],
    },
    # Paint & coatings
    "latex_paint_interior": {
        "product_type": "latex_paint_interior", "label": "Interior latex wall paint",
        "vertical": "paint_coatings", "qs_phase": "Water", "process": "blending", "water_based": True,
        "phases": [
            _phase("Water", ["water"], 20.0, 45.0, True, max_ingredients=1),
            _phase("Binder", ["binder"], 15.0, 35.0, True, max_ingredients=1, include=_WATERBORNE_BINDER,
                   exclude=[r"epoxy"]),
            _phase("White pigment", ["pigment"], 5.0, 25.0, True, max_ingredients=1, include=[r"titanium"]),
            _phase("Tint", ["pigment"], 0.0, 2.0, False, max_ingredients=1, exclude=[r"titanium"]),
            _phase("Extender", ["extender"], 5.0, 30.0, True, max_ingredients=2),
            _phase("Dispersant", ["dispersant"], 0.2, 1.5, True, max_ingredients=1),
            _phase("Thickener", ["thickener"], 0.2, 2.0, True, max_ingredients=2),
            _phase("Coalescent", ["coalescent"], 0.0, 4.0, False, max_ingredients=1),
            _phase("Defoamer", ["defoamer"], 0.1, 0.5, True, max_ingredients=1),
            _phase("In-can biocide", ["biocide", "preservative"], 0.05, 0.3, True, max_ingredients=1, exclude=_NO_IODINE),
            _phase("Additives", ["wetting", "additive"], 0.0, 1.0, False, max_ingredients=1),
            _phase("pH adjuster", ["ph_adjuster"], 0.0, 0.3, False, max_ingredients=1),
        ],
    },
    "alkyd_enamel": {
        "product_type": "alkyd_enamel", "label": "Solventborne alkyd enamel", "vertical": "paint_coatings",
        "qs_phase": "Solvent", "process": "blending", "water_based": False,
        "phases": [
            _phase("Solvent", ["solvent"], 20.0, 45.0, True, max_ingredients=2, exclude=[r"acrylate"]),
            _phase("Binder", ["binder"], 30.0, 60.0, True, max_ingredients=2,
                   include=[r"alkyd", r"linseed", r"tung", r"rosin", r"\boil\b"]),
            _phase("Pigment", ["pigment"], 0.0, 25.0, False, max_ingredients=2),
            _phase("Extender", ["extender"], 0.0, 15.0, False, max_ingredients=1),
            _phase("Drier", ["drier"], 0.1, 1.5, True, max_ingredients=2),
            _phase("Dispersant", ["dispersant"], 0.0, 1.0, False, max_ingredients=1),
            _phase("Rheology", ["thickener"], 0.0, 1.0, False, max_ingredients=1),
            _phase("Additives", ["additive", "wetting"], 0.0, 1.0, False, max_ingredients=1),
        ],
    },
    "wb_clear_coat": {
        "product_type": "wb_clear_coat", "label": "Waterborne clear wood coating",
        "vertical": "paint_coatings", "qs_phase": "Water", "process": "blending", "water_based": True,
        "phases": [
            _phase("Water", ["water"], 35.0, 65.0, True, max_ingredients=1),
            _phase("Binder", ["binder"], 25.0, 55.0, True, max_ingredients=2, include=_WATERBORNE_BINDER),
            _phase("Coalescent", ["coalescent"], 1.0, 6.0, True, max_ingredients=1),
            _phase("Defoamer", ["defoamer"], 0.1, 0.5, True, max_ingredients=1),
            _phase("Matting agent", ["extender"], 0.0, 4.0, False, max_ingredients=1,
                   include=[r"silica", r"matting", r"flatting"]),
            _phase("Additives", ["wetting", "additive"], 0.0, 2.0, False, max_ingredients=2),
            _phase("Thickener", ["thickener"], 0.0, 1.0, False, max_ingredients=1),
            _phase("In-can biocide", ["biocide", "preservative"], 0.05, 0.3, True, max_ingredients=1, exclude=_NO_IODINE),
            _phase("pH adjuster", ["ph_adjuster"], 0.0, 0.3, False, max_ingredients=1),
        ],
    },
    # Pharmaceutical
    "ir_tablet": {
        "product_type": "ir_tablet", "label": "Immediate-release tablet (direct compression)",
        "vertical": "pharmaceutical", "qs_phase": "Filler", "process": "direct_compression",
        "water_based": False,
        "phases": [
            _phase("Filler", ["filler"], 40.0, 90.0, True, max_ingredients=2,
                   exclude=[r"\boil\b", r"triglycer", r"syrup", r"solution"]),
            # Liquid oils (e.g. peppermint oil, tagged "Essential Oil/Active") can't be
            # direct-compressed as the active either.
            _phase("Active", ["active", "fortifier"], 1.0, 40.0, True, max_ingredients=1,
                   exclude=[r"\boil\b", r"triglycer"]),
            _phase("Disintegrant", ["disintegrant"], 2.0, 8.0, True, max_ingredients=1),
            _phase("Binder", ["binder"], 0.0, 10.0, False, max_ingredients=1,
                   include=[r"povidone", r"\bpvp\b", r"hydroxypropyl", r"\bhpc\b", r"hypromellose", r"starch",
                            r"polyethylene glycol", r"\bpeg\b", r"acacia", r"gelatin", r"polyvinyl alcohol"]),
            _phase("Lubricant", ["lubricant"], 0.25, 2.0, True, max_ingredients=1),
            _phase("Glidant", ["glidant"], 0.0, 1.0, False, max_ingredients=1),
        ],
    },
    "oral_syrup": {
        "product_type": "oral_syrup", "label": "Oral syrup", "vertical": "pharmaceutical",
        "qs_phase": "Water", "process": "blending", "water_based": True, "target_ph": 4.5,
        "exclude_name_patterns": _NOT_ORAL,
        "phases": [
            _phase("Water", ["water"], 30.0, 80.0, True, max_ingredients=1),
            _phase("Sweetener / vehicle", ["sweetener", "humectant"], 10.0, 60.0, True, max_ingredients=2),
            _phase("Active", ["active", "fortifier"], 0.1, 10.0, True, max_ingredients=1),
            _phase("Preservative", ["preservative"], 0.05, 0.3, True, max_ingredients=2),
            _phase("Cosolvent", ["solvent"], 0.0, 20.0, False, max_ingredients=1),
            _phase("Buffer", ["ph_adjuster"], 0.0, 1.0, False, max_ingredients=1),
            _phase("Flavor", ["flavor"], 0.0, 1.0, False, max_ingredients=1),
            _phase("Thickener", ["thickener"], 0.0, 1.0, False, max_ingredients=1),
        ],
    },
    "topical_ointment": {
        "product_type": "topical_ointment", "label": "Topical ointment", "vertical": "pharmaceutical",
        "qs_phase": "Ointment base", "process": "blending", "water_based": False,
        "phases": [
            _phase("Ointment base", ["ointment_base", "additive", "oil"], 70.0, 98.0, True,
                   exclude=[r"eucalyptus", r"cedarwood"]),
            _phase("Active", ["active"], 0.1, 10.0, True, max_ingredients=1),
            _phase("Emulsifier", ["emulsifier"], 0.0, 5.0, False, max_ingredients=1),
            _phase("Preservative", ["preservative"], 0.0, 0.3, False, max_ingredients=1),
        ],
    },
    # Food
    "plant_based_beverage": {
        "product_type": "plant_based_beverage", "label": "Plant-based beverage (UHT)", "vertical": "food",
        "qs_phase": "Water", "process": "emulsification", "water_based": True,
        # Matched only when the blend has oil. Proteins co-emulsify, so the
        # floor is 7 (lecithin alone) rather than the 8 the creams use.
        "hlb_match": {"tolerance": 2.0, "min_hlb": 7.0},
        # Plant-based: no dairy, egg or gelatin; encapsulated omega-3 is
        # usually fish oil.
        "exclude_name_patterns": [r"whey", r"casein", r"\begg\b", r"albumen", r"gelatin", r"omega-3"],
        "phases": [
            _phase("Water", ["water"], 82.0, 95.0, True, max_ingredients=1),
            _phase("Protein", ["protein"], 1.0, 5.0, True, max_ingredients=2),
            _phase("Oil", ["oil"], 0.0, 3.0, False, max_ingredients=1),
            _phase("Emulsifier", ["emulsifier"], 0.05, 0.5, True, max_ingredients=1),
            _phase("Stabilizer", ["thickener"], 0.02, 0.4, True, max_ingredients=2),
            _phase("Sweetener", ["sweetener"], 0.0, 5.0, False, max_ingredients=1),
            _phase("Fortifiers", ["fortifier"], 0.0, 0.5, False, max_ingredients=2),
            _phase("Flavor", ["flavor"], 0.0, 0.3, False, max_ingredients=1),
        ],
    },
    "flavored_water_beverage": {
        "product_type": "flavored_water_beverage", "label": "Flavored water beverage", "vertical": "food",
        "qs_phase": "Water", "process": "blending", "water_based": True, "target_ph": 3.5,
        "phases": [
            _phase("Water", ["water"], 85.0, 98.0, True, max_ingredients=1),
            _phase("Acidulant", ["acidulant", "ph_adjuster"], 0.05, 0.5, True, max_ingredients=2),
            _phase("Preservative", ["preservative"], 0.01, 0.1, True, max_ingredients=1,
                   exclude=[r"nitrite", r"sulfur dioxide"]),
            _phase("Flavor", ["flavor"], 0.02, 0.5, True, max_ingredients=1),
            _phase("Sweetener", ["sweetener"], 0.0, 10.0, False, max_ingredients=1),
            _phase("Color", ["color"], 0.0, 0.2, False, max_ingredients=1),
            _phase("Functional", ["active", "fortifier", "fiber"], 0.0, 3.0, False, max_ingredients=2),
            _phase("Stabilizer", ["thickener"], 0.0, 0.3, False, max_ingredients=1),
        ],
    },
    "bakery_improver": {
        "product_type": "bakery_improver", "label": "Bread improver premix", "vertical": "food",
        "qs_phase": "Carrier", "process": "blending", "water_based": False,
        "phases": [
            _phase("Carrier", ["filler", "fiber"], 40.0, 90.0, True, max_ingredients=1),
            _phase("Enzymes", ["enzyme"], 0.05, 3.0, True, exclude=[r"lysozyme", r"transglutaminase"]),
            _phase("Emulsifier / dough conditioner", ["emulsifier", "dough_conditioner"], 5.0, 30.0, True,
                   max_ingredients=2),
        ],
    },
}
PRODUCT_TEMPLATES.update(_MORE_TEMPLATES)

# What a finished product means for a vertical when no template is given.
DEFAULT_TEMPLATE_BY_VERTICAL = {
    "personal_care": "ow_cream",
    "industrial": "hd_degreaser",
    "fabric_laundry": "laundry_liquid",
    "agricultural": "ag_ec",
    "paint_coatings": "latex_paint_interior",
    "pharmaceutical": "ir_tablet",
    "food": "plant_based_beverage",
}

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
    """Drop ingredients the template excludes by name (e.g. sulfates) or by
    function label (e.g. any 'Silicone ...' function)."""
    drop = pd.Series(False, index=pool.index)
    pats = template.get("exclude_name_patterns") or []
    if pats:
        drop |= pool["Ingredient"].astype(str).str.contains("|".join(pats), case=False, regex=True)
    fpats = template.get("exclude_function_patterns") or []
    if fpats:
        rx = "|".join(fpats)
        for col in ("Primary_Function", "Secondary_Function", "Function"):
            if col in pool.columns:
                drop |= pool[col].fillna("").astype(str).str.contains(rx, case=False, regex=True)
    if not drop.any():
        return pool, []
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
                                         row.get("Secondary_Function", ""), row.get("Vertical"))
        else:
            role_of[ing] = "other"
    def name_ok(p, ing):
        inc, exc = p.get("include_name_patterns"), p.get("exclude_name_patterns")
        if inc and not re.search("|".join(inc), ing, re.I):
            return False
        return not (exc and re.search("|".join(exc), ing, re.I))

    out: Dict[str, Dict[str, float]] = {p["name"]: {} for p in template["phases"]}
    for ing, pct in blend.items():
        by_role = [p for p in template["phases"] if role_of[ing] in p["functions_allowed"]]
        # The phase whose name filters accept it; if none do, still file it by role
        pick = next((p for p in by_role if name_ok(p, ing)), by_role[0] if by_role else None)
        phase = pick["name"] if pick else "Unassigned"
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
