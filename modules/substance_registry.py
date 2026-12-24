"""
modules/substance_registry.py
Name normalisation and chemical-family grouping for catalog ingredients.

The catalog lists one chemical under several names: "Sodium Laureth Sulfate
(fabric)", "Sodium Lauryl Ether Sulfate (laundry)" and "... (industrial)"
are grades of one substance. Treated as separate ingredients they let an
optimizer stack three grades of SLES past any per-ingredient cap. This module
gives each name

  * a substance key: the name without grade / vertical tags and marketing
    prefixes, with abbreviations and synonyms expanded. EO number and chain
    range stay in the key (APG C8-10 and C12-16 are different surfactants).
    Names that share a key are grades of one substance (at most one per blend).
  * a chemical family (alkyl ether sulfates, alkyl polyglucosides, betaines,
    ...), so a family can be capped as a whole.

Substance identity here is name based. A registry keyed on UNII / CAS / EC
(FDA GSRS, EU CosIng) should replace substance_key once one is available;
callers only depend on the two functions below.
"""
from __future__ import annotations

import re
from typing import Dict, List, Optional, Sequence

# Parenthetical tags that name a grade, vertical or origin, not a chemical.
_GRADE_WORDS = (r"food|cosmetic|fabric|laundry|bio|natural|tech|technical|usp|ep|nf|fcc|"
                r"grade|industrial|agri|agricultural|pharma|paint|coating")
_GRADE_PAREN = re.compile(r"\(\s*(?:" + _GRADE_WORDS + r")\b[^)]*\)", re.I)
_MARKETING_PREFIX = re.compile(
    r"^(?:antifungal|anti-?dandruff|conditioning|cleansing|thickening|preservative)\s+(?:active\s+)?", re.I)

_ABBREVIATIONS = {
    "sles": "sodium laureth sulfate",
    "sls": "sodium lauryl sulfate",
    "apg": "alkyl polyglucoside",
    "capb": "cocamidopropyl betaine",
    "zpt": "zinc pyrithione",
}
_SYNONYMS = {
    "sodium lauryl ether sulfate": "sodium laureth sulfate",
    "alkyl polyglycoside": "alkyl polyglucoside",
    "alkyl polyglucose": "alkyl polyglucoside",
}


def substance_key(name: str) -> str:
    """Canonical substance name for a catalog ingredient name."""
    s = _GRADE_PAREN.sub(" ", str(name))
    s = _MARKETING_PREFIX.sub("", s.strip())
    s = re.sub(r"[()]", " ", s)
    s = re.sub(r"\s+", " ", s).strip().lower()
    s = " ".join(_ABBREVIATIONS.get(w, w) for w in s.split(" "))
    for syn, canon in _SYNONYMS.items():
        if s == syn or s.startswith(syn + " "):
            s = canon + s[len(syn):]
    return s


# Surfactant families, tested in order (alkyl ether sulfate before alkyl sulfate).
_FAMILIES = [
    ("alkyl ether sulfate", r"laureth sulfate|lauryl ether sulfate|pareth sulfate|\bsles\b|ether sulfate"),
    ("alkyl sulfate", r"lauryl sulfate|coco-sulfate|cetearyl sulfate|\bsls\b"),
    ("alkyl polyglucoside", r"glucoside|polyglucoside|polyglycoside|polyglucose|\bapg\b"),
    ("olefin / alkyl sulfonate", r"olefin sulfonate|alkylbenzene sulfonate|alkane sulfonate"),
    ("betaine / sultaine", r"betaine|sultaine"),
    ("alcohol ethoxylate", r"alcohol ethoxylate|pareth-\d|laureth-\d|ceteareth-\d|steareth-\d"),
    ("quaternary ammonium", r"trimonium|quaternium|benzalkonium|esterquat"),
]
_FAMILY_RX = [(fam, re.compile(rx, re.I)) for fam, rx in _FAMILIES]


def chemical_family(name: str) -> Optional[str]:
    """Surfactant family of an ingredient, or None if it belongs to none tracked."""
    for fam, rx in _FAMILY_RX:
        if rx.search(str(name)):
            return fam
    return None


def grade_groups(names: Sequence[str]) -> Dict[str, List[int]]:
    """{substance key: indices} for every substance listed under 2+ names."""
    groups: Dict[str, List[int]] = {}
    for i, nm in enumerate(names):
        groups.setdefault(substance_key(nm), []).append(i)
    return {k: v for k, v in groups.items() if len(v) > 1}


def family_groups(names: Sequence[str]) -> Dict[str, List[int]]:
    """{family: indices} for every tracked family present in names."""
    groups: Dict[str, List[int]] = {}
    for i, nm in enumerate(names):
        fam = chemical_family(nm)
        if fam:
            groups.setdefault(fam, []).append(i)
    return groups
