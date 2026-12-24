"""
modules/surfactant_synergy.py
Pairwise surfactant synergy for the exact Pareto optimizer.

A mass-weighted performance average cannot exceed its best ingredient, so it
cannot represent synergy. Regular-solution theory for mixed micelles
(Rubingh 1979; Holland & Rubingh 1983) describes a binary surfactant mixture
by one interaction parameter beta: beta < 0 means the components attract in
the micelle, and the mixed CMC falls below the ideal-mixing value. For two
surfactants of similar CMC at a 1:1 ratio the micellar mole fractions are
1/2, both activity coefficients are exp(beta / 4), and the mixed CMC is
exp(beta / 4) times the ideal one. The CMC reduction is largest near 1:1 and
falls away towards either pure component.

This module turns that into a performance credit the MILP can handle exactly.
Surfactants are grouped by ionic class, X_A being the blend's total fraction
of class A, and for each synergistic class pair

    bonus_AB = s_AB * min(X_A, X_B),   s_AB = 2 * MAX_BONUS * (1 - exp(beta_AB / 4))

with the total capped at MAX_BONUS. A 50/50 anionic/amphoteric system earns
MAX_BONUS * (1 - exp(beta / 4)) points, i.e. MAX_BONUS times the fractional
CMC reduction; a system dominated by one class earns little. Working on class
totals, not ingredient pairs, keeps a blend from collecting credit by spreading
mass over many grades. min() and the cap are concave, so maximising them is an
LP and the solver stays exact. The credit is a surrogate for the RST curve,
not the curve itself, and it describes the surfactant system's internal ratio,
so it is applied to functional surfactant systems only.

beta values by ionic-class pair are typical magnitudes from the surfactant
literature (e.g. Rosen & Kunjappu, Surfactants and Interfacial Phenomena,
4th ed., 2012, ch. 11): strong attraction for anionic/amphoteric, moderate
for anionic/nonionic, weak for nonionic/amphoteric, about zero within a
class. Anionic/cationic pairs attract most strongly but precipitate, which
the interaction safety gate handles; they get no credit here. Pass measured
values (one CMC titration series per pair) as `class_beta` when available.
"""
from __future__ import annotations

import math
import re
from typing import Dict, List, Optional, Sequence, Tuple

MAX_BONUS = 10.0   # performance points for an ideal 50/50 binary at beta -> -inf

CLASS_BETA: Dict[frozenset, float] = {
    frozenset({"anionic", "amphoteric"}): -5.0,
    frozenset({"anionic", "nonionic"}): -3.0,
    frozenset({"nonionic", "amphoteric"}): -1.5,
}

_SURFACTANT_FUNCTION = re.compile(r"surfact|cleans|deterg|wetting|foam|emulsif", re.I)
_CLASS_PATTERNS: List[Tuple[str, re.Pattern]] = [
    ("cationic", re.compile(r"trimonium|quaternium|benzalkonium|esterquat|cetylpyridinium", re.I)),
    ("amphoteric", re.compile(r"betaine|sultaine|amphoacetate|amphopropionate", re.I)),
    ("anionic", re.compile(r"sulfate|sulphate|sulfonate|sulphonate|sulfoacetate|sulfosuccinate|"
                           r"sarcosinate|isethionate|glutamate|taurate|lactylate|carboxylate", re.I)),
    ("nonionic", re.compile(r"glucoside|polyglucos|polyglycos|ethoxylate|eth-\d|polysorbate|"
                            r"amine oxide|lauramine oxide|polyglyceryl", re.I)),
]


def ionic_class(name: str, function: Optional[str] = None) -> Optional[str]:
    """anionic / cationic / nonionic / amphoteric for a surfactant, else None.

    function: the ingredient's Function / Primary_Function. When given, only
    ingredients whose function reads as a surfactant are classified, so
    sodium sulfate (a filler) is not mistaken for an anionic surfactant.
    """
    if function is not None and not _SURFACTANT_FUNCTION.search(str(function)):
        return None
    for cls, rx in _CLASS_PATTERNS:
        if rx.search(str(name)):
            return cls
    return None


def pair_coefficient(beta: float) -> float:
    """s_AB for bonus = s_AB * min(X_A, X_B); 0 unless beta < 0."""
    return 2.0 * MAX_BONUS * (1.0 - math.exp(beta / 4.0)) if beta < 0 else 0.0


def synergy_terms(names: Sequence[str], functions: Optional[Sequence[str]] = None,
                  class_beta: Optional[Dict[frozenset, float]] = None
                  ) -> List[Tuple[str, str, List[int], List[int], float, float]]:
    """[(class_a, class_b, members_a, members_b, s_ab, beta_ab)] for each synergistic
    ionic-class pair present among names."""
    funcs = list(functions) if functions is not None else [None] * len(names)
    members: Dict[str, List[int]] = {}
    for i, (nm, fn) in enumerate(zip(names, funcs)):
        cls = ionic_class(nm, fn)
        if cls:
            members.setdefault(cls, []).append(i)
    betas = dict(CLASS_BETA, **(class_beta or {}))
    out = []
    for pair, beta in sorted(betas.items(), key=lambda kv: sorted(kv[0])):
        a, b = sorted(pair)
        s = pair_coefficient(beta)
        if s > 0 and a in members and b in members:
            out.append((a, b, members[a], members[b], s, beta))
    return out


def synergy_bonus(fractions: Sequence[float], terms) -> float:
    """Performance credit of a blend (mass fractions summing to 1) for given terms."""
    total = sum(s * min(sum(fractions[i] for i in ma), sum(fractions[i] for i in mb))
                for _a, _b, ma, mb, s, _beta in terms)
    return min(MAX_BONUS, total)


def mixed_cmc_ratio(beta: float, alpha: float = 0.5, cmc_ratio: float = 1.0) -> float:
    """C_mix / C_ideal for a binary surfactant mixture (regular-solution theory).

    alpha: solution mole fraction of surfactant 1; cmc_ratio: C1 / C2.
    Micellar mole fraction X1 is where both components give the same mixed CMC:
        X1 f1 C1 / alpha = (1 - X1) f2 C2 / (1 - alpha),
        f1 = exp(beta (1 - X1)^2),  f2 = exp(beta X1^2).
    Used as a reference check on the MILP credit, not inside the solver.
    """
    if not 0 < alpha < 1:
        return 1.0
    c1, c2 = float(cmc_ratio), 1.0

    def h(x1):
        return (x1 * math.exp(beta * (1 - x1) ** 2) * c1 / alpha
                - (1 - x1) * math.exp(beta * x1 ** 2) * c2 / (1 - alpha))

    lo, hi = 1e-12, 1 - 1e-12          # h(lo) < 0 < h(hi)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if h(mid) < 0:
            lo = mid
        else:
            hi = mid
    x1 = 0.5 * (lo + hi)
    c_mix = x1 * math.exp(beta * (1 - x1) ** 2) * c1 / alpha
    c_ideal = 1.0 / (alpha / c1 + (1 - alpha) / c2)
    return c_mix / c_ideal
