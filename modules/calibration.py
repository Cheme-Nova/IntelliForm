"""
modules/calibration.py
Lab calibration for template-based formulations: design a small set of
formulas to measure, fit property models to those measurements, and predict
with distribution-free intervals.

Why: IntelliForm's built-in viscosity/stability models are trained on
synthetic data and know nothing of a conditioner's fatty-alcohol / cationic gel
network, and there is no combing-force model. Measured properties (viscosity,
wet and dry combing force, ...) can only be predicted honestly from a
calibration round measured in the lab.

  palette = choose_palette(frontier_blends, db, template, phases)   # one ingredient per phase
  # re-run the optimizer on palette_pool(pool, palette); its recommended blend is the reference
  design = design_calibration_set(db, template, reference_blend, n=10)
  # lab makes and measures design.formulas, in order
  model = fit_calibration(design, {"viscosity_cp": [...], "wet_combing_reduction_pct": [...]})
  predict_calibrated(model, candidate_blend, db)   # value + interval, or out_of_domain

Model: ridge-regularised linear model on the varied phase totals (wt%), one per
property, optionally on a log scale. Intervals are jackknife+ (Barber, Candes,
Ramdas & Tibshirani, Ann. Statist. 2021): with n points the nominal level is
1 - alpha, and the worst-case guarantee is 1 - 2*alpha. With n = 10 they are
wide by design.

A candidate gets a prediction only inside the calibrated domain: every
non-water ingredient was in the calibration set, and every varied phase total
lies within the range the design covered. Otherwise the result says why and
gives no numbers.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Dict, List, Optional, Sequence

import numpy as np
import pandas as pd

from modules.product_templates import WATER, phase_breakdown


@dataclass
class CalibrationDesign:
    template: str
    varied: Dict[str, tuple]                 # phase -> (min_pct, max_pct) sampled
    reference: Dict[str, Dict[str, float]]   # phase -> {ingredient: wt%} of the reference blend
    formulas: List[dict]                     # {"id", "blend", "levels"}
    seed: int
    ingredients: List[str] = field(default_factory=list)

    def to_frame(self) -> pd.DataFrame:
        """One row per formula: id, the varied phase totals, then every ingredient's wt%."""
        rows = []
        for f in self.formulas:
            row = {"id": f["id"], **{f"level: {p}": v for p, v in f["levels"].items()}}
            row.update(f["blend"])
            rows.append(row)
        return pd.DataFrame(rows).fillna(0.0)


@dataclass
class CalibrationModel:
    design: CalibrationDesign
    properties: Dict[str, dict]   # prop -> {"log", "coef_full", "loo_coefs", "loo_resid"}
    ridge: float
    phases: List[str]             # varied phases, the model's features
    mu: np.ndarray                # feature means and SDs used to standardise
    sd: np.ndarray


def choose_palette(blends: Sequence[Dict[str, float]], db: pd.DataFrame, template: dict,
                   phases: Sequence[str]) -> Dict[str, str]:
    """The pre-registered palette rule: for each phase, the ingredient used in the
    most `blends` (ties: alphabetical). Phases no blend uses are left out."""
    counts: Dict[str, Dict[str, int]] = {p: {} for p in phases}
    for blend in blends:
        for phase, ings in phase_breakdown(blend, db, template).items():
            if phase in counts:
                for ing in ings:
                    counts[phase][ing] = counts[phase].get(ing, 0) + 1
    return {p: sorted(c.items(), key=lambda kv: (-kv[1], kv[0]))[0][0] for p, c in counts.items() if c}


def palette_pool(pool: pd.DataFrame, palette: Dict[str, str]) -> pd.DataFrame:
    """Restrict an ingredient pool to the palette, so candidates use only calibrated ingredients."""
    missing = sorted(set(palette.values()) - set(pool["Ingredient"]))
    if missing:
        raise ValueError(f"Palette ingredients not in the pool: {', '.join(missing)}")
    return pool[pool["Ingredient"].isin(set(palette.values()))]


def _phase_levels(blend: Dict[str, float], db: pd.DataFrame, template: dict, phases: Sequence[str]) -> Dict[str, float]:
    breakdown = phase_breakdown(blend, db, template)
    return {p: round(sum(breakdown.get(p, {}).values()), 4) for p in phases}


def design_calibration_set(db: pd.DataFrame, template: dict, reference_blend: Dict[str, float],
                           varied_phases: Optional[Sequence[str]] = None, n: int = 10, seed: int = 0,
                           n_candidates: int = 5000) -> CalibrationDesign:
    """Space-filling (greedy maximin) design over the template's ranges for `varied_phases`.

    Each phase keeps the reference blend's ingredients and their ratio; only its
    total changes. Phases not varied keep the reference totals; water is q.s. and
    every formula stays inside the water phase's range.
    """
    phases = {p["name"]: p for p in template["phases"]}
    ref = phase_breakdown(reference_blend, db, template)
    if ref.get("Unassigned"):
        raise ValueError(f"Reference blend has ingredients no phase accepts: {sorted(ref['Unassigned'])}")
    water_phase = template.get("qs_phase", "Water")
    if varied_phases is None:
        varied_phases = [n_ for n_, p in phases.items()
                         if n_ != water_phase and p["max_pct"] > p["min_pct"] and ref.get(n_)
                         and n_ not in ("Preservative", "pH adjuster")]
    for p in varied_phases:
        if not ref.get(p):
            raise ValueError(f"Reference blend has no ingredient in varied phase {p!r}")
    bounds = {p: (float(phases[p]["min_pct"]), float(phases[p]["max_pct"])) for p in varied_phases}
    fixed_total = sum(sum(v.values()) for k, v in ref.items() if k not in varied_phases and k != water_phase)
    w_lo, w_hi = float(phases[water_phase]["min_pct"]), float(phases[water_phase]["max_pct"])

    rng = np.random.default_rng(seed)
    lo = np.array([b[0] for b in bounds.values()])
    hi = np.array([b[1] for b in bounds.values()])
    cand = lo + rng.random((n_candidates, len(bounds))) * (hi - lo)
    # The range corners, so the design reaches each factor's limits: optimised
    # candidates often sit exactly on a template bound.
    corners = np.array(np.meshgrid(*[[a, b] for a, b in zip(lo, hi)])).reshape(len(bounds), -1).T
    cand = np.vstack([corners, cand])
    water = 100.0 - fixed_total - cand.sum(axis=1)
    cand = cand[(water >= w_lo) & (water <= w_hi)]
    if len(cand) < n:
        raise ValueError("Too few feasible points inside the water range; widen the ranges or lower n")
    unit = (cand - lo) / np.where(hi > lo, hi - lo, 1.0)
    # Greedy maximin: start nearest the centre, then add the point farthest from those chosen.
    chosen = [int(np.argmin(((unit - 0.5) ** 2).sum(axis=1)))]
    dmin = ((unit - unit[chosen[0]]) ** 2).sum(axis=1)
    for _ in range(n - 1):
        nxt = int(np.argmax(dmin))
        chosen.append(nxt)
        dmin = np.minimum(dmin, ((unit - unit[nxt]) ** 2).sum(axis=1))

    formulas, ingredients = [], set()
    for i, idx in enumerate(chosen, start=1):
        levels = dict(zip(bounds, (round(float(x), 2) for x in cand[idx])))
        blend: Dict[str, float] = {}
        for phase, ings in ref.items():
            if phase == water_phase or phase == "Unassigned":
                continue
            total = sum(ings.values())
            target = levels.get(phase, total)
            for ing, pct in ings.items():
                blend[ing] = round(blend.get(ing, 0.0) + pct / total * target, 3)
        blend = {WATER: round(100.0 - sum(blend.values()), 3), **blend}
        ingredients.update(k for k in blend if k != WATER)
        formulas.append({"id": f"CAL-{i:02d}", "blend": blend, "levels": levels})
    return CalibrationDesign(template=template.get("product_type", ""), varied=bounds, reference=ref,
                             formulas=formulas, seed=seed, ingredients=sorted(ingredients))


def _ridge_fit(X: np.ndarray, y: np.ndarray, ridge: float) -> np.ndarray:
    A = np.column_stack([np.ones(len(X)), X])
    pen = ridge * np.eye(A.shape[1])
    pen[0, 0] = 0.0                       # don't shrink the intercept
    return np.linalg.solve(A.T @ A + pen, A.T @ y)


def _ridge_predict(coef: np.ndarray, X: np.ndarray) -> np.ndarray:
    return coef[0] + X @ coef[1:]


def fit_calibration(design: CalibrationDesign, measurements: Dict[str, Sequence[float]],
                    log_properties: Sequence[str] = ("viscosity_cp",), ridge: float = 1e-2) -> CalibrationModel:
    """Fit one model per measured property. `measurements[prop]` lists one value
    per design formula, in design order (the mean of a formula's batches)."""
    phases = list(design.varied)
    X = np.array([[f["levels"][p] for p in phases] for f in design.formulas], dtype=float)
    mu, sd = X.mean(axis=0), X.std(axis=0)
    sd[sd == 0] = 1.0
    Z = (X - mu) / sd
    n = len(Z)
    if n < len(phases) + 3:
        raise ValueError(f"{n} formulas is too few to fit {len(phases)} factors with intervals")
    props = {}
    for prop, values in measurements.items():
        y = np.asarray(values, dtype=float)
        if y.shape != (n,):
            raise ValueError(f"{prop}: expected {n} values, one per design formula, got {y.shape[0]}")
        log = prop in log_properties
        if log and (y <= 0).any():
            raise ValueError(f"{prop}: log scale needs positive values")
        yt = np.log(y) if log else y
        loo_coefs, loo_resid = [], []
        for i in range(n):
            keep = np.arange(n) != i
            c = _ridge_fit(Z[keep], yt[keep], ridge)
            loo_coefs.append(c)
            loo_resid.append(abs(yt[i] - _ridge_predict(c, Z[i:i + 1])[0]))
        props[prop] = {"log": log, "coef_full": _ridge_fit(Z, yt, ridge),
                       "loo_coefs": np.array(loo_coefs), "loo_resid": np.array(loo_resid)}
    return CalibrationModel(design=design, properties=props, ridge=ridge, phases=phases, mu=mu, sd=sd)


def _jackknife_plus(model: CalibrationModel, prop: str, z: np.ndarray, level: float):
    p = model.properties[prop]
    loo_pred = p["loo_coefs"][:, 0] + p["loo_coefs"][:, 1:] @ z
    n = len(loo_pred)
    alpha = 1.0 - level
    k_lo = int(np.floor(alpha * (n + 1)))
    k_hi = int(np.ceil((1 - alpha) * (n + 1)))
    low_vals = np.sort(loo_pred - p["loo_resid"])
    high_vals = np.sort(loo_pred + p["loo_resid"])
    low = low_vals[k_lo - 1] if k_lo >= 1 else -np.inf
    high = high_vals[k_hi - 1] if k_hi <= n else np.inf
    point = float(_ridge_predict(p["coef_full"], z[None, :])[0])
    if p["log"]:
        return float(np.exp(point)), float(np.exp(low)), float(np.exp(high))
    return point, float(low), float(high)


def predict_calibrated(model: CalibrationModel, blend: Dict[str, float], db: pd.DataFrame,
                       template: dict, level: float = 0.8) -> dict:
    """Predict every calibrated property for `blend`, or say why it is out of domain.

    An infinite bound means n is too small for that level (jackknife+ needs
    n >= 1/alpha - 1 points per side); report it, don't clip it.
    """
    reasons = []
    unknown = sorted(k for k in blend if k != WATER and k not in model.design.ingredients)
    if unknown:
        reasons.append(f"ingredients not in the calibration set: {', '.join(unknown)}")
    levels = _phase_levels(blend, db, template, model.phases)
    covered = {p: (min(f["levels"][p] for f in model.design.formulas),
                   max(f["levels"][p] for f in model.design.formulas)) for p in model.phases}
    for p, v in levels.items():
        lo, hi = covered[p]
        if not (lo - 1e-6 <= v <= hi + 1e-6):
            reasons.append(f"{p} at {v:.2f}% is outside the calibrated {lo:.2f}-{hi:.2f}%")
    if reasons:
        return {"in_domain": False, "reasons": reasons, "levels": levels, "predictions": {}, "notes": []}
    # Phases held fixed in the design are not model factors: flag a candidate that
    # strays far from the calibrated level, but still predict.
    notes = []
    water_phase = template.get("qs_phase", "Water")
    breakdown = phase_breakdown(blend, db, template)
    for phase, ings in model.design.reference.items():
        if phase in model.phases or phase in (water_phase, "Unassigned"):
            continue
        ref_total, cand_total = sum(ings.values()), sum(breakdown.get(phase, {}).values())
        if abs(cand_total - ref_total) > 0.25 * max(ref_total, 0.1):
            notes.append(f"{phase} at {cand_total:.2f}% vs {ref_total:.2f}% in calibration (not a model factor)")
    z = (np.array([levels[p] for p in model.phases]) - model.mu) / model.sd
    preds = {}
    for prop in model.properties:
        value, low, high = _jackknife_plus(model, prop, z, level)
        preds[prop] = {"value": round(value, 3), "low": round(low, 3), "high": round(high, 3), "level": level}
    return {"in_domain": True, "reasons": [], "levels": levels, "predictions": preds, "notes": notes}


# ── Study arm: palette, calibration design and shortlist in one reproducible run ──

def shortlist(solutions: Sequence, recommended, k: int = 5) -> list:
    """The pre-registered shortlist rule: the recommended solution, then greedily the
    frontier solution farthest (in cost / bio-based / performance, each scaled 0-1
    over the frontier) from those already chosen."""
    sols = list(solutions)
    if len(sols) <= k:
        return sols
    F = np.array([[s.cost_per_kg, s.bio_pct, s.perf_score] for s in sols], dtype=float)
    span = F.max(axis=0) - F.min(axis=0)
    U = (F - F.min(axis=0)) / np.where(span > 0, span, 1.0)
    start = next((i for i, s in enumerate(sols) if s.blend == recommended.blend), 0)
    chosen = [start]
    dmin = ((U - U[start]) ** 2).sum(axis=1)
    while len(chosen) < k:
        nxt = int(np.argmax(dmin))
        chosen.append(nxt)
        dmin = np.minimum(dmin, ((U - U[nxt]) ** 2).sum(axis=1))
    return [sols[i] for i in chosen]


def _provenance(db_path: str) -> dict:
    import hashlib, platform, subprocess, sys
    import scipy, pymoo
    try:
        commit = subprocess.run(["git", "rev-parse", "--short", "HEAD"], capture_output=True,
                                text=True, check=True).stdout.strip()
    except Exception:
        commit = None
    with open(db_path, "rb") as fh:
        db_sha = hashlib.sha256(fh.read()).hexdigest()
    return {"platform": f"{platform.system()} {platform.machine()}", "python": sys.version.split()[0],
            "numpy": np.__version__, "scipy": scipy.__version__, "pandas": pd.__version__,
            "pymoo": getattr(pymoo, "__version__", None), "git_commit": commit,
            "ingredients_db_sha256": db_sha}


def _solution_dict(s) -> dict:
    return {"blend": s.blend, "cost_per_kg": s.cost_per_kg, "bio_pct": s.bio_pct, "perf_score": s.perf_score}


def prepare_study_arm(db_path: str = "data/ingredients_db.csv", template_name: str = "rinse_off_conditioner",
                      vertical: str = "personal_care", varied_phases: Sequence[str] = (
                          "Cationic surfactant", "Fatty alcohol", "Conditioning oils / esters",
                          "Conditioning additives"),
                      palette_phases: Sequence[str] = (
                          "Cationic surfactant", "Fatty alcohol", "Conditioning oils / esters",
                          "Conditioning additives", "Preservative", "pH adjuster"),
                      n_calibration: int = 10, k: int = 5, seed: int = 0) -> dict:
    """Everything the IntelliForm arm freezes before the calibration round:
    full frontier -> palette -> palette frontier -> calibration design + shortlist.
    The result carries its environment and a SHA-256 of its own canonical JSON."""
    import hashlib, json
    from modules.pareto_optimizer import run_pareto_optimization
    from modules.product_templates import get_template
    from modules.verticals import filter_db_by_vertical

    db = pd.read_csv(db_path)
    template = get_template(template_name)
    pool = filter_db_by_vertical(db, vertical)
    full = run_pareto_optimization(pool, 999.0, 0.0, 0.0, vertical=vertical, product_template=template_name)
    if not full.success:
        raise RuntimeError(f"Full search failed: {full.error_msg}")
    palette = choose_palette([s.blend for s in full.frontier], db, template, palette_phases)
    restricted = run_pareto_optimization(palette_pool(pool, palette), 999.0, 0.0, 0.0, vertical=vertical,
                                         product_template=template_name)
    if not restricted.success:
        raise RuntimeError(f"Palette search failed: {restricted.error_msg}")
    design = design_calibration_set(db, template, restricted.recommended.blend,
                                    varied_phases=list(varied_phases), n=n_calibration, seed=seed)
    picks = shortlist(restricted.frontier, restricted.recommended, k=k)
    out = {
        "template": template_name, "vertical": vertical, "seed": seed,
        "rules": {"palette": "most-used ingredient per phase on the full frontier (ties alphabetical)",
                  "shortlist": "recommended, then greedy maximin in scaled cost/bio/performance",
                  "calibration": f"greedy maximin over {list(varied_phases)} incl. range corners; "
                                 "other phases fixed at the palette recommendation"},
        "provenance": _provenance(db_path),
        "full_frontier_size": len(full.frontier),
        "palette": palette,
        "palette_frontier_size": len(restricted.frontier),
        "calibration_design": [{"id": f["id"], "levels": f["levels"], "blend": f["blend"]}
                               for f in design.formulas],
        "shortlist": [{"id": f"IF-{i:02d}", **_solution_dict(s)} for i, s in enumerate(picks, start=1)],
    }
    canonical = json.dumps(out, sort_keys=True, separators=(",", ":"), default=float)
    out["sha256"] = hashlib.sha256(canonical.encode()).hexdigest()
    return out


if __name__ == "__main__":
    import argparse, json, os
    ap = argparse.ArgumentParser(description="Prepare the conditioner study's IntelliForm arm.")
    ap.add_argument("--out", default=".", help="folder for study_arm.json and calibration_design.csv")
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()
    arm = prepare_study_arm(seed=args.seed)
    os.makedirs(args.out, exist_ok=True)
    with open(os.path.join(args.out, "study_arm.json"), "w") as fh:
        json.dump(arm, fh, indent=2, default=float)
    rows = [{"id": f["id"], **{f"level: {p}": v for p, v in f["levels"].items()}, **f["blend"]}
            for f in arm["calibration_design"]]
    pd.DataFrame(rows).fillna(0.0).to_csv(os.path.join(args.out, "calibration_design.csv"), index=False)
    print(f"palette: {arm['palette']}")
    print(f"sha256: {arm['sha256']}")
