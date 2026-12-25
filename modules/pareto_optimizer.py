"""
modules/pareto_optimizer.py
Multi-objective Pareto optimization for IntelliForm v0.8.

Replaces the single-objective PuLP min-cost approach with NSGA-III,
producing a Pareto frontier of non-dominated blends across three axes:

  Objective 1: Minimize cost (USD/kg)
  Objective 2: Maximize bio-based % (negated for minimization)
  Objective 3: Maximize performance score (negated for minimization)

Falls back gracefully to the existing PuLP optimizer if pymoo is not
installed (so the app never breaks in constrained environments).

Usage:
    from modules.pareto_optimizer import run_pareto_optimization, ParetoResult
    pareto = run_pareto_optimization(db, max_cost=5.0, min_bio=90, min_perf=80)
    # pareto.frontier is a list of OptResult-compatible dicts
    # pareto.recommended is the single best balanced blend
"""
from dataclasses import dataclass, field
from typing import List, Dict, Optional, Tuple
import numpy as np
import pandas as pd

from modules.optimizer import run_optimization, OptResult


# ── Result schema ─────────────────────────────────────────────────────────────

@dataclass
class ParetoSolution:
    """One non-dominated solution on the Pareto frontier."""
    blend: Dict[str, float]       # {ingredient: weight%}
    cost_per_kg: float
    bio_pct: float
    perf_score: float
    eco_score: Optional[float]    # filled by EcoMetrics if available
    solution_id: int              # index on frontier, 0 = most balanced
    # Finished-product scoring (see modules.product_templates); None in
    # functional-system mode and for verticals with no product template.
    function_coverage: Optional[Dict[str, dict]] = None
    phase_breakdown: Optional[Dict[str, Dict[str, float]]] = None
    # Ingredient interaction screen (modules.interaction_checker); set on every
    # solution returned by run_pareto_optimization.
    safety: Optional[dict] = None
    # Performance points from surfactant synergy (modules.surfactant_synergy),
    # already included in perf_score; None when synergy is not modelled.
    synergy_bonus: Optional[float] = None


@dataclass
class ParetoResult:
    """Full result from multi-objective optimization."""
    success: bool
    frontier: List[ParetoSolution]     # all Pareto-optimal blends
    recommended: Optional[ParetoSolution]  # best trade-off (TOPSIS selection)
    n_solutions: int
    backend: str                       # "exact_milp" | "nsga3" | "nsga3_template" | "weighted_sum"
    error_msg: Optional[str] = None
    notes: List[str] = field(default_factory=list)   # constraints applied, pool info
    pool_size: Optional[int] = None
    product_template: Optional[str] = None   # template the blends were built or scored against
    # How the frontier was computed: solver, versions, seed, limits (reproducibility).
    provenance: Optional[dict] = None


# ── NSGA-III backend (pymoo) ──────────────────────────────────────────────────

def _run_nsga3(
    db: pd.DataFrame,
    max_cost: float,
    min_bio: float,
    min_perf: float,
    n_gen: int = 200,
    pop_size: int = 100,
    group_bounds: Optional[List[Tuple[str, np.ndarray, float]]] = None,
    ingredient_caps: Optional[np.ndarray] = None,
) -> Optional[ParetoResult]:
    """
    Run NSGA-III multi-objective optimization via pymoo.
    Returns None if pymoo is not installed.

    group_bounds:    [(label, 0/1 mask over ingredients, max fraction)] —
                     e.g. vertical function upper bounds (Food Preservative ≤ 0.3%).
    ingredient_caps: per-ingredient max fraction (np.inf = uncapped), e.g.
                     regulatory limits such as sodium nitrite ≤ 200 ppm.
    """
    group_bounds = group_bounds or []
    try:
        from pymoo.algorithms.moo.nsga3 import NSGA3
        from pymoo.core.problem import Problem
        from pymoo.core.sampling import Sampling
        from pymoo.optimize import minimize
        from pymoo.util.ref_dirs import get_reference_directions
        from pymoo.termination import get_termination
    except ImportError:
        return None

    names = db["Ingredient"].tolist()
    n = len(names)
    idx = db.set_index("Ingredient")

    costs  = np.array([idx.loc[nm, "Cost_USD_kg"]       for nm in names])
    bios   = np.array([idx.loc[nm, "Bio_based_pct"]      for nm in names])
    perfs  = np.array([idx.loc[nm, "Performance_Score"]  for nm in names])

    capped_idx = (np.where(np.isfinite(ingredient_caps))[0]
                  if ingredient_caps is not None else np.array([], dtype=int))
    n_extra = len(group_bounds) + len(capped_idx)

    class FormulationProblem(Problem):
        def __init__(self):
            super().__init__(
                n_var=n,
                n_obj=3,
                n_ieq_constr=3 + n_extra,
                xl=np.zeros(n),
                xu=np.ones(n),
            )

        def _evaluate(self, X, out, *args, **kwargs):
            # Normalize rows to sum = 1
            row_sums = X.sum(axis=1, keepdims=True)
            X_norm = X / (row_sums + 1e-12)

            # Objectives: minimize cost, maximize bio (negate), maximize perf (negate)
            f1 = X_norm @ costs          # minimize cost
            f2 = -(X_norm @ bios)        # maximize bio
            f3 = -(X_norm @ perfs)       # maximize perf

            # Constraints (≤ 0 means feasible) — small tolerance for numerical stability
            TOLS = 0.5   # allow 0.5% slack on bio/perf constraints
            g1 = (X_norm @ costs) - max_cost
            g2 = (min_bio  - TOLS) - (X_norm @ bios)
            g3 = (min_perf - TOLS) - (X_norm @ perfs)

            G = [g1, g2, g3]
            for _label, mask, ub in group_bounds:
                G.append(X_norm @ mask - ub)
            for j in capped_idx:
                G.append(X_norm[:, j] - ingredient_caps[j])

            out["F"] = np.column_stack([f1, f2, f3])
            out["G"] = np.column_stack(G)

    class SparseSampling(Sampling):
        """Seed the population with sparse blends (a handful of active
        ingredients) instead of uniform-random vectors. With large ingredient
        pools (n > ~150), uniform random vectors normalize to ~1/n weight on
        every ingredient, putting the whole initial population's cost near
        the pool-wide mean cost — far outside tight cost constraints and
        leaving NSGA-III with no feasible individuals to evolve from. Sparse
        seeding (3-12 active ingredients per individual) starts the search
        much closer to realistic, manufacturable, constraint-satisfying
        blends."""
        def _do(self, problem, n_samples, **kwargs):
            rng = np.random.default_rng(42)   # reproducible initial population
            X = np.zeros((n_samples, problem.n_var))
            lo = min(3, problem.n_var)
            for i in range(n_samples):
                k = int(rng.integers(lo, min(12, problem.n_var) + 1))
                active = rng.choice(problem.n_var, size=k, replace=False)
                X[i, active] = rng.random(k)
            return X

    ref_dirs = get_reference_directions("das-dennis", 3, n_partitions=6)
    algorithm = NSGA3(pop_size=max(len(ref_dirs), pop_size), ref_dirs=ref_dirs, sampling=SparseSampling())
    termination = get_termination("n_gen", n_gen)

    res = minimize(
        FormulationProblem(),
        algorithm,
        termination,
        seed=42,
        verbose=False,
    )

    if res.X is None or len(res.X) == 0:
        return ParetoResult(
            success=False, frontier=[], recommended=None,
            n_solutions=0, backend="nsga3",
            error_msg="NSGA-III found no feasible solutions — try relaxing constraints."
        )

    # Decode solutions
    solutions = []
    for i, x in enumerate(res.X):
        x_norm = x / (x.sum() + 1e-12)

        # Keep the dominant ingredients (>0.5%, capped to the top 10 by weight) so
        # blends stay manufacturable regardless of pool size. With large ingredient
        # pools (n > ~100) NSGA-III can spread mass across dozens of components that
        # individually clear 0.5%, so the cap prevents 50+ ingredient "blends". Fall
        # back to the top 8 contributors if the threshold removes everything, then
        # renormalize so the reported blend sums to 100% and cost/bio/perf stay
        # consistent with it.
        sorted_idx = np.argsort(x_norm)[::-1]
        kept = [j for j in sorted_idx if x_norm[j] > 0.005][:10]
        if not kept:
            kept = list(sorted_idx[:8])

        kept_sum = float(x_norm[kept].sum())
        blend = {
            names[j]: round(float(x_norm[j]) / kept_sum * 100, 1)
            for j in kept
        }
        renorm = x_norm[kept] / kept_sum
        # Renormalizing the kept ingredients can push a capped ingredient or a
        # bounded function group over its limit — drop such solutions.
        full = np.zeros(n); full[kept] = renorm
        if any(float(full @ mask) > ub + 0.02 for _l, mask, ub in group_bounds):
            continue
        if any(full[j] > ingredient_caps[j] * 1.5 + 0.001 for j in capped_idx):
            continue
        c = float(renorm @ costs[kept])
        b = float(renorm @ bios[kept])
        p = float(renorm @ perfs[kept])
        solutions.append(ParetoSolution(
            blend=blend,
            cost_per_kg=round(c, 2),
            bio_pct=round(b, 1),
            perf_score=round(p, 1),
            eco_score=None,
            solution_id=len(solutions),
        ))

    if not solutions:
        return ParetoResult(
            success=False, frontier=[], recommended=None,
            n_solutions=0, backend="nsga3",
            error_msg="NSGA-III found no solutions within the function/regulatory limits — try relaxing constraints."
        )

    recommended = _topsis_select(solutions)

    return ParetoResult(
        success=True,
        frontier=solutions,
        recommended=recommended,
        n_solutions=len(solutions),
        backend="nsga3",
    )


# ── Exact multi-objective MILP backend (HiGHS via scipy) ─────────────────────

EXACT_MIN_DOSE = 0.005        # an ingredient in the blend is at least 0.5% (no slivers)
EXACT_MAX_INGREDIENTS = 10    # same manufacturability limit the NSGA-III decoder applies
EXACT_GRID = 7                # epsilon levels per constrained objective (bio, perf)
_EXACT_RHO = 1e-3             # augmentation weight (AUGMECON): no weakly dominated points
_EXACT_TIME_LIMIT_S = 5.0     # per MILP solve


def _run_exact(
    db: pd.DataFrame,
    max_cost: float,
    min_bio: float,
    min_perf: float,
    group_bounds: Optional[List[Tuple[str, np.ndarray, float]]] = None,
    ingredient_caps: Optional[np.ndarray] = None,
    grade_groups: Optional[List[List[int]]] = None,
    family_bounds: Optional[List[Tuple[str, np.ndarray, float]]] = None,
    min_dose: float = EXACT_MIN_DOSE,
    max_ingredients: int = EXACT_MAX_INGREDIENTS,
    n_grid: int = EXACT_GRID,
    synergy_terms: Optional[list] = None,
) -> Optional[ParetoResult]:
    """Exact Pareto frontier by the augmented epsilon-constraint method.

    Cost, bio-based % and performance are mass-weighted sums, so the problem is
    a multi-objective MILP and its frontier can be computed exactly. A genetic
    algorithm such as NSGA-III only approximates it: on this model it returns
    blends that an LP beats on all three objectives at once.

    Variables: mass fraction x_j and a use indicator y_j per ingredient, one
    z_k per synergy term and a total credit t.
      sum x = 1;  cost <= max_cost;  bio >= min_bio;  perf >= min_perf
      dose_j * y_j <= x_j <= cap_j * y_j      (semi-continuous minimum dose)
      sum y <= max_ingredients                (cardinality)
      sum_{j in grade group} y_j <= 1         (one grade per substance)
      sum_{j in family} x_j <= family cap     (family caps)
      mask . x <= ub                          (vertical function limits)
      z_k <= X_A,  z_k <= X_B                 (synergy term k: class totals A, B)
      t <= sum_k s_k z_k,  t <= MAX_BONUS     (capped credit)
    Performance is p . x + t. Credit is concave in x, so this is exact: an
    optimum sets t to min(MAX_BONUS, sum_k s_k min(X_A, X_B)), and the
    reported performance is computed from x, never from z or t. See
    modules.surfactant_synergy.
    For each (bio, perf) level on an n_grid x n_grid grid between the minimums
    and the best reachable value, minimise cost - rho * (bio + perf slack).
    Deterministic for a given pool and limits. Returns None if scipy's MILP
    solver is unavailable.
    """
    try:
        from scipy.optimize import milp, LinearConstraint, Bounds
    except ImportError:
        return None

    n = len(db)
    if n == 0:
        return None
    terms = [tm for tm in (synergy_terms or []) if tm[4] > 0]
    m = len(terms) + (1 if terms else 0)          # z_k per term, then t
    N = 2 * n + m
    c = db["Cost_USD_kg"].to_numpy(dtype=float)
    b = db["Bio_based_pct"].to_numpy(dtype=float)
    p = db["Performance_Score"].to_numpy(dtype=float)
    caps = np.ones(n) if ingredient_caps is None else np.minimum(np.nan_to_num(ingredient_caps, posinf=1.0), 1.0)
    dose = np.minimum(min_dose, caps)      # a regulatory cap below the dose (nitrite 200 ppm) wins

    def vec(x=None, y=None, z=None):
        v = np.zeros(N)
        if x is not None: v[:n] = x
        if y is not None: v[n:2 * n] = y
        if z is not None: v[2 * n:] = z
        return v

    C, B = vec(x=c), vec(x=b)
    if terms:
        from modules.surfactant_synergy import synergy_bonus, MAX_BONUS
        zt = np.zeros(m); zt[-1] = 1.0
        P = vec(x=p, z=zt)
    else:
        P = vec(x=p)

    def true_perf(x):
        return float(x @ p) + (synergy_bonus(x, terms) if terms else 0.0)

    rows, lo, hi = [], [], []

    def add(row, lower, upper):
        rows.append(row); lo.append(lower); hi.append(upper)

    add(vec(x=np.ones(n)), 1.0, 1.0)
    add(C, -np.inf, max_cost)
    add(B, min_bio, np.inf)
    add(P, min_perf, np.inf)
    eye = np.eye(n)
    for j in range(n):
        add(vec(x=eye[j], y=-caps[j] * eye[j]), -np.inf, 0.0)
        add(vec(x=eye[j], y=-dose[j] * eye[j]), 0.0, np.inf)
    add(vec(y=np.ones(n)), 0.0, float(max_ingredients))
    for grp in grade_groups or []:
        r = np.zeros(N); r[[n + j for j in grp]] = 1.0
        add(r, 0.0, 1.0)
    for _label, mask, ub in list(group_bounds or []) + list(family_bounds or []):
        add(vec(x=mask), -np.inf, float(ub))
    for k, (_a, _b, ma, mb, _s, _beta) in enumerate(terms):
        for members in (ma, mb):
            r = np.zeros(N); r[2 * n + k] = 1.0; r[members] = -1.0
            add(r, -np.inf, 0.0)
    if terms:
        r = np.zeros(N); r[-1] = 1.0
        for k, tm in enumerate(terms):
            r[2 * n + k] = -tm[4]
        add(r, -np.inf, 0.0)                       # t <= sum_k s_k z_k
    base_A, base_lo, base_hi = np.array(rows), np.array(lo), np.array(hi)
    integrality = np.r_[np.zeros(n), np.ones(n), np.zeros(m)]
    z_hi = np.r_[np.ones(len(terms)), [MAX_BONUS]] if terms else np.zeros(0)
    bounds = Bounds(np.zeros(N), np.r_[caps, np.ones(n), z_hi])
    opts = {"disp": False, "time_limit": _EXACT_TIME_LIMIT_S}

    def solve(obj, extra=()):
        A, l, u = base_A, base_lo, base_hi
        if extra:
            A = np.vstack([A] + [e[0] for e in extra])
            l = np.r_[l, [e[1] for e in extra]]
            u = np.r_[u, [e[2] for e in extra]]
        res = milp(obj, constraints=LinearConstraint(A, l, u),
                   integrality=integrality, bounds=bounds, options=opts)
        return res.x[:n] if res.x is not None and res.status in (0, 1) else None

    # Payoff table: the best reachable bio and perf bound the epsilon grid.
    x_c = solve(C - 1e-6 * P)
    if x_c is None:
        return ParetoResult(
            success=False, frontier=[], recommended=None, n_solutions=0, backend="exact_milp",
            error_msg="No blend meets the cost, bio-based and performance limits with this pool "
                      "(the exact solver proves this; it also applies the per-ingredient and family caps, "
                      "one grade per substance and a 0.5% minimum dose). Try relaxing constraints.")
    x_b, x_p = solve(-B), solve(-P)
    b_max = float(x_b @ b) if x_b is not None else float(x_c @ b)
    p_max = true_perf(x_p) if x_p is not None else true_perf(x_c)
    b_lo, p_lo = max(min_bio, float(x_c @ b)), max(min_perf, true_perf(x_c))
    b_rng, p_rng = max(b_max - b_lo, 1e-6), max(p_max - p_lo, 1e-6)
    c_rng = max(float(np.ptp(c)), 1e-6)
    aug = C / c_rng - _EXACT_RHO * (B / b_rng + P / p_rng)

    xs = [x for x in (x_c, x_b, x_p) if x is not None]
    for eb in np.linspace(b_lo, b_max, n_grid):
        for ep in np.linspace(p_lo, p_max, n_grid):
            x = solve(aug, extra=[(B[None, :], eb - 1e-9, np.inf), (P[None, :], ep - 1e-9, np.inf)])
            if x is not None:
                xs.append(x)

    solutions, seen = [], set()
    for x in xs:
        x = np.where(x > 1e-7, x, 0.0)
        x = x / x.sum()
        key = tuple(np.round(x, 4))
        if key in seen:
            continue
        seen.add(key)
        order = [j for j in np.argsort(-x) if x[j] > 0]
        sol = ParetoSolution(
            blend={str(db["Ingredient"].iat[j]): round(float(x[j]) * 100, 2) for j in order},
            cost_per_kg=round(float(x @ c), 2), bio_pct=round(float(x @ b), 1),
            perf_score=round(true_perf(x), 1), eco_score=None, solution_id=0)
        if terms:
            sol.synergy_bonus = round(true_perf(x) - float(x @ p), 2)
        solutions.append(sol)

    frontier = _pareto_filter(solutions)
    # Rounded objectives can tie; keep one blend per objective vector.
    unique, keys = [], set()
    for s in frontier:
        k = (s.cost_per_kg, s.bio_pct, s.perf_score)
        if k not in keys:
            keys.add(k); unique.append(s)
    for i, s in enumerate(unique):
        s.solution_id = i
    return ParetoResult(success=True, frontier=unique, recommended=_topsis_select(unique),
                        n_solutions=len(unique), backend="exact_milp")


# ── Product-template NSGA-III ─────────────────────────────────────────────────

def _run_template_nsga3(
    pool: pd.DataFrame,
    template: dict,
    max_cost: float,
    min_bio: float,
    min_perf: float,
    n_gen: int = 200,
    pop_size: int = 100,
    group_bounds: Optional[List[Tuple[str, np.ndarray, float]]] = None,
    ingredient_caps: Optional[np.ndarray] = None,
) -> Optional[ParetoResult]:
    """NSGA-III inside a product template's phase structure.

    Decision vector: one total (wt %) per non-q.s. phase, then for each phase
    `max_ingredients` slots of (candidate pick, ratio). A slot whose ratio is
    under 1/4 of the phase's largest is dropped, so a phase can hold one
    ingredient or several, never slivers; picks that repeat merge. The phase
    total is split across the slots in proportion to their ratios. Optional
    phases below 0.05% are dropped; the q.s. phase takes the rest. A water
    q.s. phase is added as plain water; any other q.s. phase (a solvent for an
    EC, a filler for a tablet) is filled from the pool through its own slots.
    Phase totals and the q.s. range are hard constraints, so a blend outside
    any phase range is infeasible, not merely penalized.

    Cost includes water. Bio-based % and performance are on the non-water
    basis: water carries no carbon and no performance of its own.
    Returns None if pymoo is not installed.
    """
    from modules.product_templates import assign_roles, WATER, WATER_COST_USD_KG
    try:
        from pymoo.algorithms.moo.nsga3 import NSGA3
        from pymoo.core.problem import Problem
        from pymoo.optimize import minimize
        from pymoo.util.ref_dirs import get_reference_directions
        from pymoo.termination import get_termination
    except ImportError:
        return None

    group_bounds = group_bounds or []
    pool = pool.reset_index(drop=True)
    roles = assign_roles(pool)
    qs_name = template["qs_phase"]
    qs = next(p for p in template["phases"] if p["name"] == qs_name)

    names_s = pool["Ingredient"].astype(str)

    # HLB match (O/W emulsions): per-ingredient HLB and required HLB, from the
    # same property data the manufacturing simulation checks.
    hlb_cfg = template.get("hlb_match")
    if hlb_cfg:
        from modules.process_model import ingredient_props
        by = {p.name: p for p in ingredient_props({n: 1.0 for n in names_s}, pool)}
        hlb_v = np.array([by[n].hlb if n in by and by[n].hlb is not None else np.nan for n in names_s])
        req_v = np.array([by[n].required_hlb if n in by and by[n].required_hlb is not None else np.nan
                          for n in names_s])
        emul_m = (roles == "emulsifier").to_numpy() & ~np.isnan(hlb_v)
        lipid_m = ~np.isnan(req_v)
        hlb_v, req_v = np.nan_to_num(hlb_v), np.nan_to_num(req_v)
        hlb_tol = float(hlb_cfg.get("tolerance", 2.0))
        hlb_min = float(hlb_cfg.get("min_hlb", 0.0))

    def candidates(p) -> np.ndarray:
        ok = roles.isin(p["functions_allowed"])
        if hlb_cfg and "emulsifier" in p["functions_allowed"]:
            # Only emulsifiers with a known HLB, so the match can be checked
            ok &= pd.Series(emul_m | (roles != "emulsifier").to_numpy(), index=roles.index)
        if p.get("include_name_patterns"):
            ok &= names_s.str.contains("|".join(p["include_name_patterns"]), case=False, regex=True)
        if p.get("exclude_name_patterns"):
            ok &= ~names_s.str.contains("|".join(p["exclude_name_patterns"]), case=False, regex=True)
        return np.where(ok.to_numpy())[0]

    water_qs = list(qs["functions_allowed"]) == ["water"]

    # Candidates per phase (each ingredient belongs to at most one phase). A
    # filled q.s. phase goes last; its total is the remainder, not a variable.
    phases, cand = [], []
    ordered = [p for p in template["phases"] if p["name"] != qs_name] + ([] if water_qs else [qs])
    for p in ordered:
        idx = candidates(p)
        if len(idx) == 0:
            if p["required"]:
                return ParetoResult(
                    success=False, frontier=[], recommended=None, n_solutions=0, backend="nsga3_template",
                    error_msg=f"No ingredients available for required phase '{p['name']}' "
                              f"({', '.join(p['functions_allowed'])}) after exclusions.")
            continue
        phases.append(p); cand.append(idx)

    names = pool["Ingredient"].tolist()
    costs = pool["Cost_USD_kg"].to_numpy(dtype=float)
    bios = pool["Bio_based_pct"].to_numpy(dtype=float)
    perfs = pool["Performance_Score"].to_numpy(dtype=float)
    n_ing = len(names)
    P = len(phases)
    qs_k = P - 1 if not water_qs else None
    slots = [min(p.get("max_ingredients", 3), len(c)) for p, c in zip(phases, cand)]
    offsets = np.cumsum([0] + [2 * m for m in slots])    # (pick, ratio) per slot
    n_var = P + int(offsets[-1])

    xl = np.zeros(n_var); xu = np.ones(n_var)
    for k, p in enumerate(phases):
        xl[k] = p["min_pct"] if p["required"] else 0.0
        xu[k] = p["max_pct"]
        base = P + offsets[k]
        xu[base: base + slots[k]] = len(cand[k]) - 1e-9    # pick: floor -> candidate index
        xl[base + slots[k]: base + 2 * slots[k]] = 0.05    # ratio

    anchors = []   # (phase k, mask over pool of anchor roles, min share)
    for k, p in enumerate(phases):
        a = p.get("anchor")
        if a:
            anchors.append((k, roles.isin(a["functions"]).to_numpy(dtype=float), float(a["min_share"])))

    def decode(x: np.ndarray) -> Tuple[np.ndarray, np.ndarray]:
        """-> (fraction per pool ingredient, effective phase totals in %)."""
        frac = np.zeros(n_ing)
        totals = np.zeros(P)
        for k, p in enumerate(phases):
            if k == qs_k:
                t = 100.0 - float(totals.sum())
                if t <= 0:
                    continue
            else:
                t = float(x[k])
            if not p["required"] and t < 0.05:
                continue
            m = slots[k]
            base = P + offsets[k]
            picks = np.clip(x[base: base + m].astype(int), 0, len(cand[k]) - 1)
            ratio = x[base + m: base + 2 * m]
            use = ratio >= 0.25 * ratio.max()
            share = np.zeros(len(cand[k]))
            np.add.at(share, picks[use], ratio[use])
            frac[cand[k]] += t / 100.0 * share / share.sum()
            totals[k] = t
        return frac, totals

    def metrics(frac):
        active = frac.sum()
        water = max(1.0 - active, 0.0) if water_qs else 0.0
        cost = float(frac @ costs + water * WATER_COST_USD_KG)
        bio = float(frac @ bios / active) if active > 0 else 0.0
        perf = float(frac @ perfs / active) if active > 0 else 0.0
        return water, cost, bio, perf

    capped = (np.where(np.isfinite(ingredient_caps))[0]
              if ingredient_caps is not None else np.array([], dtype=int))
    n_constr = 5 + len(anchors) + len(group_bounds) + len(capped) + (2 if hlb_cfg else 0)

    class TemplateProblem(Problem):
        def __init__(self):
            super().__init__(n_var=n_var, n_obj=3, n_ieq_constr=n_constr, xl=xl, xu=xu)

        def _evaluate(self, X, out, *args, **kwargs):
            F = np.zeros((len(X), 3)); G = np.zeros((len(X), n_constr))
            TOL = 0.5
            for i, x in enumerate(X):
                frac, totals = decode(x)
                water, cost, bio, perf = metrics(frac)
                qs_pct = 100.0 - float((totals if qs_k is None else np.delete(totals, qs_k)).sum())
                F[i] = (cost, -bio, -perf)
                g = [qs["min_pct"] - qs_pct, qs_pct - qs["max_pct"],
                     cost - max_cost, (min_bio - TOL) - bio, (min_perf - TOL) - perf]
                for k, mask, share in anchors:
                    g.append(share * totals[k] / 100.0 - float(frac @ mask))
                for _l, mask, ub in group_bounds:
                    g.append(float(frac @ mask) - ub)
                for j in capped:
                    g.append(frac[j] - ingredient_caps[j])
                if hlb_cfg:
                    we, wl = float(frac @ emul_m), float(frac @ lipid_m)
                    if wl <= 0:
                        g += [0.0, 0.0]          # no oil phase in this blend: nothing to match
                    elif we > 0:
                        h = (frac * emul_m) @ hlb_v / we
                        g.append(abs(h - (frac * lipid_m) @ req_v / wl) - hlb_tol)
                        g.append(hlb_min - h)
                    else:
                        g += [10.0, 10.0]
                G[i] = g
            out["F"] = F; out["G"] = G

    ref_dirs = get_reference_directions("das-dennis", 3, n_partitions=6)
    algorithm = NSGA3(pop_size=max(len(ref_dirs), pop_size), ref_dirs=ref_dirs)
    res = minimize(TemplateProblem(), algorithm, get_termination("n_gen", n_gen), seed=42, verbose=False)

    if res.X is None or len(res.X) == 0:
        return ParetoResult(
            success=False, frontier=[], recommended=None, n_solutions=0, backend="nsga3_template",
            error_msg="No blend fits every phase range and the cost / bio-based / performance "
                      "targets; try relaxing constraints.")

    X = np.atleast_2d(res.X)
    solutions, seen = [], set()
    for x in X:
        frac, _totals = decode(x)
        nz = [j for j in np.argsort(frac)[::-1] if frac[j] > 1e-6]
        blend = {names[j]: round(float(frac[j]) * 100, 2) for j in nz}
        blend = {k: v for k, v in blend.items() if v > 0}
        if water_qs:
            blend[WATER] = round(100.0 - sum(blend.values()), 2)
        key = tuple(sorted((k, round(v, 1)) for k, v in blend.items()))
        if key in seen:
            continue
        seen.add(key)
        _water, cost, bio, perf = metrics(frac)
        solutions.append(ParetoSolution(
            blend=dict(sorted(blend.items(), key=lambda kv: -kv[1])),
            cost_per_kg=round(cost, 2), bio_pct=round(bio, 1), perf_score=round(perf, 1),
            eco_score=None, solution_id=len(solutions)))

    frontier = _pareto_filter(solutions)
    for i, s in enumerate(frontier):
        s.solution_id = i
    return ParetoResult(success=True, frontier=frontier, recommended=_topsis_select(frontier),
                        n_solutions=len(frontier), backend="nsga3_template")


# ── Weighted-sum enumeration fallback ────────────────────────────────────────

def _run_weighted_sum(
    db: pd.DataFrame,
    max_cost: float,
    min_bio: float,
    min_perf: float,
    n_points: int = 12,
) -> ParetoResult:
    """
    Approximate Pareto frontier by sweeping weight combinations over PuLP.
    Works without pymoo. Produces n_points non-dominated blends.
    """
    import pulp
    from modules.lp_solver import solve as _lp_solve

    names = db["Ingredient"].tolist()
    idx = db.set_index("Ingredient")
    costs_ = {nm: idx.loc[nm, "Cost_USD_kg"]       for nm in names}
    bios_  = {nm: idx.loc[nm, "Bio_based_pct"]      for nm in names}
    perfs_ = {nm: idx.loc[nm, "Performance_Score"]  for nm in names}

    # Max values for normalization
    max_c  = max(costs_.values())
    max_b  = max(bios_.values())
    max_p  = max(perfs_.values())

    all_solutions: List[ParetoSolution] = []

    # Generate weight combinations (w_cost, w_bio, w_perf) summing to 1
    weights = []
    steps = int(np.sqrt(n_points)) + 1
    for i in range(steps + 1):
        for j in range(steps + 1 - i):
            k_ = steps - i - j
            weights.append((i / steps, j / steps, k_ / steps))

    seen_costs = set()
    for w_c, w_b, w_p in weights:
        prob = pulp.LpProblem("pareto_ws", pulp.LpMinimize)
        v = {nm: pulp.LpVariable(f"x_{nm}", 0, 1) for nm in names}

        # Scalarized objective
        prob += pulp.lpSum(
            (w_c * costs_[nm] / max_c
             - w_b * bios_[nm]  / max_b
             - w_p * perfs_[nm] / max_p) * v[nm]
            for nm in names
        )
        prob += pulp.lpSum(v.values()) == 1
        prob += pulp.lpSum(costs_[nm] * v[nm] for nm in names) <= max_cost
        prob += pulp.lpSum(bios_[nm]  * v[nm] for nm in names) >= min_bio
        prob += pulp.lpSum(perfs_[nm] * v[nm] for nm in names) >= min_perf
        _lp_solve(prob)

        if pulp.LpStatus[prob.status] != "Optimal":
            continue

        blend = {nm: round(pulp.value(v[nm]) * 100, 1) for nm in names if (pulp.value(v[nm]) or 0) > 0.01}
        c = round(sum(costs_[nm] * pct / 100 for nm, pct in blend.items()), 2)
        b = round(sum(bios_[nm]  * pct / 100 for nm, pct in blend.items()), 1)
        p = round(sum(perfs_[nm] * pct / 100 for nm, pct in blend.items()), 1)

        # Deduplicate by cost (rounded to 2 dp)
        key = round(c, 2)
        if key in seen_costs:
            continue
        seen_costs.add(key)

        all_solutions.append(ParetoSolution(
            blend=blend, cost_per_kg=c, bio_pct=b, perf_score=p,
            eco_score=None, solution_id=len(all_solutions)
        ))

    if not all_solutions:
        return ParetoResult(
            success=False, frontier=[], recommended=None,
            n_solutions=0, backend="weighted_sum",
            error_msg="No feasible blends found. Try relaxing constraints."
        )

    # Keep only Pareto-non-dominated solutions
    frontier = _pareto_filter(all_solutions)
    for i, s in enumerate(frontier):
        s.solution_id = i

    recommended = _topsis_select(frontier)
    return ParetoResult(
        success=True, frontier=frontier, recommended=recommended,
        n_solutions=len(frontier), backend="weighted_sum"
    )


# ── Pareto filtering ──────────────────────────────────────────────────────────

def _pareto_filter(solutions: List[ParetoSolution]) -> List[ParetoSolution]:
    """Remove dominated solutions. Minimizing cost, maximizing bio and perf."""
    non_dominated = []
    for s in solutions:
        dominated = False
        for other in solutions:
            if (other.cost_per_kg <= s.cost_per_kg and
                    other.bio_pct >= s.bio_pct and
                    other.perf_score >= s.perf_score and
                    (other.cost_per_kg < s.cost_per_kg or
                     other.bio_pct > s.bio_pct or
                     other.perf_score > s.perf_score)):
                dominated = True
                break
        if not dominated:
            non_dominated.append(s)
    return sorted(non_dominated, key=lambda x: x.cost_per_kg)


# ── TOPSIS selection ──────────────────────────────────────────────────────────

def _topsis_select(solutions: List[ParetoSolution]) -> Optional[ParetoSolution]:
    """
    TOPSIS multi-criteria decision: select the Pareto solution with the
    best balance across cost, bio%, and performance.
    """
    if not solutions:
        return None
    if len(solutions) == 1:
        return solutions[0]

    matrix = np.array([
        [s.cost_per_kg, s.bio_pct, s.perf_score]
        for s in solutions
    ], dtype=float)

    # Min-max normalize each criterion so cost (which spans a wide range) does
    # not dominate bio%/performance (which span a few points). Vector
    # normalization previously made TOPSIS pick the cheapest blend almost
    # every time, even when it had the worst performance.
    span = matrix.max(axis=0) - matrix.min(axis=0)
    span[span == 0] = 1
    normed = (matrix - matrix.min(axis=0)) / span

    # Equal weights: balanced trade-off across cost, bio%, performance
    w = np.array([1/3, 1/3, 1/3])
    weighted = normed * w

    # Ideal best: min cost, max bio, max perf
    ideal_best  = np.array([weighted[:, 0].min(), weighted[:, 1].max(), weighted[:, 2].max()])
    ideal_worst = np.array([weighted[:, 0].max(), weighted[:, 1].min(), weighted[:, 2].min()])

    d_best  = np.linalg.norm(weighted - ideal_best,  axis=1)
    d_worst = np.linalg.norm(weighted - ideal_worst, axis=1)

    scores = d_worst / (d_best + d_worst + 1e-12)
    best_idx = int(np.argmax(scores))
    return solutions[best_idx]


# ── Public interface ──────────────────────────────────────────────────────────

# ── Functional / regulatory constraint helpers ───────────────────────────────

# Target-function vocabulary → stems matched against the free-text Function
# column (e.g. "Food Protein/Emulsifier", "Food Emulsifying Starch").
FUNCTION_SYNONYMS: Dict[str, List[str]] = {
    "emulsifier":      ["emulsif"],
    "surfactant":      ["surfactant", "cleansing", "wetting agent", "detergent"],
    "thickener":       ["thicken", "gelling", "rheology", "viscosity"],
    "stabilizer":      ["stabiliz"],
    "preservative":    ["preserv", "antimicrob", "antifungal", "biocide", "bacteriocin"],
    "antioxidant":     ["antioxid"],
    "emollient":       ["emollient"],
    "humectant":       ["humect"],
    "chelating agent": ["chelat", "sequestr"],
    "solvent":         ["solvent"],
    "sweetener":       ["sweeten"],
    "acidulant":       ["acidul", "ph adjust"],
    "binder":          ["binder"],
    "dispersant":      ["dispers"],
    "defoamer":        ["defoam", "antifoam"],
    "colorant":        ["color", "pigment"],
    "adjuvant":        ["adjuvant"],
    "corrosion inhibitor": ["corrosion"],
}

# Hard regulatory ceilings (fraction of finished formulation), applied in
# every mode. Sources: 21 CFR 172.175 (sodium nitrite ≤ 200 ppm in cured products).
REGULATORY_MAX_FRACTION: Dict[str, float] = {
    "Sodium Nitrite": 0.0002,
}


def _function_stems(target: str) -> List[str]:
    t = target.strip().lower()
    if t in FUNCTION_SYNONYMS:
        return FUNCTION_SYNONYMS[t]
    for key, stems in FUNCTION_SYNONYMS.items():
        if t.rstrip("s") == key or t == key + "s":
            return stems
    for suf in ("ying", "ing", "ers", "er", "ants", "ant", "ation", "ion", "s"):
        if t.endswith(suf) and len(t) - len(suf) >= 4:
            return [t[: -len(suf)]]
    return [t]


def _matches_function(label, stems: List[str]) -> bool:
    lab = str(label or "").lower()
    return any(st in lab for st in stems)


def _system_pool_mask(pool: pd.DataFrame, stems: List[str]) -> Tuple[pd.Series, List[str]]:
    """Which ingredients may fill a functional system.

    Only an ingredient whose Primary_Function matches qualifies. One that has
    the function only as a Secondary_Function (e.g. cetearyl alcohol as a
    co-emulsifier) does not. One whose secondary role has a Function_Requires
    condition (e.g. oleic acid emulsifies only once neutralized) is left out
    too, since the functional-system pool holds nothing that could meet it;
    it is returned so the caller can say why.
    Falls back to the free-text Function column for databases without
    Primary_Function.
    """
    col = "Primary_Function" if "Primary_Function" in pool.columns else "Function"
    keep = pool[col].apply(lambda f: _matches_function(f, stems))
    conditional: List[str] = []
    if {"Secondary_Function", "Function_Requires"} <= set(pool.columns):
        sec = pool["Secondary_Function"].apply(lambda f: _matches_function(f, stems))
        req = pool["Function_Requires"].fillna("").astype(str).str.strip()
        cond = ~keep & sec & (req != "")
        conditional = [f"{nm} (needs {r})" for nm, r in
                       zip(pool.loc[cond, "Ingredient"], req[cond])]
    return keep, conditional


def _is_ethoxylated(pool: pd.DataFrame) -> pd.Series:
    if "Ethoxylated" in pool.columns:
        return pool["Ethoxylated"].astype(str).str.strip().str.lower() == "true"
    return pd.Series(False, index=pool.index)


def _label_in_group(label, key: str) -> bool:
    """'Food Preservative/Curing' belongs to the 'Food Preservative' group."""
    lab = str(label or "")
    return lab == key or lab.startswith(key + "/") or lab.startswith(key + " (")


def _fill_eco_scores(result: "ParetoResult", db: pd.DataFrame) -> None:
    try:
        from modules.ecometrics import compute_ecometrics
    except Exception:
        return
    for sol in result.frontier:
        try:
            # Eco-metrics describe the ingredients, not the water they sit in
            dry = {k: v for k, v in sol.blend.items() if k != "Water"}
            tot = sum(dry.values()) or 1.0
            eco = compute_ecometrics({k: v * 100.0 / tot for k, v in dry.items()}, db)
            if eco is not None:
                sol.eco_score = round(float(eco.eco_score), 1)
        except Exception:
            pass


# ── Public interface ──────────────────────────────────────────────────────────

_MAX_SAFETY_RETRIES = 3


def _safety_summary(report) -> dict:
    return {
        "safe": report.safe,
        "critical": report.critical_count,
        "high": report.high_count,
        # Pairs that make the blend fail as a product (see Interaction.blocking).
        "blocking": sum(1 for f in report.flags if f.blocking),
        "summary": report.summary,
        "flags": [
            {"ingredient_a": f.ingredient_a, "ingredient_b": f.ingredient_b,
             "severity": f.severity, "mechanism": f.mechanism}
            for f in report.flags if f.severity in ("CRITICAL", "HIGH")
        ],
    }


def run_pareto_optimization(
    db: pd.DataFrame,
    max_cost: float,
    min_bio: float,
    min_perf: float,
    n_gen: int = 100,
    pop_size: int = 50,
    vertical: Optional[str] = None,
    target_function: Optional[str] = None,
    exclude_ingredients: Optional[List[str]] = None,
    exclude_ethoxylates: bool = False,
    apply_clean_label: bool = True,
    max_single_ingredient_pct: Optional[float] = None,
    product_template: Optional[str] = None,
    solver: str = "auto",
    surfactant_synergy: bool = False,
) -> ParetoResult:
    """
    Run multi-objective Pareto optimization behind an interaction safety gate.

    No solution with a CRITICAL ingredient interaction (e.g. bleach + alcohol,
    nitric acid + organic solvent) is ever returned. When the frontier contains
    one, the oxidizer side of each conflict is excluded from the pool and the
    optimization re-runs (a few times at most); any solution still unsafe after
    that is dropped. If the safety check itself fails, nothing is returned.
    Every returned solution carries a `safety` summary. See _run_pareto_core
    for the optimization itself and the meaning of each argument.
    """
    from modules.interaction_checker import check_interactions

    safety_removed: List[str] = []
    safety_notes: List[str] = []
    result = None
    for attempt in range(_MAX_SAFETY_RETRIES + 1):
        result = _run_pareto_core(
            db, max_cost, min_bio, min_perf, n_gen=n_gen, pop_size=pop_size, vertical=vertical,
            target_function=target_function,
            exclude_ingredients=list(exclude_ingredients or []) + safety_removed,
            exclude_ethoxylates=exclude_ethoxylates, apply_clean_label=apply_clean_label,
            max_single_ingredient_pct=max_single_ingredient_pct, product_template=product_template,
            solver=solver, surfactant_synergy=surfactant_synergy,
        )
        if not result.success:
            break
        try:
            reports = [check_interactions(s.blend, vertical) for s in result.frontier]
        except Exception as exc:  # fail closed
            return ParetoResult(
                success=False, frontier=[], recommended=None, n_solutions=0, backend=result.backend,
                notes=result.notes + safety_notes, pool_size=result.pool_size,
                product_template=result.product_template,
                error_msg=f"Interaction safety check failed ({exc.__class__.__name__}); results withheld.",
            )
        critical = [f for r in reports for f in r.flags if f.severity == "CRITICAL"]
        blocking = [f for r in reports for f in r.flags if f.blocking and f.severity != "CRITICAL"]
        for sol, rep in zip(result.frontier, reports):
            sol.safety = _safety_summary(rep)
        if not critical and not blocking:
            break
        to_drop = sorted({f.ingredient_a for f in critical + blocking} - set(safety_removed))
        if attempt == _MAX_SAFETY_RETRIES or not to_drop:
            break
        dropping = set(to_drop)
        for label, flags in (("Safety: critical interaction(s) ", critical),
                             ("Compatibility: ingredients that inactivate each other ", blocking)):
            pairs = sorted({f"{f.ingredient_a} × {f.ingredient_b}" for f in flags if f.ingredient_a in dropping})
            if pairs:
                gone = sorted({f.ingredient_a for f in flags if f.ingredient_a in dropping})
                safety_notes.append(label + "; ".join(pairs) + " — re-optimized without " + ", ".join(gone))
        safety_removed.extend(to_drop)

    if result.success:
        safe = [s for s in result.frontier
                if s.safety and s.safety["critical"] == 0 and s.safety["blocking"] == 0]
        dropped = len(result.frontier) - len(safe)
        if dropped:
            safety_notes.append(f"Safety: withheld {dropped} solution(s) with critical or "
                                "efficacy-breaking ingredient interactions")
        if not safe:
            return ParetoResult(
                success=False, frontier=[], recommended=None, n_solutions=0, backend=result.backend,
                notes=result.notes + safety_notes, pool_size=result.pool_size,
                product_template=result.product_template,
                error_msg="No Pareto solution free of critical ingredient interactions was found.",
            )
        # The search allows a little slack on the bio/perf minimums so it can
        # find the frontier; don't return a blend that misses what was asked for.
        within = [s for s in safe if s.cost_per_kg <= max_cost
                  and s.bio_pct >= min_bio and s.perf_score >= min_perf]
        missed = len(safe) - len(within)
        if missed:
            safety_notes.append(f"Limits: withheld {missed} solution(s) just outside the cost, "
                                "bio-based or performance limits")
        if not within:
            return ParetoResult(
                success=False, frontier=[], recommended=None, n_solutions=0, backend=result.backend,
                notes=result.notes + safety_notes, pool_size=result.pool_size,
                product_template=result.product_template,
                error_msg="No Pareto solution met the cost, bio-based and performance limits.",
            )
        result.frontier = within
        result.n_solutions = len(within)
        if result.recommended is None or result.recommended not in within:
            result.recommended = _topsis_select(within)
    result.notes = list(result.notes) + safety_notes
    return result


def _run_pareto_core(
    db: pd.DataFrame,
    max_cost: float,
    min_bio: float,
    min_perf: float,
    n_gen: int = 100,
    pop_size: int = 50,
    vertical: Optional[str] = None,
    target_function: Optional[str] = None,
    exclude_ingredients: Optional[List[str]] = None,
    exclude_ethoxylates: bool = False,
    apply_clean_label: bool = True,
    max_single_ingredient_pct: Optional[float] = None,
    product_template: Optional[str] = None,
    solver: str = "auto",
    surfactant_synergy: bool = False,
) -> ParetoResult:
    """
    Run multi-objective Pareto optimization.

    solver: "auto" (default) or "exact" computes the exact frontier with the
        HiGHS MILP backend (_run_exact): the objectives are linear, so this is
        the true Pareto set, and it is deterministic. "nsga3" forces the
        genetic algorithm. "auto" falls back to NSGA-III, then weighted-sum
        enumeration, if the exact solver is unavailable or fails. Product
        templates always use NSGA-III: their bio-based % (non-water basis) and
        HLB match are not linear in composition.
    Same-substance grades (modules.substance_registry) may not be combined in
    the exact backend, and when an ingredient cap is set (70% by default in
    functional-system mode) each surfactant family is held to the same cap,
    so three grades of SLES cannot stack into one "blend".
    surfactant_synergy: add a pairwise performance credit for synergistic
        surfactant pairs (anionic/amphoteric, anionic/nonionic, ...), from
        regular-solution theory (modules.surfactant_synergy). Exact backend
        only; off by default.

    target_function: design a *functional system* (e.g. "emulsifier",
        "surfactant", "thickener") — the ingredient pool is restricted to
        ingredients whose Primary_Function matches, so every component does
        the job asked for (see _system_pool_mask). Vertical finished-product function bounds are not applied
        in this mode (the target function is the whole system by design).
    vertical: when no target_function is given, the vertical's function
        upper bounds from optimizer.VERTICAL_CONSTRAINTS are enforced
        (e.g. food preservative ≤ 0.3%), as the LP optimizer does.
    exclude_ethoxylates: drop every ingredient flagged Ethoxylated (PEGs,
        -eth names, polysorbates, poloxamers, laureth sulfates, ...).
    Regulatory ceilings (REGULATORY_MAX_FRACTION) apply in every mode, and the
    vertical's clean_label_avoid list is excluded unless apply_clean_label=False.
    max_single_ingredient_pct: cap any one ingredient (default 70% in
        functional-system mode). With linear objectives the Pareto extremes are
        single pure ingredients; real systems combine complementary components
        (e.g. low- + high-HLB emulsifiers), so a cap forces genuine blends.
    product_template: build finished products inside a template's phase
        structure (see modules.product_templates, e.g. "ow_cream"). Water is
        added as the q.s. phase; every phase stays inside its wt% range.
        Cannot be combined with target_function.
    Finished-product scoring: outside functional-system mode, every solution
    is scored against the template (given, or the vertical's default product
    when there is one). Performance is multiplied by the share of required
    phases present, and capped at 40 when a water-based product lacks water
    or a preservative. Each solution gets function_coverage and phase_breakdown.
    """
    from modules import product_templates as pt
    notes: List[str] = []
    pool = db
    template = None
    if product_template:
        if target_function:
            return ParetoResult(
                success=False, frontier=[], recommended=None, n_solutions=0, backend="none",
                error_msg="Use either product_template (a finished product) or target_function "
                          "(a functional system), not both.")
        template = pt.get_template(product_template)
        if template is None:
            return ParetoResult(
                success=False, frontier=[], recommended=None, n_solutions=0, backend="none",
                error_msg=f"Unknown product_template '{product_template}'. Available: "
                          + ", ".join(sorted(pt.PRODUCT_TEMPLATES)))
        if vertical and template["vertical"] != vertical:
            notes.append(f"Template '{template['product_type']}' is a {template['vertical']} template; "
                         f"vertical '{vertical}' was requested")
    try:
        from modules.optimizer import VERTICAL_CONSTRAINTS
        vconf = VERTICAL_CONSTRAINTS.get(vertical or "", {}) if vertical else {}
    except Exception:
        vconf = {}

    # Exclusions: explicit + vertical clean-label avoid list
    excl = [e.lower() for e in (exclude_ingredients or [])]
    if apply_clean_label:
        excl += [e.lower() for e in vconf.get("clean_label_avoid", [])]
    if excl:
        drop = pool["Ingredient"].str.lower().apply(lambda nm: any(e in nm for e in excl))
        if drop.any():
            notes.append("Excluded: " + ", ".join(sorted(pool.loc[drop, "Ingredient"].tolist())))
        pool = pool[~drop]

    if exclude_ethoxylates:
        eth = _is_ethoxylated(pool)
        if eth.any():
            notes.append("Excluded ethoxylates: " + ", ".join(sorted(pool.loc[eth, "Ingredient"].tolist())))
        pool = pool[~eth]

    # Functional-system mode
    if target_function:
        stems = _function_stems(target_function)
        keep, conditional = _system_pool_mask(pool, stems)
        if conditional:
            notes.append(f"Not used as '{target_function}' (condition not met in this system): "
                         + ", ".join(conditional))
        if not keep.any():
            return ParetoResult(
                success=False, frontier=[], recommended=None, n_solutions=0,
                backend="none", pool_size=0, notes=notes,
                error_msg=f"No ingredients with function matching '{target_function}' in this vertical.",
            )
        pool = pool[keep]
        notes.append(f"Functional system: pool restricted to {len(pool)} '{target_function}' ingredients")

    if template is not None:
        pool, dropped = pt.template_pool(pool, template)
        if dropped:
            notes.append(f"Excluded by {template['product_type']} template: " + ", ".join(dropped))
        target_ph = template.get("target_ph")
        if target_ph is not None:
            # Preservatives that would not work, or only just, at the target pH
            from modules.process_model import ingredient_props, PRESERVATIVE_PH_MARGIN
            weak = sorted(p.name for p in ingredient_props({n: 1.0 for n in pool["Ingredient"]}, pool)
                          if p.role in ("preservative", "booster") and p.effective_ph_max is not None
                          and target_ph > p.effective_ph_max - PRESERVATIVE_PH_MARGIN)
            if weak:
                pool = pool[~pool["Ingredient"].isin(weak)]
                notes.append(f"Excluded preservatives not effective at target pH {target_ph:g}: " + ", ".join(weak))

    pool = pool.reset_index(drop=True)
    names = pool["Ingredient"].tolist()

    # Vertical function upper bounds (finished-product mode only)
    group_bounds: List[Tuple[str, np.ndarray, float]] = []
    if not target_function:
        for key, (_lo, hi) in vconf.get("function_bounds", {}).items():
            mask = pool["Function"].apply(lambda f: _label_in_group(f, key)).to_numpy(dtype=float)
            if mask.any():
                group_bounds.append((key, mask, float(hi)))
        if group_bounds:
            notes.append(f"Applied {len(group_bounds)} {vertical} function limits "
                         "(e.g. " + ", ".join(f"{k} ≤ {hi*100:g}%" for k, _m, hi in group_bounds[:3]) + ")")

    caps = np.full(len(names), np.inf)
    if max_single_ingredient_pct is None and target_function:
        max_single_ingredient_pct = 70.0
    if max_single_ingredient_pct and len(names) >= 2:
        caps[:] = max_single_ingredient_pct / 100.0
        notes.append(f"No single ingredient above {max_single_ingredient_pct:g}%")
    for j, nm in enumerate(names):
        for reg_name, cap in REGULATORY_MAX_FRACTION.items():
            if reg_name.lower() in nm.lower():
                caps[j] = min(caps[j], cap)
                notes.append(f"Regulatory cap: {nm} ≤ {cap*1e6:g} ppm")

    if surfactant_synergy and (template is not None or solver == "nsga3"):
        notes.append("Surfactant synergy is modelled only by the exact solver; not applied here.")

    if template is not None:
        try:
            result = _run_template_nsga3(pool, template, max_cost, min_bio, min_perf,
                                         n_gen=max(n_gen, 150), pop_size=max(pop_size, 100),
                                         group_bounds=group_bounds, ingredient_caps=caps)
        except Exception as exc:
            result = ParetoResult(success=False, frontier=[], recommended=None, n_solutions=0,
                                  backend="nsga3_template", error_msg=f"{type(exc).__name__}: {exc}")
        if result is None:
            result = ParetoResult(success=False, frontier=[], recommended=None, n_solutions=0,
                                  backend="none",
                                  error_msg="product_template needs pymoo (NSGA-III); it is not installed.")
        elif not result.success and (min_bio > 0 or min_perf > 0) and "No ingredients" not in (result.error_msg or ""):
            # Say how far the data can go, so the user knows what to relax
            try:
                probe = _run_template_nsga3(pool, template, max_cost, 0.0, 0.0, n_gen=80, pop_size=60,
                                            group_bounds=group_bounds, ingredient_caps=caps)
                if probe is not None and probe.success and probe.frontier:
                    best_bio = max(s.bio_pct for s in probe.frontier)
                    best_perf = max(s.perf_score for s in probe.frontier)
                    result.error_msg = (f"No {template['product_type']} blend meets bio-based ≥ {min_bio:g}% and "
                                        f"performance ≥ {min_perf:g} with this ingredient pool. Best reachable: "
                                        f"bio-based {best_bio:.1f}%, performance {best_perf:.1f} (not both at once "
                                        f"necessarily). Relax min_bio / min_perf.")
            except Exception:
                pass
        notes.append(f"Product template {template['product_type']}: "
                     + "; ".join(f"{p['name']} {'q.s. ' if p['name'] == template['qs_phase'] else ''}"
                                 f"{p['min_pct']:g}-{p['max_pct']:g}%" for p in template["phases"] if p["required"]))
        notes.append("Bio-based % and performance are on the non-water basis; cost includes water.")
        if template.get("hlb_match"):
            tol = template["hlb_match"].get("tolerance", 2.0)
            msg = f"Emulsifier system HLB matched to the oil phase's required HLB within ±{tol:g}"
            if template["hlb_match"].get("min_hlb"):
                msg += f", and at least {template['hlb_match']['min_hlb']:g} for an O/W emulsion"
            if result.recommended is not None:
                from modules.process_model import ingredient_props, hlb_balance
                h, r = hlb_balance(ingredient_props(result.recommended.blend, pool))
                if h is not None and r is not None:
                    msg += f" (recommended blend: {h:.1f} vs {r:.1f})"
            notes.append(msg + "; emulsifiers without HLB data are left out.")
        return _finish(result, pool, notes, names, template, scored_by_default=False)

    if solver not in ("auto", "exact", "nsga3"):
        return ParetoResult(success=False, frontier=[], recommended=None, n_solutions=0, backend="none",
                            error_msg=f"Unknown solver '{solver}'. Use 'auto', 'exact' or 'nsga3'.")

    if solver in ("auto", "exact"):
        from modules.substance_registry import grade_groups, family_groups
        grades = list(grade_groups(names).values())
        family_bounds: List[Tuple[str, np.ndarray, float]] = []
        if max_single_ingredient_pct:
            for fam, members in family_groups(names).items():
                if len(members) > 1:
                    mask = np.zeros(len(names)); mask[members] = 1.0
                    family_bounds.append((fam, mask, max_single_ingredient_pct / 100.0))
        terms = None
        if surfactant_synergy and not target_function:
            notes.append("Surfactant synergy applies to functional surfactant systems (target_function); "
                         "not applied to this blend.")
        elif surfactant_synergy:
            from modules.surfactant_synergy import synergy_terms, MAX_BONUS
            fcol = "Primary_Function" if "Primary_Function" in pool.columns else "Function"
            terms = synergy_terms(names, pool[fcol].astype(str).tolist() if fcol in pool.columns else None)
            notes.append("Surfactant synergy (regular-solution beta by ionic class, credit capped at "
                         f"{MAX_BONUS:g} points): " + (", ".join(f"{a}/{b_} beta {beta:g}"
                                                            for a, b_, _ma, _mb, _s, beta in terms)
                                                      or "no synergistic class pair in this pool"))
        try:
            exact = _run_exact(pool, max_cost, min_bio, min_perf, group_bounds=group_bounds,
                               ingredient_caps=caps, grade_groups=grades, family_bounds=family_bounds,
                               synergy_terms=terms)
            exact_error = None
        except Exception as exc:
            exact, exact_error = None, f"{type(exc).__name__}: {exc}"
        # An infeasible exact result is a proof, so it is returned rather than handed
        # to a heuristic; fall back only when the exact solver could not run.
        if exact is not None:
            notes.append(f"Exact frontier (HiGHS MILP, augmented epsilon-constraint, {EXACT_GRID}x{EXACT_GRID} "
                         f"grid): minimum dose {EXACT_MIN_DOSE*100:g}%, at most {EXACT_MAX_INGREDIENTS} ingredients")
            if grades:
                notes.append(f"One grade per substance across {len(grades)} multi-grade substances "
                             "(e.g. " + ", ".join(sorted({substance_key_of(names, g) for g in grades})[:3]) + ")")
            if family_bounds:
                notes.append("Family caps: " + ", ".join(f"{f} ≤ {ub*100:g}%" for f, _m, ub in family_bounds))
            exact.provenance = _provenance("exact_milp", pool, max_cost, min_bio, min_perf,
                                           surfactant_synergy=bool(surfactant_synergy))
            if not exact.success:
                exact.notes = notes
                exact.pool_size = len(names)
                return exact
            default = None if target_function else pt.default_template_for(vertical)
            return _finish(exact, pool, notes, names, default, scored_by_default=True)
        if solver == "exact":
            return ParetoResult(success=False, frontier=[], recommended=None, n_solutions=0,
                                backend="exact_milp", notes=notes,
                                error_msg=f"Exact solver unavailable ({exact_error or 'scipy.optimize.milp missing'}).")
        notes.append("Exact solver unavailable or infeasible; used NSGA-III"
                     + (f" ({exact_error})" if exact_error else ""))

    nsga3_error = None
    try:
        nsga3_result = _run_nsga3(pool, max_cost, min_bio, min_perf,
                                   n_gen=n_gen, pop_size=pop_size,
                                   group_bounds=group_bounds, ingredient_caps=caps)
    except Exception as exc:
        nsga3_result = None
        nsga3_error = f"{type(exc).__name__}: {exc}"

    if nsga3_result is not None and nsga3_result.success and nsga3_result.frontier:
        result = nsga3_result
        result.provenance = _provenance("nsga3", pool, max_cost, min_bio, min_perf, seed=42,
                                        n_gen=n_gen, pop_size=pop_size)
    else:
        result = _run_weighted_sum(pool, max_cost, min_bio, min_perf)
        if nsga3_error:
            result.error_msg = f"NSGA-III unavailable, used weighted-sum fallback ({nsga3_error})"
        elif nsga3_result is not None and not nsga3_result.success:
            result.error_msg = f"NSGA-III fallback: {nsga3_result.error_msg}"
        if group_bounds:
            notes.append("Weighted-sum fallback does not enforce function limits — review blend levels.")

    default = None if target_function else pt.default_template_for(vertical)
    return _finish(result, pool, notes, names, default, scored_by_default=True)


def substance_key_of(names: List[str], group: List[int]) -> str:
    from modules.substance_registry import substance_key
    return substance_key(names[group[0]])


def _provenance(backend: str, pool: pd.DataFrame, max_cost: float, min_bio: float, min_perf: float,
                **extra) -> dict:
    """What a caller needs to reproduce the frontier."""
    import hashlib
    import scipy
    cols = [c for c in ("Ingredient", "Cost_USD_kg", "Bio_based_pct", "Performance_Score") if c in pool.columns]
    digest = hashlib.sha256(pd.util.hash_pandas_object(pool[cols], index=False).values.tobytes()).hexdigest()
    prov = {"backend": backend, "numpy": np.__version__, "scipy": scipy.__version__,
            "pool_sha256": digest[:16], "pool_size": len(pool),
            "limits": {"max_cost": max_cost, "min_bio": min_bio, "min_perf": min_perf}}
    if backend == "exact_milp":
        prov.update(solver="HiGHS (scipy.optimize.milp)", method="augmented epsilon-constraint",
                    grid=EXACT_GRID, min_dose=EXACT_MIN_DOSE, max_ingredients=EXACT_MAX_INGREDIENTS,
                    deterministic=True)
    else:
        try:
            import pymoo
            prov["pymoo"] = pymoo.__version__
        except Exception:
            pass
        prov["deterministic"] = False   # same seed, but results vary across library versions / platforms
    prov.update(extra)
    return prov


def _finish(result: ParetoResult, pool: pd.DataFrame, notes: List[str], names: List[str],
            template: Optional[dict], scored_by_default: bool) -> ParetoResult:
    """Eco scores, function coverage and the final recommendation."""
    from modules import product_templates as pt
    _fill_eco_scores(result, pool)
    if template is not None and result.frontier:
        short = 0
        for sol in result.frontier:
            cov, completeness, unmet = pt.function_coverage(sol.blend, pool, template)
            sol.function_coverage = cov
            sol.phase_breakdown = pt.phase_breakdown(sol.blend, pool, template)
            sol.perf_score = pt.adjusted_performance(sol.perf_score, completeness, unmet, template)
            short += bool(unmet)
        result.recommended = _topsis_select(result.frontier)
        result.product_template = template["product_type"]
        if scored_by_default:
            notes.append(f"No product_template given: blends scored as a finished "
                         f"{template['label']} ({template['product_type']}). Pass product_template "
                         "to design inside a phase structure, or target_function for a functional system.")
            if short:
                notes.append(f"{short} of {len(result.frontier)} blends miss required functions; "
                             "their performance is scaled down (capped at 40 without water or a preservative).")
        if result.recommended is not None:
            missing = [k for k, v in (result.recommended.function_coverage or {}).items()
                       if v["status"] == "unmet"]
            if missing:
                notes.append("Recommended blend is missing: " + ", ".join(missing))
    result.notes = notes + (result.notes or [])
    result.pool_size = len(names)
    return result


def pareto_frontier_dataframe(result: ParetoResult) -> pd.DataFrame:
    """
    Convert Pareto frontier to a clean DataFrame for display / export.
    """
    if not result.frontier:
        return pd.DataFrame()
    rows = []
    for s in result.frontier:
        top_ing = max(s.blend, key=s.blend.get) if s.blend else "—"
        rows.append({
            "ID":               s.solution_id,
            "Cost ($/kg)":      s.cost_per_kg,
            "Bio-based (%)":    s.bio_pct,
            "Perf Score":       s.perf_score,
            "EcoScore™":        s.eco_score or "—",
            "Top Ingredient":   top_ing,
            "# Ingredients":    len(s.blend),
        })
    return pd.DataFrame(rows)
