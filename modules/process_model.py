"""
modules/process_model.py
Composition-aware process model for the Manufacturing Digital Twin.

Energy, step times and risks come from the blend and the vessel, not from
batch size alone:

  * Heating:  mass x Cp x dT per phase, to a process temperature set by the
              highest-melting ingredient that must be melted.
  * Heating / cooling time: lumped jacket heat transfer, t = m Cp / (U A) ln(...).
              Jacket area per kg falls as the vessel grows, so cool-down
              takes longer at production scale; thickened batches transfer
              heat worse still.
  * Shear:    rotor-stator power at constant tip speed (P = Np rho v^3 D^2 / pi^3),
              run for a time that grows with the vessel diameter.
  * CO2:      total energy x grid factor of the production country.

Equipment efficiency improves with scale (hot plates and small motors waste
more than jacketed vessels and large drives), which is why per-kg energy
differs between lab and production.

Ingredient process data (melt point, Cp, HLB, required HLB, heat limit,
shear sensitivity, preservative pH limit) come from
data/ingredient_process_props.csv; anything missing falls back to a
role-based default, and the result lists what was defaulted.

This is a transparent first-pass model, not a validated process simulator.
Every constant below is a typical value meant to be replaced by plant data.
"""
from __future__ import annotations

import math
import os
from dataclasses import dataclass, field
from functools import lru_cache
from typing import Dict, List, Optional, Tuple

import pandas as pd

from modules.product_templates import WATER, classify_role

PROPS_PATH = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))),
                          "data", "ingredient_process_props.csv")

AMBIENT_C = 20.0
HEATING_MEDIUM_C = 95.0     # hot water / low-pressure steam jacket
COOLANT_C = 15.0            # cooling tower / chilled water
END_TEMP_C = 30.0           # discharge temperature
COOLDOWN_ADD_C = 40.0       # default addition temperature for heat-sensitive ingredients
DENSITY = 1000.0            # kg/m3, close enough for aqueous products
U_JACKET = 400.0            # W/m2K, water-like batch in a jacketed vessel
TIP_SPEED = 20.0            # m/s, rotor-stator homogenizer
POWER_NUMBER = 2.0          # rotor-stator
ROTOR_TO_VESSEL = 0.15      # rotor diameter / vessel diameter

# Equipment efficiency by scale tier
HEAT_EFF = {"lab": 0.45, "bench": 0.60, "pilot": 0.78, "production": 0.88}
MOTOR_EFF = {"lab": 0.55, "bench": 0.70, "pilot": 0.85, "production": 0.93}
CHILLER_COP = {"lab": 2.0, "bench": 2.5, "pilot": 3.5, "production": 4.5}
MIN_STIRRER_KW = {"lab": 0.03, "bench": 0.1, "pilot": 0.5, "production": 0.0}
FIXED_KWH = {"lab": 0.05, "bench": 0.3, "pilot": 2.0, "production": 10.0}   # CIP, transfer
TRANSFER_KWH_PER_KG = 0.002

DEFAULT_CP = {"water": 4.18, "humectant": 2.4, "oil": 2.0, "emulsifier": 2.0,
              "thickener": 1.8, "surfactant": 2.5, "secondary_surfactant": 2.5}
DEFAULT_REQUIRED_HLB = 7.0          # typical vegetable oil, O/W
PRESERVATIVE_PH_MARGIN = 0.3        # target pH this close to a preservative's limit is flagged
DEFAULT_HEAT_LIMIT = {"active": 40.0, "fragrance": 40.0}

# Roles by phase in a hot process
OIL_PHASE_ROLES = {"oil", "emulsifier"}
COOLDOWN_ROLES = {"active", "fragrance", "ph_adjuster"}

# Country / region -> carbon_passport.GRID_FACTORS key
EU_COUNTRIES = {
    "austria", "belgium", "bulgaria", "croatia", "cyprus", "czechia", "czech republic",
    "denmark", "estonia", "finland", "france", "germany", "greece", "hungary", "ireland",
    "italy", "latvia", "lithuania", "luxembourg", "malta", "netherlands", "poland",
    "portugal", "romania", "slovakia", "slovenia", "spain", "sweden", "eu",
}
COUNTRY_TO_GRID = {
    "us": "US", "usa": "US", "united states": "US", "united states of america": "US",
    "uk": "UK", "united kingdom": "UK", "gb": "UK", "great britain": "UK",
    "china": "China", "cn": "China", "india": "India", "in": "India",
}


def grid_region_for(country: Optional[str], fallback: str = "US") -> str:
    if not country:
        return fallback
    c = str(country).strip().lower()
    if c in COUNTRY_TO_GRID:
        return COUNTRY_TO_GRID[c]
    if c in EU_COUNTRIES:
        return "EU"
    return "Global"


# ── Ingredient data ───────────────────────────────────────────────────────────

@lru_cache(maxsize=1)
def _props_table() -> pd.DataFrame:
    if not os.path.exists(PROPS_PATH):
        return pd.DataFrame(columns=["Ingredient"]).set_index("Ingredient")
    return pd.read_csv(PROPS_PATH).drop_duplicates("Ingredient").set_index("Ingredient")


def _num(v) -> Optional[float]:
    try:
        f = float(v)
        return None if math.isnan(f) else f
    except (TypeError, ValueError):
        return None


@dataclass
class IngredientProps:
    name: str
    pct: float
    role: str
    melt_point_C: Optional[float]
    cp: float
    hlb: Optional[float]
    required_hlb: Optional[float]
    heat_limit_C: Optional[float]
    shear_sensitive: bool
    effective_ph_max: Optional[float]
    defaulted: List[str] = field(default_factory=list)


def ingredient_props(blend: Dict[str, float], db: pd.DataFrame) -> List[IngredientProps]:
    table = _props_table()
    idx = db.drop_duplicates("Ingredient").set_index("Ingredient") if len(db) else db
    out = []
    for name, pct in blend.items():
        if pct <= 0:
            continue
        if name == WATER:
            role = "water"
        elif name in idx.index:
            row = idx.loc[name]
            role = classify_role(name, row.get("Primary_Function", row.get("Function", "")),
                                 row.get("Secondary_Function", ""), row.get("Vertical"))
        else:
            role = "other"
        p = table.loc[name] if name in table.index else {}
        get = (lambda k: _num(p.get(k))) if len(p) else (lambda k: None)
        defaulted = []
        cp = get("Cp_kJ_kgK")
        if cp is None:
            cp = DEFAULT_CP.get(role, 2.0)
            if role != "water":
                defaulted.append("Cp")
        heat_limit = get("Heat_Limit_C")
        if heat_limit is None and role in DEFAULT_HEAT_LIMIT:
            heat_limit = DEFAULT_HEAT_LIMIT[role]
            defaulted.append("heat limit")
        req_hlb = get("Required_HLB")
        is_lipid = role == "oil" or (role == "thickener" and (get("Melt_Point_C") or 0) > 25
                                     and get("Required_HLB") is not None)
        if req_hlb is None and role == "oil":
            req_hlb = DEFAULT_REQUIRED_HLB
            defaulted.append("required HLB")
        shear = str(p.get("Shear_Sensitive", "")).strip().lower() == "true" if len(p) else False
        out.append(IngredientProps(
            name=name, pct=float(pct), role=role,
            melt_point_C=get("Melt_Point_C"), cp=cp,
            hlb=get("HLB"), required_hlb=req_hlb if is_lipid or role == "oil" else None,
            heat_limit_C=heat_limit, shear_sensitive=shear,
            effective_ph_max=get("Effective_pH_Max"), defaulted=defaulted,
        ))
    return out


# ── Vessel physics ────────────────────────────────────────────────────────────

def _vessel(batch_kg: float) -> Tuple[float, float]:
    """(vessel diameter m, jacketed area m2) for a vessel with H = 1.2 D, filled."""
    v = max(batch_kg, 0.01) / DENSITY
    d = (4 * v / (math.pi * 1.2)) ** (1 / 3)
    area = math.pi * d * 1.2 * d + math.pi * d * d / 4
    return d, area


def _transfer_minutes(mass_kg: float, cp_kj: float, area: float, u: float,
                      t_start: float, t_end: float, t_medium: float) -> float:
    """Lumped heat-transfer time between two temperatures against a jacket medium."""
    if abs(t_end - t_start) < 0.5:
        return 0.0
    # Works for heating (medium above both temperatures) and cooling (below both)
    den = t_medium - t_end
    if den == 0:
        return 0.0
    ratio = (t_medium - t_start) / den
    if ratio <= 1.0:
        return 0.0   # medium cannot reach t_end
    return mass_kg * cp_kj * 1000 / (u * area) * math.log(ratio) / 60.0


# ── Model result ─────────────────────────────────────────────────────────────

@dataclass
class ModelStep:
    name: str
    duration_min: float
    temperature_C: float
    ccp: bool
    notes: str
    energy_kwh: float
    parallel: bool = False    # runs alongside the previous step (separate vessel)


@dataclass
class ModelRisk:
    factor: str
    level: str
    mitigation: str


@dataclass
class ProcessModel:
    process: str
    process_temperature_C: float
    steps: List[ModelStep]
    risks: List[ModelRisk]
    energy_kwh: float
    notes: List[str]
    defaulted: List[str]


def _weighted(items: List[IngredientProps], attr: str) -> Optional[float]:
    vals = [(i.pct, getattr(i, attr)) for i in items if getattr(i, attr) is not None]
    tot = sum(p for p, _ in vals)
    return sum(p * v for p, v in vals) / tot if tot else None


def hlb_balance(props: List[IngredientProps]) -> Tuple[Optional[float], Optional[float]]:
    """(emulsifier system HLB, oil phase required HLB), each weight-averaged;
    None where the blend has no data for it."""
    emuls = [i for i in props if i.role == "emulsifier"]
    lipids = [i for i in props if i.required_hlb is not None]
    return _weighted(emuls, "hlb"), _weighted(lipids, "required_hlb")


def build_process(
    blend: Dict[str, float],
    db: pd.DataFrame,
    process: str,
    batch_kg: float,
    tier: str,
    target_ph: Optional[float] = None,
) -> ProcessModel:
    """Composition-aware steps, energy and risks for emulsification or blending."""
    props = ingredient_props(blend, db)
    total_pct = sum(i.pct for i in props) or 100.0
    mass = lambda items: batch_kg * sum(i.pct for i in items) / total_pct
    cp_of = lambda items: (sum(i.pct * i.cp for i in items) / sum(i.pct for i in items)) if items else 2.0

    d_vessel, area = _vessel(batch_kg)
    heat_eff, motor_eff = HEAT_EFF[tier], MOTOR_EFF[tier]
    cop, min_kw = CHILLER_COP[tier], MIN_STIRRER_KW[tier]
    scale = min(max((batch_kg / 50.0) ** (1 / 3), 0.3), 6.0)   # ~ vessel diameter ratio
    notes: List[str] = []
    risks: List[ModelRisk] = []

    # ── Melt requirement and process temperature ─────────────────────────────
    solids = [i for i in props if (i.melt_point_C or 0) > 25]
    max_mp = max((i.melt_point_C for i in solids), default=None)
    if process == "emulsification":
        t_proc = min(max(max_mp + 10, 70.0), 85.0) if max_mp is not None else 45.0
        if max_mp is None:
            notes.append("No solid lipids or emulsifiers: warm process at 45 °C, no melt step.")
        else:
            top = max(solids, key=lambda i: i.melt_point_C)
            notes.append(f"Process temperature {t_proc:.0f} °C: {top.name} melts at {top.melt_point_C:.0f} °C.")
    else:
        t_proc = min(max_mp + 5, 85.0) if max_mp is not None else AMBIENT_C
        if max_mp is not None:
            top = max(solids, key=lambda i: i.melt_point_C)
            notes.append(f"Batch heated to {t_proc:.0f} °C to melt / dissolve {top.name}.")
    hot = t_proc > AMBIENT_C + 5

    # ── Phase assignment ─────────────────────────────────────────────────────
    def heat_ok(i: IngredientProps) -> bool:
        return i.heat_limit_C is None or i.heat_limit_C >= t_proc

    cooldown = [i for i in props if hot and (not heat_ok(i) or i.role in COOLDOWN_ROLES)
                and (i.melt_point_C or 0) <= COOLDOWN_ADD_C]
    if process == "emulsification":
        oil = [i for i in props if i not in cooldown and (
            i.role in OIL_PHASE_ROLES or (i.role == "thickener" and (i.melt_point_C or 0) > 25)
            or (i.role == "active" and (i.melt_point_C or 0) > COOLDOWN_ADD_C))]
    else:
        oil = []
    aqueous = [i for i in props if i not in cooldown and i not in oil]

    # Heat damage: heat-sensitive ingredients that have to go in hot
    for i in props:
        if hot and not heat_ok(i) and i not in cooldown:
            risks.append(ModelRisk(
                "Heat damage to heat-sensitive ingredient", "High",
                f"{i.name} (limit {i.heat_limit_C:.0f} °C) must be melted or emulsified with the "
                f"{'oil' if i in oil else 'water'} phase at {t_proc:.0f} °C. Use a lower-melting grade, "
                f"a pre-solubilized form, or a cold-process emulsifier."))
    add_temp = min([COOLDOWN_ADD_C] + [i.heat_limit_C for i in cooldown if i.heat_limit_C])

    # ── Viscosity build-up (thickeners) ──────────────────────────────────────
    polymer_pct = sum(i.pct for i in props if i.role == "thickener" and (i.melt_point_C or 0) <= 25)
    fatty_pct = sum(i.pct for i in props if i.role == "thickener" and (i.melt_point_C or 0) > 25)
    visc_index = polymer_pct / 0.5 + fatty_pct / 3.0
    u_cool = U_JACKET / (1 + 0.5 * visc_index)

    steps: List[ModelStep] = []

    def stir_kwh(minutes: float) -> float:
        kw = max(0.3 * batch_kg / DENSITY, min_kw)       # anchor stirrer ~0.3 kW/m3
        return kw * minutes / 60.0 / motor_eff

    charge_min = 10.0 * min(scale, 1.5) + 5.0
    steps.append(ModelStep("Charge raw materials", round(charge_min, 1), AMBIENT_C, False,
                           "Weigh and verify each ingredient against its COA", 0.0))

    # ── Heating ──────────────────────────────────────────────────────────────
    if hot:
        for label, items in (("aqueous", aqueous), ("oil", oil)):
            if not items:
                continue
            m, cp = mass(items), cp_of(items)
            if m <= 0:
                continue
            frac = m / batch_kg
            minutes = _transfer_minutes(m, cp, area * max(frac, 0.15), U_JACKET, AMBIENT_C, t_proc, HEATING_MEDIUM_C)
            kwh = m * cp * (t_proc - AMBIENT_C) / 3600.0 / heat_eff + stir_kwh(minutes)
            names = ", ".join(i.name for i in sorted(items, key=lambda x: -x.pct)[:3])
            parallel = label == "oil" and bool(aqueous)
            steps.append(ModelStep(
                f"Heat {label} phase to {t_proc:.0f} °C", round(minutes, 1), t_proc, label == "oil",
                f"{m:,.1f} kg (Cp {cp:.2f} kJ/kg·K), e.g. {names}"
                + ("; separate vessel, in parallel with the aqueous phase" if parallel else ""),
                round(kwh, 3), parallel=parallel))

    # ── Emulsify / mix ───────────────────────────────────────────────────────
    if process == "emulsification":
        rotor_d = ROTOR_TO_VESSEL * d_vessel
        power_kw = POWER_NUMBER * DENSITY * TIP_SPEED ** 3 * rotor_d ** 2 / math.pi ** 3 / 1000.0
        minutes = min(max(10.0 * scale, 3.0), 60.0)
        kwh = power_kw * minutes / 60.0 / motor_eff
        steps.append(ModelStep(
            "High-shear emulsification", round(minutes, 1), t_proc, True,
            f"Rotor-stator at {TIP_SPEED:.0f} m/s tip speed, ~{power_kw:,.2f} kW; add oil phase to water phase",
            round(kwh, 3)))
        for i in props:
            if i.shear_sensitive and i not in cooldown:
                risks.append(ModelRisk(
                    "Shear-sensitive ingredient in the homogenizer", "Medium",
                    f"{i.name} degrades under high shear. Disperse it after homogenization "
                    f"with low-shear mixing."))
    else:
        minutes = min(max(30.0 * scale, 10.0), 120.0)
        steps.append(ModelStep(
            "Low-shear mixing", round(minutes, 1), t_proc if hot else AMBIENT_C + 5, True,
            "Mix until homogeneous; hydrate thickener fully before adjusting viscosity"
            if any(i.role == "thickener" for i in props) else "Mix until homogeneous",
            round(stir_kwh(minutes), 3)))

    # ── Cooling ──────────────────────────────────────────────────────────────
    if hot:
        cp_all = cp_of([i for i in props if i not in cooldown]) if props else 4.0
        m_hot = mass([i for i in props if i not in cooldown])
        target = add_temp if cooldown else END_TEMP_C
        minutes = _transfer_minutes(m_hot, cp_all, area, u_cool, t_proc, target, COOLANT_C)
        kwh = m_hot * cp_all * (t_proc - target) / 3600.0 / cop + stir_kwh(minutes)
        steps.append(ModelStep(
            f"Controlled cooling to {target:.0f} °C", round(minutes, 1), target, True,
            "Low-shear sweep mixing" + (f"; viscosity slows heat transfer (U ≈ {u_cool:.0f} W/m²·K)"
                                         if visc_index > 0.5 else ""),
            round(kwh, 3)))
        if cooldown:
            names = ", ".join(i.name for i in cooldown)
            add_min = 10.0 + 5.0 * min(scale, 2.0)
            steps.append(ModelStep(
                f"Add cool-down phase at ≤ {add_temp:.0f} °C", round(add_min, 1), add_temp, True,
                names, round(stir_kwh(add_min), 3)))
            if target > END_TEMP_C + 0.5:
                minutes = _transfer_minutes(batch_kg, cp_all, area, u_cool, target, END_TEMP_C, COOLANT_C)
                kwh = batch_kg * cp_all * (target - END_TEMP_C) / 3600.0 / cop + stir_kwh(minutes)
                steps.append(ModelStep(f"Cool to {END_TEMP_C:.0f} °C for discharge", round(minutes, 1),
                                       END_TEMP_C, False, "Low-shear mixing", round(kwh, 3)))
    elif cooldown:
        steps.append(ModelStep("Add actives / fragrance", 10.0, AMBIENT_C, True,
                               ", ".join(i.name for i in cooldown), round(stir_kwh(10.0), 3)))

    qc_min = 20.0
    steps.append(ModelStep("QC sampling & hold", qc_min, END_TEMP_C if hot else AMBIENT_C, True,
                           "Check pH, viscosity and appearance" +
                           (", droplet size" if process == "emulsification" else "") + " before discharge",
                           round(stir_kwh(qc_min) * 0.3, 3)))

    fixed = FIXED_KWH[tier] + TRANSFER_KWH_PER_KG * batch_kg
    energy = sum(s.energy_kwh for s in steps) + fixed
    notes.append(f"Includes {fixed:,.2f} kWh fixed transfer / CIP energy. "
                 f"Equipment efficiency at {tier} scale: heating {heat_eff:.0%}, motors {motor_eff:.0%}, "
                 f"chiller COP {cop:g}. Heating assumed electric.")

    # ── Scale-dependent risk: viscosity vs heat transfer ─────────────────────
    if tier in ("pilot", "production") and visc_index > 1:
        level = "High" if visc_index > 2 and tier == "production" else "Medium"
        risks.append(ModelRisk(
            "Viscosity build-up limits heat transfer", level,
            f"Thickeners ({polymer_pct:.1f}% polymer, {fatty_pct:.1f}% fatty alcohol/acid) cut jacket "
            f"heat transfer to ~{u_cool:.0f} W/m²·K; cool-down at this scale is slow. Add thickener "
            f"after the main cool-down, use a scraped-surface agitator, or cool in-line."))

    # ── Emulsion: HLB match ──────────────────────────────────────────────────
    if process == "emulsification":
        emuls = [i for i in props if i.role == "emulsifier"]
        hlb, req = hlb_balance(props)
        if emuls and hlb is None:
            notes.append("No HLB data for the emulsifiers in this blend; HLB match not checked.")
        elif emuls and req is not None:
            gap = hlb - req
            notes.append(f"Emulsifier HLB {hlb:.1f} vs oil-phase required HLB {req:.1f}.")
            if abs(gap) > 2:
                risks.append(ModelRisk(
                    "Emulsion instability (HLB mismatch)", "High" if abs(gap) > 4 else "Medium",
                    f"Emulsifier system HLB {hlb:.1f} vs oil phase required HLB {req:.1f}. "
                    + ("Add a higher-HLB emulsifier" if gap < 0 else "Add a lower-HLB co-emulsifier")
                    + " to close the gap, then confirm with a centrifuge and 45 °C stability check."))

    # ── Preservative effectiveness at final pH ───────────────────────────────
    ph_dependent = [i for i in props if i.role in ("preservative", "booster") and i.effective_ph_max]
    if ph_dependent:
        has_ph = any(i.role == "ph_adjuster" for i in props)
        for i in ph_dependent:
            if target_ph is None:
                continue
            if target_ph > i.effective_ph_max:
                risks.append(ModelRisk(
                    "Preservative ineffective at final pH", "High",
                    f"{i.name} works only up to pH {i.effective_ph_max:g}; target pH is {target_ph:g}. "
                    f"Lower the pH or switch to a pH-independent preservative."))
            elif target_ph > i.effective_ph_max - PRESERVATIVE_PH_MARGIN:
                risks.append(ModelRisk(
                    "Preservative at the edge of its pH range", "Medium",
                    f"{i.name} works up to pH {i.effective_ph_max:g}; target pH {target_ph:g} leaves little "
                    f"margin. Hold pH with a buffer and run a challenge test (ISO 11930)."))
        if not has_ph:
            risks.append(ModelRisk(
                "No pH adjuster for a pH-dependent preservative", "Medium",
                f"{', '.join(i.name for i in ph_dependent)} need(s) a controlled acidic pH, but the "
                f"blend has no pH adjuster or buffer."))

    defaulted = sorted({f"{i.name}: {', '.join(i.defaulted)}" for i in props if i.defaulted})
    return ProcessModel(process=process, process_temperature_C=round(t_proc, 1), steps=steps,
                        risks=risks, energy_kwh=energy, notes=notes, defaulted=defaulted)
