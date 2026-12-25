# Finished-product templates

A product template says which phases a finished product must have and the weight-% range of each. With a template, the Pareto optimizer picks ingredients and ratios only inside those phases, so every blend it returns is a complete product, not a concentrate of whichever ingredients score best.

Templates live in `modules/product_templates.py`. Their ranges are starting values for review by a formulator, not validated limits.

## How it works

**Roles.** Each ingredient gets one role (oil, emulsifier, preservative, solvent, filler, pigment, …) from its `Primary_Function` and `Secondary_Function` columns. Personal care and the other verticals use separate rule tables (`classify_role(name, primary, secondary, vertical)`).

**Phases.** A phase lists the roles it accepts, a min/max weight %, whether it is required, and how many ingredients it may hold. Phases can also filter by ingredient name (`include_name_patterns`, `exclude_name_patterns`); for example, the tablet filler excludes oils.

**q.s. phase.** One phase fills the blend to 100%. For water-based products it is plain water. For others it is filled from real ingredients: the solvent of an EC, the filler of a tablet, the base of an ointment. Its range is a hard constraint like every other phase.

**Basis.** Cost includes water. Bio-based % and performance are reported on the non-water basis, since water carries no carbon and no performance of its own.

## HLB matching for O/W emulsions

`ow_cream`, `ow_lotion` and `plant_based_beverage` set `hlb_match`. Every blend's emulsifier system HLB (weight-averaged over its emulsifiers) must be within ±2 of the oil phase's required HLB (weight-averaged over its oils and fatty lipids). It must also be at least 8 for the creams, since below that an emulsifier system favours a water-in-oil emulsion, and at least 7 for the beverage, where proteins co-emulsify. The beverage's oil phase is optional, so a blend without oil is not matched.

HLB and required-HLB values come from `data/ingredient_process_props.csv`, the same data the manufacturing simulation checks, so a template blend does not get an HLB-mismatch risk. Oils without a required-HLB value default to 7. Among food oils, the fatty acids and the MCT blend have values (15–16 and 11, by analogy with the tabulated personal-care fatty acids and MCT); encapsulated omega-3 and plant sterol esters still use the default. Emulsifiers without an HLB value (sodium caseinate, quillaja, yucca, OSA starch) are left out of these templates. The run's notes give the recommended blend's two values.

## pH adjuster in the O/W cream

`ow_cream` requires a pH adjuster phase (0.05–0.5%), at least half of it from a real pH adjuster rather than a chelator alone, so the blend can hold the pH (target 5.5) that pH-dependent preservatives need. Other templates keep it optional.

In any template with a target pH, preservatives that work only up to within 0.3 of that pH are left out (at pH 5.5: sodium benzoate and levulinic acid), the same margin at which the manufacturing simulation flags them. The run's notes list them.

## Completeness scoring

Every finished-product run returns, per solution:

- `phase_breakdown`: `{phase: {ingredient: wt%}}`
- `function_coverage`: `{phase: {functions, pct, min_pct, max_pct, required, status}}`, where status is `met`, `unmet`, `over_max` or `optional`

Performance is scaled by the share of required phases that are met. A water-based product missing water or a preservative is capped at 40.

**Without a template**, blends are scored against the vertical's default template (marked below), and the notes say which functions the recommended blend is missing. A `target_function` run (a functional system such as an emulsifier blend) is not scored this way.

## Templates

| Vertical | Template | Product | q.s. phase (wt %) | Other required phases (wt %) | Process |
|---|---|---|---|---|---|
| personal_care | `ow_cream` (default) | O/W cream | Water 60–80 | Humectant 2–8, Oil 8–25, Emulsifier 2–7, Thickener / stabilizer 0.2–3, Preservative 0.5–1.5, pH adjuster 0.05–0.5 | emulsification |
| personal_care | `ow_lotion` | O/W lotion | Water 70–88 | Humectant 2–6, Oil 3–12, Emulsifier 1.5–4, Thickener / stabilizer 0.1–1.5, Preservative 0.5–1.5 | emulsification |
| personal_care | `sulfate_free_shampoo` | Sulfate-free shampoo | Water 65–85 | Primary surfactant 6–14, Secondary surfactant 2–6, Thickener 0.2–2, Preservative 0.5–1.5 | blending |
| industrial | `hd_degreaser` (default) | Heavy-duty aqueous degreaser | Water 55–90 | Surfactants 3–12, Solvent / coupler 3–15, Builder 1–8, Chelator 0.5–3 | blending |
| industrial | `hard_surface_cleaner` | Hard-surface cleaner (ready to use) | Water 85–98 | Surfactants 1–6, Solvent / coupler 0.5–6, Chelator 0.1–1, Preservative 0.02–0.3 | blending |
| industrial | `solvent_degreaser` | Solvent degreaser (non-aqueous) | Solvent 75–98 | Surfactant / emulsifier 1–15 | blending |
| fabric_laundry | `laundry_liquid` (default) | Liquid laundry detergent | Water 45–80 | Surfactants 8–25, Builder 0.5–5, Chelator 0.2–2, Enzymes 0.2–2, Anti-redeposition 0.2–2 | blending |
| fabric_laundry | `fabric_softener` | Fabric softener (rinse-added) | Water 80–95 | Softener 3–15, Fragrance 0.2–1.5 | blending |
| fabric_laundry | `laundry_powder` | Powder laundry detergent | Builder / filler 30–80 | Surfactants 8–25, Enzymes 0.3–2, Anti-redeposition 0.5–3 | blending |
| agricultural | `ag_ec` (default) | Emulsifiable concentrate (EC) | Solvent / carrier oil 40–85 | Active 5–45, Emulsifiers 5–15 | blending |
| agricultural | `ag_oil_adjuvant` | Oil adjuvant (crop oil / MSO type) | Oil 75–92 | Surfactant / emulsifier 8–25 | blending |
| agricultural | `ag_sl_biostimulant` | Soluble liquid biostimulant (SL) | Water 50–95 | Biostimulant / nutrients 5–45 | blending |
| paint_coatings | `latex_paint_interior` (default) | Interior latex wall paint | Water 20–45 | Binder 15–35, White pigment 5–25, Extender 5–30, Dispersant 0.2–1.5, Thickener 0.2–2, Defoamer 0.1–0.5, In-can biocide 0.05–0.3 | blending |
| paint_coatings | `alkyd_enamel` | Solventborne alkyd enamel | Solvent 20–45 | Binder 30–60, Drier 0.1–1.5 | blending |
| paint_coatings | `wb_clear_coat` | Waterborne clear wood coating | Water 35–65 | Binder 25–55, Coalescent 1–6, Defoamer 0.1–0.5, In-can biocide 0.05–0.3 | blending |
| pharmaceutical | `ir_tablet` (default) | Immediate-release tablet (direct compression) | Filler 40–90 | Active 1–40, Disintegrant 2–8, Lubricant 0.25–2 | direct_compression |
| pharmaceutical | `oral_syrup` | Oral syrup | Water 30–80 | Sweetener / vehicle 10–60, Active 0.1–10, Preservative 0.05–0.3 | blending |
| pharmaceutical | `topical_ointment` | Topical ointment | Ointment base 70–98 | Active 0.1–10 | blending |
| food | `plant_based_beverage` (default) | Plant-based beverage (UHT) | Water 82–95 | Protein 1–5, Emulsifier 0.05–0.5, Stabilizer 0.02–0.4 | emulsification |
| food | `flavored_water_beverage` | Flavored water beverage | Water 85–98 | Acidulant 0.05–0.5, Preservative 0.01–0.1, Flavor 0.02–0.5 | blending |
| food | `bakery_improver` | Bread improver premix | Carrier 40–90 | Enzymes 0.05–3, Emulsifier / dough conditioner 5–30 | blending |

When `manufacturing_process` is omitted, the simulator takes the template's process.

Some templates exclude ingredients by name across every phase: `sulfate_free_shampoo` excludes sulfates, `oral_syrup` excludes solvents and preservatives unsuitable for oral use, and `plant_based_beverage` excludes dairy, egg, gelatin and encapsulated omega-3 (usually fish oil). The run's notes list what was excluded.

## API and MCP connector

All changes are additive: a call without the new parameters returns the same schema as before.

| MCP tool | Public API | Change |
|---|---|---|
| `find_pareto_formulations` | `POST /api/v1/optimize/pareto` | Optional `product_template` and `exclude_ethoxylates`. Each solution gains `function_coverage` and `phase_breakdown`; the result gains `product_template`. `product_template` cannot be combined with `target_function`. |
| `list_verticals` | `GET /api/v1/verticals?include_templates=true` | Returns `{vertical, product_templates, default_template}` per vertical. Without the flag it returns the plain list as before. |
| `list_product_templates` (new) | `GET /api/v1/product-templates[?vertical=]`, `GET /api/v1/product-templates/{name}` | Phase ranges for each template, so agents can explain or adjust them. |
| `simulate_manufacturing` | `POST /api/v1/digital-twin/simulate` | Optional `product_template`, `production_country` and `target_ph`. Output gains per-step `energy_kwh`, `energy_kwh_per_kg`, `process_temperature_C`, `grid_region`, `grid_factor_kgco2_per_kwh` and `composition_aware`. |
| `generate_carbon_passport` | `POST /api/v1/export/carbon-passport` | Optional `manufacturing_process`, `product_template` and `production_country`. Scope 2 uses the simulated energy, not a per-kg constant, so the numbers change. |

Example:

```bash
curl -s -X POST "$API/api/v1/optimize/pareto" -H 'Content-Type: application/json' \
  -d '{"vertical": "personal_care", "product_template": "ow_cream", "exclude_ethoxylates": true,
       "constraints": {"max_cost": 10, "min_bio": 80, "min_perf": 75}}'
```

## When no blend fits

If a template run finds no blend that meets the bio-based and performance minimums, the error reports the best values the ingredient pool can reach, so you know what to relax. At the vertical default targets this happens for:

- `latex_paint_interior`: the paint default needs 60% bio-based; titanium dioxide has none, so the pool reaches about 53%.
- `ow_lotion`: with HLB matching, the pool reaches performance 80.8, just under the personal-care default of 82. (`ow_cream` still finds blends at the defaults, but not once PEG, Ceteareth and Steareth are also excluded.)

## Known limits

- `direct_compression` (tablets) uses the older fixed energy estimate, not the composition-aware model.
- Latex paint is simulated as blending, not high-speed pigment dispersion.
- The agricultural data has no dispersants or thickeners, so there is no suspension concentrate (SC) template yet.
- Winning blends reflect the database's performance scores, which can favor unusual choices (for example thymol as a tablet active). Treat every result as a starting point for bench work.

## Reproducible results

NSGA-III runs with a fixed seed, but its results also depend on the pymoo, numpy, scipy and pandas versions and on the machine. `constraints.txt` pins the libraries, and both requirements files and the Render build use it. On one machine, the same request then gives the same blends on Python 3.9 and 3.11. Results can still differ between machines, such as macOS on ARM and Render's Linux on x86. Every blend still meets the template and the constraints; what differs is which ones the optimizer finds.

The O/W cream request below (max $10/kg, at least 80% bio-based, no ethoxylates) shows both effects:

| Where | Libraries | Blends | Recommended cream |
|---|---|---|---|
| macOS ARM | pinned | 22 | $3.00/kg, performance 80.0 |
| macOS ARM | unpinned (pymoo 0.6.2, numpy 2.4.6, pandas 3.1.2) | 23 | $2.36/kg, performance 79.3 |
| Render, Linux x86 | pinned | 25 | $4.15/kg, performance 80.2 |

Send the limits inside `constraints` (`{"constraints": {"max_cost": 10, "min_bio": 80, "min_perf": 0}}`) or at the top level (`{"max_cost": 10, "min_bio": 80, "min_perf": 0}`); both work on the Pareto, Bayesian and MOBO endpoints. A limit given in both places with different values is rejected with a 422. On the Pareto endpoint, limits you leave out are open (no cost cap, `min_bio` 0, `min_perf` 0), so the frontier covers the whole trade-off. On the Bayesian and MOBO endpoints they take the vertical's defaults.

When you upgrade these libraries, change them together in `constraints.txt` and rerun the Dec 11 comparison, since recommended blends will change.

See [dec11-before-after.md](dec11-before-after.md) for the Dec 11 test runs repeated on this code.
