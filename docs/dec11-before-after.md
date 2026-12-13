# Dec 11 test runs: before and after product templates

On Dec 11, 2026 three runs through the public IntelliForm MCP connector showed that finished-product results were not products a formulator would accept. This page repeats those runs on the code before the change (commit `c99ef7c`) and after rollout steps 1–4, through the same public API endpoints the connector calls.

Inputs for runs 1 and 2: `personal_care`, `max_cost` 10, `min_bio` 80, `min_perf` 75. Run 2 also excludes PEG, Ceteareth and Steareth by name. NSGA-III runs with the API defaults (100 generations, population 50, fixed seed).

The "before" scale-up run reproduces the Dec 11 numbers exactly (0.0309 kg CO2/kg, 0.54 h to 3.71 h, 92% to 98.5% yield). Runs 1 and 2 give different blends from Dec 11, because the exact constraints sent that day aren't recorded, but they show the same problems.

## Run 1: emulsifier system (`target_function=emulsifier`)

| | Before | After | After, `exclude_ethoxylates=true` |
|---|---|---|---|
| Pareto blends | 23 | 19 | 20 |
| Blends with free oleic acid | 15 of 23 (up to 70.3%) | 0 | 0 |
| Blends with an ethoxylate | 7 of 23 | 6 of 19 | 0 |
| Recommended | Oleic acid 53.8, sucrose laurate 28.5, glyceryl laurate 15.8, Steareth-21 2.0 | Glyceryl laurate 67.9, sucrose laurate 21.0, glyceryl stearate SE 4.5, Ceteareth-20 2.3, + 5 minor | Glyceryl laurate 63.3, sucrose laurate 29.9, lecithin 5.7, polyglyceryl-6 polyricinoleate 1.1 |
| Cost / bio / perf | $4.76/kg, 96.1%, 77.1 | $6.25/kg, 95.5%, 78.6 | $6.78/kg, 96.8%, 78.7 |

Oleic acid and beeswax are now emulsifiers only when neutralized, so the notes list them as "not used". Ethoxylates still pass a bio-based limit on their own; one flag now removes all ten in the pool without a name list.

## Run 2: finished product, no `target_function`

| | Before | After, no template | After, `product_template=ow_cream` |
|---|---|---|---|
| Pareto blends | 21 | 21 | 21 |
| Blends with water | 0 | 0 | 21 (69.9–79.9%) |
| Preservative / thickener | none required | scored as missing | every blend: 0.73–0.81% / 0.20–1.56% |
| pH adjuster | not required | not required | every blend: 0.07–0.16% |
| Max D-sorbitol in a blend | 70.7% | 70.7% | 0% |
| Performance range | 74.5–85.8 | 0–40.0 (capped) | 76.2–81.3 |
| Recommended | Lauryl glucoside (and) glycerol 87.6, citric acid 5.8, + 4 minor | D-sorbitol 70.7, sodium lauroyl oat amino acids 11.1, + 6 minor | Water 78.1, caprylic/capric triglyceride 16.1, lecithin 1.51, sodium PCA 1.18, polyglyceryl-10 laurate 1.12, polyglutamic acid 0.85, caprylic acid 0.42, grapefruit seed extract 0.33, cetearyl alcohol 0.18, sclerotium gum 0.09, gluconolactone 0.08, tetrasodium EDDS 0.02 |
| Cost / bio / perf | $4.22/kg, 96.4%, 84.2 | $4.09/kg, 99.9%, 31.9 | $1.75/kg, 98.1%, 79.3 |

Without a template the optimizer still returns the same kind of blends, but they are scored as an O/W cream: every one misses required functions and is capped at 40, and the notes say so and suggest passing `product_template`. The actual Dec 11 top pick (lauryl glucoside (and) glycerol 62.6 / rhamnolipid 36.9 / sal butter 0.5, perf 83.4) meets none of the six required phases and now scores 0.

With the template, every blend has all seven required phases in range, including a pH adjuster (at least half of that phase from a real pH adjuster, not a chelator alone), and its emulsifier system is HLB-matched to its oil phase: within ±2 of the oil phase's required HLB, and at least 8, as an O/W emulsion needs. The recommended blend pairs lecithin (HLB 7) with polyglyceryl-10 laurate (HLB 14.5) for a system HLB of 10.2 against a required 11.0, and holds pH with gluconolactone.

## Run 3: scale-up (`compare_scales=true`)

kg CO2 per kg of product, US grid unless noted:

| Batch | Before: Run 2 blend | After: same blend | After: ow_cream blend, US | After: ow_cream blend, India |
|---|---|---|---|---|
| 1 kg | 0.0300 | 0.0600 | 0.0900 | 0.1600 |
| 50 kg | 0.0308 | 0.0392 | 0.0534 | 0.0988 |
| 1 t | 0.0309 | 0.0195 | 0.0347 | 0.0641 |
| 10 t | 0.0309 | 0.0169 | 0.0302 | 0.0558 |

| | Before | After: ow_cream blend |
|---|---|---|
| Steps | Charge, low-shear mix, QC | Charge, heat water phase to 70 °C, heat oil phase to 70 °C, high-shear emulsify, cool to 40 °C, add cool-down phase, cool to 30 °C, QC |
| Energy | 0.08 kWh/kg at every scale | 0.22 kWh/kg (1 kg) to 0.078 kWh/kg (10 t), from heating, shear and cooling for this composition |
| Cycle time | 0.54 h (1 kg) to 3.71 h (10 t) | 0.85 h to 5.11 h |
| Risks flagged | Mixing time | Heat transfer rate, foaming; no HLB or preservative-pH risk |

Energy per kg now falls with scale, as equipment efficiency rises, and the grid follows `production_country`. The carbon passport takes Scope 2 from this simulation.

## Spec acceptance tests

| Test | Result |
|---|---|
| Run 2 with `ow_cream`: water q.s. 60–80%, preservative 0.5–1.5%, a thickener, no phase out of range | Pass (21 of 21 blends) |
| Run 2 without a template: the old surfactant-only pick scores ≤ 40 and the notes flag missing functions | Pass (scores 0; notes list the missing phases) |
| Run 1: no free oleic acid unless a neutralizer is present | Pass |
| `exclude_ethoxylates=true` removes every ethoxylate without a name list | Pass |
| ow_cream simulation: heat, emulsify and cool steps; CO2/kg differs between lab and production and between India and US | Pass |
| Existing calls with no new parameters return the same schema | Pass: existing fields keep their names and types; new fields are added. Values change by design (capped scores, new energy). |
| Bench test: two template outputs form stable emulsions after 2 weeks at 45 °C | Not done: needs a chemist |

## Still open

- HLB matching covers `ow_cream` and `ow_lotion`. `plant_based_beverage` is also an emulsion, but the food ingredients have no HLB data yet.
- Without a template, the recommended blend is still the best-scoring incomplete one. The scores and notes say so, but the optimizer doesn't build a complete product unless a template is passed.
- The public API serves every new parameter and the template endpoints. The MCP connector's own code is not in this repo, so its tool definitions, including the new `list_product_templates` tool, still need updating where it lives.
