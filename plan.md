# Plan overview

Summary of the project plan doc (https://claude.ai/artifact/WArjsRNpf73bs7p4YA8Nof). The doc holds the full detail; if the two disagree, the doc wins and this file is updated.

## Goal
Build 2D models of ferret V1 in three stages (analytic rate, nonlinear rate with an orientation map, spiking) to answer:

| Question | A clear answer | First model that can answer it |
| --- | --- | --- |
| Q1. Can Cross-Dominance coexist with column-scale modular activity? | A parameter set meeting the five CD criteria with spontaneous correlations at ~0.8–1 mm reaching several mm, or an argument that none exists | 2D linear rate (Phase 1) |
| Q2. Ensemble stimulation within one column vs across the map? | Influence (sign, size, departure from linear sum) vs ensemble size, layout, contrast | 2D SSN rate with map (Phase 2) |
| Q3. Orientation map plus long-range connections? | Contrast dependence of influence on distant iso- vs orthogonal columns; effect on modularity | Rate + long-range kernel (Phase 3), then spiking (Phase 5) |

## Principles
- Cheap before expensive; spiking only confirms and adds what rate models cannot.
- Literature and exploration first; they decide the model spec.
- Gates change the plan, not just the schedule.
- One code base for maps, kernels and stimulation from rate models to spiking.
- Parameters judged jointly against E-E, I-E, I-I influence, noise correlations, tuning and rates.

## Phases
| Phase | Months | What | Main outputs |
| --- | --- | --- | --- |
| 0 Literature and scoping | 1–2 | Verified reading list, constraint table, code reuse | Bibliography, constraint table, model spec v0, simulator choice |
| 1 Isotropic 2D analytics | 1–3 | 2D port, CD criteria in 2D, stability at all k, modularity metrics, coexistence scan | Coexistence map, 3–5 candidate parameter sets, prediction of influence at ~1 wavelength |
| 2 Rate model with map | 3–7 | Map + tuning-dependent connectivity; three sources of modularity; SSN gains from fixed points; first ensemble experiments | Source of modularity, ensemble map v1, ρE(c), ρI(c) |
| 3 Long-range connections | 5–8 | Patchy E→E and E→I kernel on a 5 mm sheet | Q3 predictions; does long-range coupling supply modularity in a CD circuit; retinotopy decision |
| 4 Spiking build | 7–11 | EIF network, loose vs tight balance, calibration, measured gains | Calibrated network v1.0, gain table |
| 5 In-silico experiments | 10–14 | Q1–Q3 suites with paired-noise ground truth; whole-I ISN test | Figure set per question, predictions |
| 6 Synthesis | 13–16 | Papers and experimental proposals | Paper A (theory, after G2), Paper B (spiking), code release |

## Two-layer track (added 2026-12-05)
Cell-level L4 → L2/3 rate network to separate tuning (feedforward), functional coupling (shared L4 input, specific E–E) and influence (L2/3 recurrence and gains). Opto in L2/3 only. Long-range L2/3 connectivity (T7) is scanned over form, strength, extent and E→E vs E→I ratio, since none is known. Stages T0–T8, each adding one component; decision points D1–D15 for Ben. Each stage runs in its own thread (Ben, 2026-12-07). Full plan: `notes/two-layer-plan-2026-12-05.md`. Sits in Phase 2 (rate model with map); runs ahead of G1 as exploration, like E1–E5 and S4c.

## Decision gates
| Gate | Month | Pass criteria | If it fails |
| --- | --- | --- | --- |
| G0 Scope fixed | 2 | Constraint table, model spec v0 agreed, simulator chosen | Extend Phase 0 by at most a month |
| G1 Coexistence known | 3 | Coexistence map; a CD + modular set, or an argument none exists | Refocus on inherited or map-tied modularity and a LELI-to-CD developmental story |
| G2 Rate-model results | 7 | Modularity source found; ensemble map v1; ρI(c) rises and crosses ρI* | Revisit nonlinearity or E–I tuning selectivity before spiking |
| G3 Long-range verdict | 8 | Stable long-range model; Q3 predictions; retinotopy decided | Long-range only in spiking v2 |
| G4 Spiking calibrated | 11 | 6 of 7 calibration targets, measured gains in the predicted regime | Publish Paper A on rate results; fix neuron model or scaling |
| G5 Experiments complete | 14 | Q1, Q2 suites with ground truth; Q3 at least single-cell | Prioritize Q1, Q2; Q3 spiking to follow-up |

## Open decisions (settle by G0)
Who leads day to day; simulator (leaning Brian2CUDA on the lab GPU workstation, see decisions.md; confirm at G0); paper split. (Settled 2026-12-04, see `decisions.md`: input convention, κ, Q3 scope, no GLM, no data fitting.)
