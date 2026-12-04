# Open decisions before G0 (2026-12-04)

Sources: `plan.md` (open decisions), `CLAUDE.md` (input convention), `notes/model-review-2026-12-04.md`, published code in `kaschube-lab-Influence_mapping-a246dc0/`. Nothing here is logged in `decisions.md` yet; Ben chooses.

Ordered by how much each choice changes the answers to Q2 (single vs ensemble stimulation) and Q3 (long-range iso vs orthogonal columns).

## New fact found while checking
The published code is already in the folder, so S1 is unblocked. It also settles what the paper actually computed for decision 1:
- `RingModel.integrate` adds `opto` to the external input *before* the nonlinearity (`f(rW + h + opto)`).
- The linear model's `get_fp` uses `get_opto_slope`, i.e. `(1 − GW)⁻¹ (G·W_ff·inp + G·opto)`: **input inside the gain** (SI Eq. 34), not the rate injection that `CLAUDE.md` currently states.
- Minor: `get_influence` then subtracts the raw `h` (not `ρh`) at the target; only the target entry is affected.
- Published `model_params.py` uses σI/σE = 1.8 (`inh_a`), not the explorer's 1.5.

---

## 1. Optogenetic input convention
| Option | For | Against |
| --- | --- | --- |
| A. Inside the gain: δr = (1 − GW)⁻¹ G h | Matches the published code and SI Eq. 34; physically correct (opsin = current); automatic in SSN/spiking, so Phases 2–5 are consistent | Disagrees with SI Eqs. 39/67/76 text; magnitudes scale with ρ of the target |
| B. Rate injection: (1 − GW)⁻¹ GW h | Matches current `CLAUDE.md` and the reduced-model derivations | Wrong for any nonlinear model; changes contrast dependence |

Why it matters: net I-E influence under A is ≈ −hI·wEI/(wEI·wIE − wEE·wII), gain-invariant (review issue 1). That is a candidate explanation for contrast-invariant I-E data and changes what "contrast dependence" Q3 predicts. For Q2, under A the ensemble's departure from linear sum comes from gain changes at the targets, which B hides.

**Recommendation: A** as the convention for all new work; B only as a check against the paper's analytic equations. Update `CLAUDE.md`. Flag the SI text mismatch to the coauthors for the revision.

## 2. E–I tuning selectivity κ: free or data-constrained
| Option | For | Against |
| --- | --- | --- |
| A. Free, scanned | Shows the whole space of Q2/Q3 outcomes | Q3 iso vs ortho result is then a function of κ, not a prediction |
| B. Fixed from data | Sharp predictions | Ferret I-cell (PV/SST) tuning and E→I specificity are weakly constrained |
| C. Bounded scan: plausible range from literature, then pick values that fit the lab's E-E vs I-E influence by tuning similarity | Predictions with an honest error band | More runs |

Why it matters: whether distant iso-columns are net excited or suppressed (Q3) and whether within-column ensembles recruit more inhibition than distributed ones (Q2) depend mostly on κ relative to E→E specificity.

**Recommendation: C.** Report each Q2/Q3 prediction over the bounded range and mark which ones flip sign inside it.

## 3. Q3 scope: iso-orientation long-range only, or with retinotopy
| Option | For | Against |
| --- | --- | --- |
| A. Patchy iso-orientation E→E and E→I kernel, full-field gratings, no retinotopy | Isolates the orientation-specific question; cheap; matches the paper's stimuli | Cannot address surround/size effects or the retinotopic offset of 2–4 mm patches |
| B. Add a retinotopic map from the start | Realistic mm-scale geometry; stimulus size becomes a variable | Second map, more parameters, slower; the question gets wider |

**Recommendation: A for Phase 3,** keep retinotopy as the G3 decision already in the plan. Add it only if A shows effects that depend on patch distance in a way full-field gratings cannot test.

## 4. Which lab datasets are calibration targets (Ben's input needed)
Candidates in `../`: `SummaryInfluenceData*.mat`, `infl_*rates*.h5`, `tuning_*.h5`, `data/ShareData_*.mat`.

**Recommendation:** calibrate on (a) E-E and I-E influence vs distance and vs tuning similarity at two contrasts, (b) noise correlation vs distance, (c) tuning width and rates per population, (d) contrast response. Hold out I-I influence and any ensemble data as validation, not fit targets. If spontaneous imaging with a modular wavelength (~1 mm) exists, add it for Q1. Need from Ben: which recordings/animals are in and whether spontaneous data exist.

## 5. GLM pipeline validation
| Option | For | Against |
| --- | --- | --- |
| A. Skip | Saves time | The review found GLM issues (squared-error fit called Poisson, unsquared L2, double sham subtraction in d′, |d′| > 1 filtering bias) that could distort the data the model is fit to |
| B. Phase 5 only, on spiking output | Most realistic test | Late; if it shows bias, calibration from Phase 2 was off |
| C. Early cheap version: Poisson spikes from Phase 2 rate model → published `GLM/` code → compare to ground truth; repeat in Phase 5 | Catches bias before calibration; code exists | Small extra work in Phase 2 |

**Recommendation: C.** It tests whether the measured "net influence" is the quantity the model predicts, which every Q2/Q3 comparison relies on.

## 6. Simulator for spiking (Phase 4)
| Option | For | Against |
| --- | --- | --- |
| A. Brian2 + Brian2CUDA (or Brian2GeNN) | Python equations-as-code; easy custom EIF + opsin current and 2D kernels; single-GPU runs at 10⁵–10⁶ neurons | Single GPU; less suited to clusters |
| B. NEST (NEST GPU optional) | Scales on MPI clusters; built-in spatial connectivity | Custom models via NESTML; slower iteration |
| C. Custom torch (extends published `ring.py`) | One code base from rate to spiking (plan principle) | You own the correctness of the integrator and synapses |

Rate phases (1–3) stay in numpy/torch regardless, since the published code is torch.

**Recommendation: A**, decided at G0 after checking GPU access (CU Anschutz HPC/Alpine). Choose B only if networks over ~10⁶ neurons with a 5 mm sheet need a cluster.

## 7. Paper split
| Option | For | Against |
| --- | --- | --- |
| A. Plan as is: Paper A rate theory (after G2), Paper B spiking | Early output; theory stands alone | Q3 may miss Paper A if G3 slips |
| B. One paper | Single story | Months 13–16+ before anything |
| C. A = Q1 + Q2 (rate), B = Q3 + spiking + GLM validation | Each paper has a clear question; Q3 is the most data-dependent and benefits from spiking | Q1/Q2 lose the spiking confirmation |

**Recommendation: C** if G3 is not passed by month 8; otherwise A with Q3 rate results in Paper A. Decide at G2, not now.

## 8. Who leads day to day
Ben's call. Options: Ben; a lab member (student/postdoc); a Kaschube-lab collaborator; Claude sessions driving tasks with Ben reviewing at each gate. Whatever the choice, the lead should run the code weekly and own `status.md`.

## Already settled by the plan (no action)
Gains: free in Phase 1 (analytic), solved from fixed points from Phase 2 on (review issue 4).
