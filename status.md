# Status

Last updated: 2026-12-07 (two-layer T0)

## Scope
Theoretical predictions and model exploration only: no data fitting, no GLM (decisions.md, 2026-12-04).

## Current phase
Phase 0 (literature and scoping), before gate G0; Phase 1 analytics (S4–S6) done ahead of G0. Next: S3 (pin σE in µm: S6 shows it decides Q1), S6b (gain trajectories), then S7 (G1).

## Done
- 2026-12-07: E6. Ensembles on the cell-level ring (`src/e6_ensembles_cell_ring.py`, `e6_plots.py`, `e6_nonlinear_check.py`, `notes/e6-ensembles-cell-ring-2026-12-07.md`): size × density × target similarity/coupling vs non-target influence by distance, similarity and coupling to the ensemble, low and high gain, scenarios A/B/C. Influence scales with n, dispersing by 8σE cuts the peak 2.5–3.7×, feature specificity (iso vs ortho) is 6× at high gain and 1.6× at low, only specific E→E coupling makes influence follow functional coupling, and nonlinear summation is sublinear (strong for input inside the gain).
- 2026-12-07: T0 two-layer 2D cell network (`src/cell_sheet.py`, `src/two_layer.py`, tests, `src/t0_two_layer_noise.py`, `notes/t0-two-layer-2026-12-06.md`) with Ben's D1–D5, D10, D15 choices (L4 = L2/3 set, FF to E only, no feedback). Influence is independent of L4 (tested). L2/3 CD recurrence removes part of the smooth shared input (shared variance 18–51% at equal input) and turns it into centre–surround noise correlation (negative at ~2.5–4.5σE). Smooth shared input does not dissociate noise correlation from influence; that needs sparse or differently tuned FF (T1–T2).
- 2026-12-05: Two-layer network plan (no code). `notes/two-layer-plan-2026-12-05.md`: L4 → L2/3 cell-level rate network, stages T0–T8, decisions D1–D14. Key identity: without L2/3 → L4 feedback and at fixed gains, influence is independent of L4; L4 sets tuning and shared-input noise correlation only, and reaches influence through gains (T5) or feedback (T8).
- 2026-12-05: S4c (exploratory, ahead of G1, Ben's OK). Orientation-similarity blob connectivity (Gaussian × (1 + κ cos 2Δθ), column-normalised) on the map sheet; Fig. 4c weights, low/high gain. Similarity now matters as much as distance; its sign depends on I-output tuning: E-only tuning spares iso and suppresses ortho, E+I tuning gives feature-specific suppression of iso. `notes/s4c-blobs-2026-12-05.md`.
- 2026-12-05: E5. Cell-level ring `src/cell_ring.py` (per-cell θ on a 1D map, κ ~ Beta(3,2) for E and I outputs, assemblies with specific E→E or shared input; tests). `src/e5_coupling_vs_similarity.py`, `notes/e5-cell-ring-2026-12-05.md`. Tuned outputs give feature-specific suppression (similar cells suppressed) in ISN+CD and 4c at high gain; specific E→E coupling makes influence follow noise correlation; shared input raises noise correlation without changing influence.
- 2026-12-05: E1–E4 (1D ring, ensembles; Ben paused 2D modularity for this). `src/feature_ring.py` = published ring + orientation axis (similarity independent of distance), long-range iso E→E/E→I term, power-law nonlinear version; tests in `tests/test_feature_ring.py`. Scripts `src/e1_single_target.py`, `e2_ensemble_linear.py`, `e3_ensemble_nonlinear.py`, `e4_long_range.py`. Note: `notes/e1-e4-ensemble-ring-2026-12-05.md`. Findings: linear ensembles = overlap of single fields (mutual target term samples ψ̃ at k = q/s); similarity effects on targets reverse between low and high gain; departures from linear summation need ≳10% rate changes and are sublinear for dense iso CD ensembles only with input inside the gain; long-range iso influence flips from facilitating (low gain) to suppressive (high gain) for wIE_lr/wEE_lr ≈ 2–4; long-range E destabilises ISN+CD via an oscillatory m = 1 mode that E→I cannot fix.
- 2026-12-05: S4b. Heterogeneous anisotropic Gaussian kernels (`src/sheet_het.py`, dense solve; tests). Random heterogeneity: CD becomes a per-target fraction, lost mainly through local suppression (CD 1.00 to 0.68, CD + ISN 1.00 to 0.52 of targets at eta 0.5); near-critical LELI set goes unstable at eta 0.1. Map-linked anisotropy: local E-E influence tracks selectivity (pinwheels most suppressive, domain interiors facilitating); iso-oriented sites more suppressed than orthogonal. `notes/s4b-heterogeneous-2026-12-05.md`.
- 2026-12-05: S5–S6. Continuum 2D module `src/spectra2d.py` (stability at all k, static vs oscillatory, τI/τE; Lyapunov spontaneous spectra; correlations) with tests; reference-set metrics `src/s5_spectra_reference_sets.py`; coexistence scan over a = ρE wEE, b = ρI wII, c = ρEρI wEI wIE, σI/σE, τI/τE, σE mapping `src/s6_coexistence_scan.py`. Notes: `notes/s5-s6-coexistence-2026-12-05.md`. Findings: every CD point keeps min det(1−M) ≥ 0.55, so zero-frequency modular gain ≤ 3.5×; strong band-pass gain needs Λ* ≥ 3.3–4.3σE, so at σE = 250 µm almost no isotropic set is modular, CD or not; 2 mm correlation is capped at ~0.2 in any isotropic sheet (data 0.3); coexistence only near the oscillatory boundary with slow inhibition at σE = 130 µm (weak). Lead: the same weights can be modular at one gain pair and CD at another (κ = wEIwIE/(wEEwII) is gain-invariant).
- 2026-12-05: S4. Surveyed published 2D E/I models with code (`notes/s4-survey-2d-models-2026-12-05.md`); none is a drop-in base, so wrote `src/sheet2d.py` (FFT, both opto conventions, tests in `tests/`). Five CD criteria re-checked in 2D (`src/s4_cd_criteria_2d.py`, `notes/s4-2d-port-2026-12-05.md`): CD regime survives but shrinks ~1/3 and shifts to weaker wEE; local suppression is the criterion 2D changes most; the published Fig. 4c example fails it at rho = 1 in 2D.
- 2026-12-05: S2. Verified bibliography (38 entries, DOIs checked against Crossref/OpenAlex/PMC) in `lit/bibliography.md`; Q1 synthesis in `lit/q1-modularity.md`; candidate parameter ranges for S3 in `lit/parameter-candidates.md`; scoping spectra `src/s2_q1_scoping_spectra.py`. Finding: the published CD set already peaks near 0.96 mm but amplifies weakly (~1.5× power); the LELI set peaks at ~1.9 mm under σE ≈ 250 µm.
- 2026-12-04: S1. Ran the Zenodo code in Python 3.12 and reproduced Fig. 4b–l and Fig. 5f–h (`src/s1_run_published_demos.py`, `src/s1_fig4l_reduced_model.py`, `figures/`). Notes and code-level findings in `notes/s1-reproduction-2026-12-04.md`; parameters in `decisions.md`.
- 2026-12-04: Reviewed the paper's network and 2-pair models; notes in `notes/model-review-2026-12-04.md`.
- 2026-12-04: Built the two-pair explorer (stability, cross-dominance and ISN panels), `tools/two-pair-explorer.html`.
- 2026-12-04: Wrote the project plan doc and created this folder.

## Next sessions, in order
- [x] T0 two-layer build. Done 2026-12-07 with all of Ben's choices.
- [ ] T1: tuned L4 and orientation-specific FF (κF scan); needs D6, D7. Own thread per stage (Ben, 2026-12-07).
- [x] E6. Done 2026-12-07.
- [ ] E7. Contrast-tied gains (background b(c) in the power-law ring), I targets, random layouts; long-range ratio from anatomy (S3).
- [x] S1. Import the published model code, Python 3.12 environment, reproduce Fig. 4 and 5, record parameters. Done 2026-12-04.
- [x] S2. Verified bibliography, foundations and Q1 (`lit/`), including the Smith-lab papers used in S3. Done 2026-12-05.
- [ ] S3. Plausible parameter ranges from Gordon Smith's papers (modular wavelength, correlation range, patch spacing, tuning); no lab data, no fitting. Start from `lit/parameter-candidates.md`: confirm each value against its figure/table; fill gaps (adult ferret map spacing, ferret patch spacing, Powell 2025 per-age wavelength); verify the Q2/Q3 references still listed as unverified.
- [x] S4. Port to a 2D isotropic sheet; re-check the five CD criteria in 2D. Done 2026-12-05.
- [x] S4b. Done 2026-12-05. Heterogeneous / anisotropic Gaussian connectivity, random and map-linked; CD criteria per target site. Plan: `notes/s4b-heterogeneous-plan-2026-12-05.md`.
- [x] S4c. (Exploratory) Orientation-similarity blob connectivity. Done 2026-12-05. Next: scan κ_E vs κ_I.
- [x] S5. Stability at all spatial frequencies (incl. tau_I/tau_E, oscillatory); modularity measures (k*, peak gain, distance to static vs oscillatory instability). Done 2026-12-05. Chau et al. 2025 analytic cross-check still open.
- [x] S6. Coexistence scan: CD only, modular only, both, neither, unstable. Done 2026-12-05.
- [ ] S6b. Gain trajectories: for each weight set (fixed κ), follow Fig. 4i gain pairs and ρ(c) families; is the spontaneous state modular and the evoked state CD? Also noise into E only and the wEI/wIE split.
- [ ] S7. Gate G1 review.

## Blockers and needs from Ben
- Two-layer D6, D7 (tuned FF) before T1; D8, D9, D11–D14 later. See `notes/two-layer-plan-2026-12-05.md`.
