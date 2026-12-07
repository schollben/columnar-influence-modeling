# Two-layer (L4 → L2/3) cell-level rate network: staged plan (2026-12-05)

Status: plan only, no code. D1 (2D sheet from T0), D2 (cell-level network), D3 (recurrent E–I L4), D4 (no feedback until T8), D5 (L4 → L2/3 E only), D10 (fixed gains, then SSN at T5) and D15 (L4 weights and gains = L2/3 set) settled by Ben. D6–D9, D11–D14 are open for Ben; recommendations are marked but not adopted. Settled constraints are listed first and are not re-opened.

## Why
E5 and S4c showed the limit of the one-layer models: orientation selectivity, functional coupling (noise correlation) and connectivity all come from the same W, so they cannot be varied separately. In E5, shared input had to be added by hand (assembly labels). Proposal: an L4-like feedforward layer supplies tuning and shared noisy input; L2/3 recurrence supplies CD and specific E–E coupling. Each factor gets its own parameter, and the linear-response tools (`cell_ring.py`, `sheet2d.py`) still apply.

## Settled (from decisions.md and Ben, not re-opened)
- Optogenetic perturbations only in L2/3 (Ben, 2026-12-05). L4 is never stimulated.
- L2/3 output tuning κ per cell ~ Beta(3, 2) on [0, 1]; E and I outputs always tuned, same distribution. Form 1 + κ_j cos 2Δθ (S4c/E5).
- Both opto conventions, labelled: rate injection (1 − GW)⁻¹GW·h; input inside the gain (1 − GW)⁻¹GW·G·h.
- σI/σE = 1.5. L2/3 parameter sets: Fig. 4c (wEE 1.1, wEI = wIE 2.89, wII 2.5) at Fig. 4i low (0.23, 0.32) and high (0.43, 1.88) gains; ISN+CD (wEE 2.0, wEI = wIE 6.5, wII 2.5) at the same gains.
- No data fitting. Literature values only bound ranges.
- Build simplest first; add one component per stage; each stage has a test and a figure script.
- Cell-level network is the main model (Ben, 2026-12-05, D2). A kernel-field version is kept only as a test (cell average with dense expected weights).

## The core linear identity (what the second layer buys)
L2/3 rates r, L4 rates u, gains G = diag(ρ), recurrent W (L2/3), feedforward F (L4 → L2/3), no L2/3 → L4 feedback:

    δr = (1 − GW)⁻¹ G (F δu + ξ + h)

- Influence (h in L2/3): R = (1 − GW)⁻¹GW (rate) or ·G (gain). **Independent of F and of L4.** At fixed gains, L4 cannot change influence.
- Noise covariance: C = A G (F C_u Fᵀ + D) G Aᵀ, A = (1 − GW)⁻¹. Shared input = F C_u Fᵀ, set by FF overlap.
- Tuning (mean response to orientation s): r̄(s) = A G F ū(s). Set by F, sharpened or broadened by tuned W.

So: tuning ← (F, W); functional coupling ← (F-overlap, W); influence ← (W, G). L4 reaches influence only through (a) gains, once the operating point depends on L4 drive (stage T5), or (b) feedback L2/3 → L4 (stage T8). This separation is the point of the model and is the first thing tested (T0).

## Kernel field vs cell-level network (Ben's question)
| | Kernel field (continuum) | Cell-level network |
| --- | --- | --- |
| Unit | Rate density at (x, θ) or (x, y, θ); one value per population per location | Individual E and I cells, each with position, θ, κ, gain |
| L4 → L2/3 | Smooth kernel F(Δx, Δθ); every L2/3 point sees the same average of L4 | Each L2/3 cell gets its own set of K L4 inputs (sparse, sampled from the kernel) |
| Shared input | Only through kernel overlap, a smooth function of Δx, Δθ | Overlap of actual presynaptic sets: random, so two nearby cells with the same θ can share much or little input |
| Heterogeneity | None, unless added as fields (S4b) | Built in: κ, θ jitter, convergence, assemblies vary per cell |
| Functional coupling vs tuning | Tied: correlation is a function of Δx, Δθ only | Can dissociate: same Δx, Δθ, different noise correlation |
| Specific E–E assemblies | Not representable | Yes (E5 B) |
| Influence | Green's function via FFT; one field per target type | Matrix N × N, column j = stimulate cell j; per-target variability |
| Ensembles | Sum of shifted fields (exact, linear) | Pick real cells by rule (tuning, shared input, coupling) |
| Cost | Trivial (FFT; 2D with θ: grid × nθ) | Dense solve: 1D ~2–3k cells instant; 2D ~10k cells ≈ 1 GB, minutes |
| Role here | Mean-field reference and analytic check | Main model |

The two are linked: with dense expected weights the cell average equals the kernel field (already tested for `cell_ring.py` at κ = 0). Ben chose the cell-level network (D2).

## Stages (one component per stage; each stage in its own thread, Ben 2026-12-07)
Each stage: what is added, the test that must pass, the figure, and the decisions it needs. Gains fixed at the Fig. 4i pairs until T5. Targets are L2/3 E cells; I targets at T6.

| Stage | Adds | Test / check | Readouts | Decisions |
| --- | --- | --- | --- | --- |
| T0 | L4 = recurrent E–I cell layer (D3), untuned, private noise, own fixed gains; F = Gaussian, dense expected weights; L2/3 = 2D cell sheet (E5 cell model on the S4b orientation map) with tuned recurrence (κ ~ Beta(3, 2)) | Influence identical to the one-layer 2D cell sheet (1e-10); 1D limit matches `cell_ring`; cell average = kernel-field version; covariance formula vs simulated SDE | Noise correlation vs Δx with and without recurrence | D4, D5, D15 |
| T1 | Tuned L4 (θ per L4 cell, map or jitter), orientation-specific F (κ_F); stimulus = oriented grating, linear | Untuned F reproduces T0; realized L2/3 OSI and preferred θ vs assigned θ | OSI distribution, θ_pref(L2/3) vs θ_assigned; tuning ↔ influence (should equal E5 A) | D6, D7 |
| T2 | Sparse FF: each L2/3 cell gets K L4 inputs; private L4 noise | K → ∞ recovers T1; shared-input fraction vs measured noise corr | Noise corr vs Δx, Δθ, and vs shared-input fraction; influence vs noise corr (expect flat, as E5 C) | D8 |
| T3 | CD readouts in the two-layer net: per-target CD criteria (S4b style), both sets, both gains, both conventions | Matches one-layer (identity) | CD fraction, influence vs distance, vs Δθ, vs noise corr, vs signal corr | none (check) |
| T4 | Specific E–E assemblies in L2/3 | w_assem = 0 recovers T3 | Partial correlations (influence, noise corr, signal corr) as in E5, now with mechanistic shared input | D9 |
| T5 | Nonlinearity (D10: power law, n = 2); contrast enters via L4 drive; per-cell gains from the fixed point; opsin input inside f (gain convention automatic), rate injection from the linearisation | Small-contrast limit recovers fixed-gain results; gain pairs near Fig. 4i at chosen contrasts | ρE(c), ρI(c) distributions; influence vs contrast and stimulus orientation; does tuning now change influence (via gains)? | D10 |
| T6 | Ensembles (Q2) in L2/3: chosen by tuning, by shared L4 input, by L2/3 coupling, by location; nonlinear summation; I targets | Linear sum exact in linear model | Ensemble influence and β (E3) vs selection rule, size, spread | D11 |
| T7 | Long-range L2/3 connectivity (Q3), forms and parameters scanned, not fixed (Ben: strength and extent of long-range E→E and E→I are unknown) | LR strength 0 recovers T6; stability per form (E4: LR E→E can destabilise ISN+CD via an oscillatory mode) | Stability region per form; far iso vs ortho influence vs contrast; effect on noise-corr range and ensembles | D12, D13 |
| T8 | Optional, one at a time: L2/3 → L4 feedback; L4 recurrence / E–I | Each reduces to prior stage when off | | D14 |

## Decision points (open; recommendation in bold)
**D1. Geometry for T0–T4. Settled (Ben, 2026-12-06): (b) 2D cell sheet from T0.** Options were (a) 1D cell ring, extending `cell_ring.py`; (b) small 2D cell sheet (~12σE square, ~10k L2/3 cells); (c) 1D now, 2D port before T5. **Rec (c)**: 1D is instant and directly comparable to E5; the identity and dissociation results do not depend on dimension. 2D before contrast/ensembles, where geometry matters (CLAUDE.md: new work is 2D).

**D2. Representation. Settled (Ben, 2026-12-05): cell-level network.** Kernel field only as a test of the cell average.

**D3. L4 composition. Settled (Ben, 2026-12-06): (b) L4 is a recurrent E–I cell layer from T0.** With no feedback the identity still holds: L4 only sets C_u = (1 − G₄W₄)⁻¹G₄D₄G₄(1 − G₄W₄)⁻ᵀ and ū(s). L4 recurrence matters for influence only once feedback (T8) or drive-dependent gains (T5) are on.

**D15. L4 recurrent weights and gains (new, from D3). Settled (Ben, 2026-12-07): (a) same weights and gains as the L2/3 set in use; L4 untuned at T0.** (a) Same weights as the L2/3 set in use; (b) weaker, non-ISN set with the same σI/σE = 1.5 and widths (e.g. all w scaled so max eigenvalue ≈ 0.3–0.5 at the L4 gains), scanned; (c) LELI-like (Fig. 4b) for broad shared input. L4 gains fixed (ρ = 1 or the low pair) until T5. L4 output tuning: κ ~ Beta(3, 2) per cell as in L2/3 (standing rule extended) or untuned at T0. **Rec (b), untuned at T0, Beta(3, 2) from T1**: L4 recurrence then shapes the spatial and orientation structure of shared input without its own CD, so L2/3 effects are not confounded; (a) and (c) as comparisons.

**D4. Feedback L2/3 → L4. Settled (Ben, 2026-12-07): none until T8.** (a) none; (b) weak, added at T8. **Rec (a) now, (b) at T8**: with no feedback, L2/3 perturbations cannot reach L4 and the identity holds exactly; feedback is what lets L4 alter influence and should be a deliberate addition.

**D5. FF targets. Settled (Ben, 2026-12-07): (a) L4 → L2/3 E only.** (a) L4 → L2/3 E only; (b) L4 → E and I (feedforward inhibition), same kernel; (c) E and I with separate strengths and widths. **Rec (b)**: ferret/cat L4 drives both; E-only FF gives I cells no shared input and makes E–I noise correlation unrealistic. (c) is one extra parameter for later.

**D6. How L2/3 tuning arises.** (a) Assigned θ per L2/3 cell (map + jitter, as E5); F picks L4 inputs biased to similar θ (κ_F); measure realized tuning. (b) L2/3 θ emerges only from its sampled L4 inputs (no assigned θ); recurrence uses realized θ. **Rec (a)**: keeps the E5 map and κ draws; (b) is closer to biology but couples tuning to sparse sampling noise. Could add (b) as a T2 variant.

**D7. FF orientation specificity κ_F.** (a) fixed value (e.g. same Beta(3, 2) per L2/3 cell); (b) scanned 0–1; (c) separate distribution. **Rec (b) in T1**, then pick one value or distribution for later stages. Note the standing κ rule covers L2/3 outputs only; κ_F is new.

**D8. FF convergence and noise.** K L4 inputs per L2/3 cell (scan, e.g. 10–200), FF width σ_F (rec start = σE), private L4 noise vs L2/3 private noise ratio (rec scan 0.5–2). **Rec: scan K and noise ratio; σ_F = σE fixed.** No anatomical K in `lit/` yet; S3 could bound it.

**D9. Assemblies vs shared input.** (a) assemblies independent of L4 input (E5 B); (b) assemblies = cells sharing L4 input ("like input, like connect"); (c) run both as conditions. **Rec (c)**: (a) vs (b) is the dissociation test; (b) is the mouse finding (Ko et al. 2011, Cossell et al. 2015; unverified here, to add to `lit/` before use).

**D10. Nonlinearity and gain. Settled (Ben, 2026-12-06): (a) fixed Fig. 4i gain pairs for T0–T4, then (c) per-cell power law n = 2 at T5.** This decides when L4 can affect influence (identity above: only through G). Options:
- (a) Linear, fixed gain pairs per population (Fig. 4i low (0.23, 0.32), high (0.43, 1.88)). Continuity with S4–E5; L4 cannot change influence.
- (b) Linear, per-cell gains drawn around those pairs (e.g. log-normal, CV 0.3–0.5), uncorrelated with tuning. Tests whether gain heterogeneity alone breaks CD per target, before any fixed point.
- (c) Supralinear power law per cell, r = k[u]₊ⁿ, n = 2 (SSN; Ahmadian, Rubin & Miller 2013, Rubin et al. 2015, unverified here). Gain ρ_i = n k^{1/n} r_i^{(n−1)/n} = 2√(k r_i) comes from the fixed point. L4 drive sets contrast; I gain rises faster than E with drive, the trend Fig. 4i assumes. Per-cell gains then follow each cell's drive, so they depend on stimulus orientation: cells near the stimulus orientation have higher gain, so **influence becomes stimulus-dependent through tuning**, the T5 question. In simulation, opsin input enters before f, so input-inside-the-gain is automatic; rate injection is still computed from the linearisation and reported.
- (d) Power law with saturation (e.g. r = k[u]₊ⁿ/(1 + (·)/r_max)) to keep high contrast bounded. Only if (c) runs away at the contrasts needed (E3: LELI ran away; CD sets did not).
- (e) Threshold-linear. Constant gain above threshold: no contrast dependence; control only.
Sub-choices for (c): n_E = n_I = 2 (rec) vs n_I > n_E; k_E, k_I and background b chosen so population-mean gains land near the Fig. 4i low/high pairs at two contrasts (no fitting: targets are the published model's gain pairs); private noise during linearisation as in T2.
**Rec: (a) for T0–T4, (c) at T5**, with (b) as an optional T4b if per-target CD variability needs to be separated from gain-tuning coupling. (d) only if needed.

**D11. Ensemble selection rules (T6).** Candidates: same column; same θ distributed across the map; shared L4 input; assembly partners; random. **Rec: all five, at matched size**, using E2/E3 sizes.

**D12. Long-range forms to compare (T7).** Long-range axons are E, so targets are E→E (wEE_lr) and E→I (wIE_lr in our convention; Ben wrote W_EI, read here as E→I). Candidate forms, each as an extra term on L2/3 W:
- (a) Iso-patchy: Gaussian envelope × orientation tuning (E4 form, κ_lr), dense expected weights.
- (b) Broad, untuned: Gaussian envelope only (control: what does orientation specificity add?).
- (c) Patchy in space: periodic patches at the map wavelength (offset annulus or iso-domain mask), sparse per-cell axons.
- (d) Sparse random long-range cell-to-cell axons with iso bias (cell-level analogue of (a); each cell gets few LR partners).
- (e) Targets: E only, E and I with the same form, E and I with different forms (e.g. I target broader or untuned).
**Rec: (a) and (b) first, both target choices, then (d)**; (c) only if (a) cannot give column-specific far influence on a map.

**D13. Long-range parameters to scan (T7), all unknown, none fixed.** Strength wEE_lr; ratio r = wIE_lr/wEE_lr (E4 found the far-iso sign flips at r ≈ 0.5–2.4 depending on gain); extent σ_lr (e.g. 2–8σE, 0.5–2 mm at σE = 250 µm); orientation specificity κ_lr (0–2); for sparse forms, LR partners per cell. **Rec: a grid over wEE_lr × r × σ_lr at two κ_lr values, both gain pairs and both conventions, reporting stability and far iso/ortho influence; then fold in T5 contrast-dependent gains.** S3 can later bound σ_lr and patch spacing from the literature (no fitting). 2D from T0 (D1), so patch geometry is available directly.

**D14. Other extensions (T8).** L2/3 → L4 feedback (lets opto reach L4; L4 then changes influence) vs L4 recurrence / E–I. **Rec: feedback first, weak, scanned.**

## Code plan (for the build session, not now)
- `src/two_layer.py`: `TwoLayer` holding an L2/3 `CellSheet` (2D, generalising `CellRing`) plus L4 positions, θ, F (dense or sparse), C_u. Methods: `influence(convention)` (delegates to L2/3), `noise_cov()`, `tuning(s)`, `stim_response(s, c)` (T5).
- `src/two_layer_field.py`: kernel-field counterpart (FFT over x, Fourier modes over θ), mean-field check.
- `tests/test_two_layer.py`: identity with one-layer, dense-sparse limit, covariance vs SDE, kernel = cell average.
- Scripts `src/t0_…` to `src/t7_…`, figures named after scripts, notes per stage.
- Geometry (D1): 2D periodic sheet, 12σE square (3 mm at σE = 250 µm, ~3.4 map periods), orientation map from `sheet_het.orientation_map`. Start at 30 × 30 positions (dx 0.4σE) × (8 E + 2 I) = 9,000 L2/3 cells and 8 L4 cells per position = 7,200 L4 cells. Dense W 9k × 9k ≈ 0.65 GB float64, LU ~10–60 s on a workstation; F sparse. Check dx 0.4 vs 0.3 on the cell average against `sheet2d` (FFT). New class `CellSheet` (2D generalisation of `CellRing`, shared weight code) rather than extending the ring. E5 found sparse W unstable with 2 I cells per site; use ≥ 4 I per site if W is made sparse.

## What would count as a result
- T2: noise correlation varies at fixed Δx, Δθ with shared-input fraction, while influence does not (dissociation, now mechanistic).
- T4: influence follows noise correlation only when assemblies are specific E–E connections, not when they share L4 input, unless (b) links the two.
- T5: whether stimulus orientation and contrast change influence via gains alone (the paper's mechanism) in a network where tuning comes from L4.
