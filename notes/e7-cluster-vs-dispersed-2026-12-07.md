# E7: is there a regime where a clustered ensemble suppresses and a dispersed one facilitates? (2026-12-07)

Ben's question: at low gain a dispersed ensemble does not produce suppression; find a regime where ~8 clustered units suppress while ~8 randomly dispersed units facilitate.

Readout: mean change of non-target E within R of the nearest target (R = 2.4σE, the paper window; 4σE also reported). Clustered = 8 targets at one position; dispersed = 8 targets uniform in an 8σE window (200 draws). Rate injection (sign the same for input inside the gain). Fig. 4i gains: low (0.23, 0.32), high (0.43, 1.88); wII = 2.5.

## 1. Local connectivity only, linear: no regime
- `src/e7_cluster_vs_dispersed_scan.py` (weights wEE × wEI = wIE at the Fig. 4i gains): 0 stable points at R = 2.4σE; 2 at 4σE (negligible).
- `src/e7_fast_scan.py` (closed form; a = ρE wEE, b = ρI wII, c = ρEρI wEI wIE, σI/σE 1.25–2.5, high state from the Fig. 4i gain ratios): 0 points at 0.6σE and 2.4σE; 57 at 4σE only, magnitude ~10⁻⁴ of the single-target core, from the suppressive surround.
- Reason: pooled over cells in a window, the dispersed mean is ≈ ψ̃(0) (net influence), the clustered mean is the local window mean of ψ. Net facilitation (a(1+b) > c) implies ψ̃_EE(0) > 0 but also a positive local core with Gaussian kernels (σI > σE), so both are positive; the CD sets have both negative.
- Nonlinear check (`src/e7_nonlinear_cluster_vs_dispersed.py`, power-law cell ring, weights facilitating at the low-gain state and CD at the high-gain state, clustered drive raising local gain): 0 of 212 configurations; effects are ~10⁻⁴ and the clustered drive at 16× baseline mostly fails to reach the CD gain at neighbouring cells. Negative result.

## 2. With iso-orientation long-range E→E: a regime exists
`src/e7_lr_scan.py` (closed form, mean-field ring: pooled over orientation, the iso long-range term is an extra wide Gaussian on W_EE and W_IE; checked against `FeatureRing` in `tests/test_e7_scan.py`). Grid: wEE 0.1–4, wEI = wIE 0.25–10, wEE_lr 0–2, wIE_lr/wEE_lr 0–4, σ_lr 3, 4, 6σE; 92k stable points.
- R = 2.4σE: 301 points with clustered < 0 < dispersed at low gain; all 301 suppress for both layouts at high gain. By long-range strength: wEE_lr 0.25 (8 points), 0.5 (31), 1 (79), 2 (183; the edge of the grid, the contrast grows with it). 157 of 301 have no long-range E→I; σ_lr 3, 4, 6σE: 70, 107, 124 points.
- Requirement: a weakly self-exciting local circuit (wEE 0.1–1.4, strong wEI = wIE 2–4) plus a wide positive E→E lobe. Single-target influence is suppressive within ~2σE and facilitating from 2 to ~6σE (one target, low gain: −0.015 at 0, +0.024 at 4σE in density units). A clustered ensemble puts every cell in the window inside the core. A dispersed ensemble puts most cells in the lobes of the other targets.

Example (`src/e7_regime_example.py`, `figures/e7_regime_example.png`): wEE 0.3, wEI = wIE 3.0, wII 2.5, wEE_lr 2.0, σ_lr 4σE (1 mm), κ_lr 2, no long-range E→I; orientation-resolved ring, κE 1, κI 0.5. Non-target E within 2.4σE, density units per unit input mass:

| | n = 1 | 2 | 4 | 8 | 16 | 32 |
| --- | --- | --- | --- | --- | --- | --- |
| low gain, clustered, similar θ | −0.0074 | −0.015 | −0.029 | −0.059 | −0.118 | −0.236 |
| low gain, dispersed, similar θ | −0.0074 | +0.003 | +0.019 | +0.052 | +0.107 | +0.201 |
| low gain, dispersed, random θ | −0.0074 | +0.002 | +0.021 | +0.054 | +0.118 | +0.245 |
| high gain, clustered | −0.091 | −0.18 | −0.36 | −0.73 | −1.45 | −2.90 |
| high gain, dispersed | −0.091 | −0.12 | −0.15 | −0.24 | −0.43 | −0.84 |

- The sign flip appears from n = 2 at low gain and is nearly independent of the targets' orientation similarity.
- At high gain both suppress; clustered is ~3× stronger than dispersed.
- Orientation subsets (n = 8, similar targets, within 2.4σE): low gain, iso non-targets are facilitated for both layouts (+0.54 clustered, +0.51 dispersed) and ortho non-targets are suppressed (−0.40, −0.22). So the pooled clustered suppression comes from the orthogonal cells; the similar cells are facilitated in both layouts. At high gain: clustered iso −0.38, ortho −0.64; dispersed iso +0.21, ortho −0.36.

## Caveats
- Linear model, one example, local tuning κE 1, κI 0.5 (pooled readout does not depend on it), gains chosen. Magnitude (relative to the single-target core) grows with wEE_lr; the largest values sit at the grid edge, so wEE_lr > wEE (long-range E→E stronger than local) is part of the regime.
- The regime is sensitive to the window: at R = 0.6σE the clustered suppression is large and dispersed is suppressive too; the facilitation comes from the lobe at 2–6σE.
- Not yet run on the cell-level ring with κ ~ Beta(3,2) and sparse connections, or with the nonlinearity; the nonlinear route without long-range found nothing (section 1).
