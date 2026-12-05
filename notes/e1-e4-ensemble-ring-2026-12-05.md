# E1–E4: ensemble perturbations and long-range coupling on the 1D ring (2026-12-05)

Ben paused 2D modularity to study ensemble stimulation on a high-resolution 1D ring: how influence depends on (1) number of targets, (2) their spacing/density, (3) their functional similarity/coupling, plus a first look at long-range W_EE/W_IE. Code: `src/feature_ring.py` (tests `tests/test_feature_ring.py`, 4 new, 14 total pass), scripts `src/e1_*`–`src/e4_*`, figures of the same names. Parameter sets: LELI (Fig. 4b), CD (Fig. 4c), ISN+CD (S4: wEE 2, wEI = wIE 6.5, wII 2.5); σI/σE 1.5; gains ρ = (1, 1), low (0.23, 0.32), high (0.43, 1.88) (Fig. 4i) everywhere.

## Model (minimal extension of the published ring)
- Ring L = 20–40σE at dx = 0.05σE (12.5 µm). Each position carries 16 preferred orientations θ; W_KL(Δx, Δθ) = w_KL·Gauss_σL(Δx)·vM_κL(Δθ), vM mean 1 over θ, so ∫W = w_KL as in the paper. κ = 0 reproduces the published ring exactly at every θ (test). Defaults κE = 1 (E outputs), κI = 0.5 (I broader).
- Why: with distance-only kernels, functional similarity equals proximity (paper Fig. 4g vs 4i). The θ axis lets similarity (Δθ) and distance (Δx) vary independently. A 1D columnar map θ(x) = πx/Λ is included as an option (similarity and distance linked again, periodically).
- Stability per Fourier mode (k, m). Tuned E with untuned I is unstable at m = 1 for LELI (κE ≳ 0.4 at ρ = 1, κI = 0) and ISN+CD (κE ≳ 1.1, κI = 0): I must be tuned too (E1, last column).
- Nonlinear version for summation: f(u) = [u]₊² with background set so the uniform state has the chosen gains. Newton/GMRES with FFT mat-vecs; Euler check for runaway.
- Influence fields are densities per unit input mass (site measure dx/16); ×measure gives per-site numbers.

## E1: single target (`figures/e1_single_target.png`)
At ρ = 1, κE 1, κI 0.5, E target, local (<0.6σE) E influence iso vs ortho: LELI +5.2 / +1.7; CD (4c) +0.12 / −0.14; ISN+CD −0.40 / +0.02. So in the ISN+CD set similar cells are the ones suppressed (feature-specific CD); in the 4c set similar nearby cells are weakly facilitated and dissimilar ones suppressed.

## E2: linear ensembles (`figures/e2_ensemble_linear_{rho1,low,high}.png`, `.csv`)
Linear model ⇒ ensemble field is exactly the sum of single-target fields; number, spacing and similarity act only through overlap. Two exact consequences:
- Response of each target to the others = Σ_{j≠i} ψ(x_i − x_j, θ_i − θ_j). For a long periodic line at spacing s this is (1/s)Σ_q ψ̃(q/s) (Poisson summation): dense ensembles probe the net (k = 0) influence, sparse ones decouple (s ≳ 2–3σE).
- The non-target mean pooled over all orientations depends only on the θ-averaged (= published ring) field, so similarity changes nothing there; it acts on targets and on iso/ortho subsets.

Numbers (n = 8; T = input from other targets, density units; iso = spread 0°, mixed = 180°):

| Set, gains | s = 0.1 iso / mixed | s = 0.5 iso / mixed | s = 2 iso | near non-target E (s 0.5) |
| --- | --- | --- | --- | --- |
| CD 4c, low | +0.70 / +0.01 | +0.16 / −0.10 | −0.05 | −0.07 |
| CD 4c, ρ 1 | +0.85 / −0.87 | −0.53 / −0.75 | −0.32 | −0.80 |
| CD 4c, high | −0.54 / −0.76 | −0.69 / −0.51 | −0.18 | −0.60 |
| ISN+CD, low | −0.36 / −0.93 | −0.69 / −0.69 | −0.22 | −0.78 |
| ISN+CD, ρ 1 | −2.77 / −2.07 | −2.63 / −1.07 | −0.53 | −1.45 |
| ISN+CD, high | −3.97 / −1.98 | −2.52 / −0.94 | −0.35 | −1.33 |
| LELI, all | positive, grows with n and density | | | positive |

Findings:
1. Number and density multiply: the mutual term grows ~n at fixed spacing until the ensemble extent (n−1)s passes the suppressive surround (~1–2σE), then saturates per target. Dense large ensembles (n 32, s 0.1) reach target terms of −13 (ISN+CD) vs −0.3 for a single nearby non-target.
2. Similarity matters most for targets and depends on gain. In the ISN+CD set at high gain, similar targets suppress each other ~2× more than mixed ones; at low gain the order reverses (mixed more suppressive). In the 4c set, dense similar ensembles at low gain facilitate each other (+0.7) while at high gain they suppress (−0.5): an ensemble-level contrast reversal that single-target data cannot show.
3. Opto convention: input inside gain multiplies every E-target number by ρE (0.23, 1, 0.43). Signs and the orderings above are unchanged; magnitudes at low vs high gain differ by ρE between conventions.

## E3: departure from linear summation (`figures/e3_ensemble_nonlinear.png`, `.csv`)
648 configurations (3 sets × 3 gains × 2 conventions × 3 drives × 12 geometries). β = projection slope of ensemble response on the sum of singles (non-targets within 2.4σE); β > 1 supralinear.
1. Departures are < 2% while the evoked change is < ~3% of baseline rates; they grow only when the ensemble moves rates by ≳10%. The size of the evoked response, not n or s by themselves, sets the departure.
2. Sign depends on regime and convention. LELI: supralinear (β to 1.7 at ρ 1; to 5 under the gain convention), and no nearby fixed point for 31 strong-drive cases at ρ = 1 (det W < 0: the power-law network runs away). CD and ISN+CD with rate injection: |β − 1| ≤ 5% (E), I slightly supralinear. CD and ISN+CD with input inside gain: E clearly sublinear for dense, large ensembles (β 0.36 for ISN+CD n 32 s 0.1 iso at ρ 1; 0.40 at high, 0.83 at low gain; targets β 0.5–0.9). Mechanism: targets suppress each other's input, and under the gain convention that lowers their own drive and output.
3. Similarity: iso dense ensembles depart most (ISN+CD gain convention n 32: iso β 0.36 vs mixed 0.56).
So the convention choice matters for ensembles: if opsin drive acts as input (inside the gain), CD predicts sublinear summation of dense iso ensembles at high contrast; as a rate injection, summation is near-linear.

## E4: long-range iso-orientation E→E and E→I (`figures/e4_long_range.png`)
Extra term wEE_lr, wIE_lr × Gauss(σ_lr = 6σE ≈ 1.5 mm) × vM(κ_lr = 2) on W_EE and W_IE (E→I is wIE in our convention). Ratio r = wIE_lr/wEE_lr.
1. Stability. At ρ = 1 the LR term destabilises fast: LELI at wEE_lr 0.1 (r 0) to 1.4 (r 2); CD 4c at 1.5–3.0; ISN+CD at 2.4 for any r. In ISN+CD the failing mode is k = 0, m = 1 with complex eigenvalues, so Re λ = tr/2 and E→I cannot help: oscillatory (τI/τE-dependent, see S5) instability set by ρE(wEE + LR) vs ρI wII. At low and high gains, r ≥ 1 stays stable to wEE_lr = 4 (scan edge); with r = 0, LELI fails at 2.8 (low) and 1.7 (high), CD at 3.7 (high).
2. Far iso influence (3–8σE) flips sign with r, and the flip point depends on gain. wEE_lr = 0.5, κ_lr 2, ISN+CD: low gain far-iso +0.012 (r 0), +0.004 (r 2), −0.003 (r 4); high gain +0.011, −0.000, −0.010. Same direction for CD and LELI. Linear (k→0) estimate of the critical r for the untuned part: low gain 0.9–2.4, high gain 0.5–1.3; tuned parts need larger r because local I is less tuned than LR E. So there is a band of r where long-range iso influence is facilitating at low contrast and suppressive at high contrast: the Q3 contrast prediction, directly from gains.
3. Ortho far influence stays ~0 or weakly negative; LR changes local (<2σE) influence little at wEE_lr 0.5.
4. On a 1D columnar map (Λ = 3.5σE), the same term gives small positive peaks at iso columns (Λ, 2Λ, …) in LELI and CD at high gain, invisible in ISN+CD (local I wins).

## Where gains/operating point matter (flag)
Everything above is at three fixed gain pairs. Gains move the sign of: dense-ensemble mutual influence (4c set), similarity ordering (ISN+CD), far-iso LR influence, and which sets run away. Self-consistent gains from a nonlinear fixed point with stimulus contrast (Phase 2 SSN) are the next step; the power-law model here already provides them once background input is tied to contrast.

## Not done / next
- Gains tied to contrast (b(c)) instead of chosen pairs; I targets; random (not line) layouts; per-cell density in µm (results scale with targets per σE).
- κ distributions (decisions.md) not used: one κE/κI pair plus a stability scan.
- Long-range: patchy offset kernels beyond iso tuning, wIE_lr/wEE_lr from anatomy (S3).
