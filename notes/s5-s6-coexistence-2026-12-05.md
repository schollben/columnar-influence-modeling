# S5–S6: stability, modularity metrics and the CD × modularity coexistence scan (2026-12-05)

2D isotropic linear E/I sheet, continuum (infinite plane, exact Gaussian transforms). Builds on S4 (`src/sheet2d.py`); new module `src/spectra2d.py`, tests `tests/test_spectra2d.py` (5 new, all 10 pass: Lyapunov closed form vs scipy; influence profile, CD criteria and stability vs the S4 grid code; correlation vs a direct 2D FFT).

## Reduction to three numbers
det(1 − M(k)), the E→E influence and all five CD criteria depend only on
a = ρE·wEE, b = ρI·wII, c = ρEρI·wEI·wIE (plus σI/σE). Gains do not add dimensions; they move a point. ISN ⇔ a > 1; paper Eq. 1 ⇔ a(b + 1) < c. κ = c/(ab) = wEI·wIE/(wEE·wII) is gain-invariant: one weight set, at different gains, reaches every (a, b, c) with the same κ.
What breaks the reduction: τI/τE (oscillatory stability, covariance) and the wEI/wIE split (covariance with noise into I; split symmetrically here).
Opto convention: E-target influence under input-inside-gain = ρE × rate-injection influence, so every CD sign and class below holds for both conventions.

## S5 metrics (`src/spectra2d.py`)
- Static (Turing / k = 0) margin m_s = min_k det(1 − M(k)), τ-independent. Oscillatory margin m_o = min_k −tr J(k), J = T⁻¹(M − 1), τ-dependent. Leading eigenvalue, its k, and whether it is complex.
- Spontaneous spectrum: equal-time covariance C_EE(k) from the 2×2 Lyapunov equation (white noise into E and I). Includes non-normal amplification and time constants. The zero-frequency spectrum [(1 − M)⁻¹D(1 − M)⁻ᵀ]_EE is also computed; it depends only on det and is what slow (calcium) imaging weights most.
- k*, Λ* = 1/k* (σE and mm), amplification C(k*)/C(∞), band-pass ratio C(k*)/C(0), k*_I/k*_E.
- Correlation C(r)/C(0) by Hankel transform, noise smoothed with σn (default 50 µm; 25 and 100 µm checked).
Reference sets: `src/s5_spectra_reference_sets.py` → `figures/s5_spectra_reference_sets.{png,csv}`. Note the published Fig. 4c CD set has local influence +0.018 (fails (c) in 2D, as S4 found) and amplification 1.4×.

## S6 scan (`src/s6_coexistence_scan.py`, ~4 min on 4 cores)
208k points: plane a 0.05–4 × √c 0.1–10; b ∈ {0.5, 1, 2.5, 5, 8}; σI/σE ∈ {1.25, 1.5, 2, 2.5}; τI/τE ∈ {0.5, 1, 2, 4}; plus points placed at margins 0.002–0.05 from the static boundary (c up to 400) and from the oscillatory boundary, because strong amplification lives in thin bands the plane grid misses. σE mapping ∈ {130, 150, 200, 250, 300} µm and σn ∈ {25, 50, 100} µm are applied afterwards.
Modular, two definitions, both requiring Λ* in 0.70–0.98 mm (0.81–0.86 ±15%):
- corr: max C(r)/C(0) over 1.6–2.4 mm ≥ 0.1 (0.05, 0.15 also tabulated);
- amp (σn-free): amplification ≥ 5 and band-pass ≥ 2.
Counts per (τ, σE, σn, threshold, b, σI/σE): `figures/s6_coexistence_scan_summary.csv`. Class maps at b = 2.5: `figures/s6_coexistence_scan_classes_{corr,amp}_{200,250}um.png`; Λ* vs amplification for all points: `figures/s6_coexistence_scan_best.png`.

## Findings
1. **CD forbids strong zero-frequency amplification.** Over the whole scan, every CD point has m_s ≥ 0.55, so its zero-frequency power gain is ≤ 3.5× at any band-pass k. Mechanism: ψ̃_EE(k) = (1 + b g_I)/det − 1, so as det(k*) → 0 the band-pass term dominates every disc average and local influence (criterion c) turns positive. Under the corr definition, coexistence ("both") is empty for every τ, σE, σn and threshold.
2. **The wavelength problem is independent of CD.** Strong band-pass amplification (zero-frequency gain ≥ 5, band-pass ≥ 2) needs Λ* ≥ 3.3σE (σI/σE 1.25), 3.4 (1.5), 4.0 (2.0), 4.3σE (2.5). With σE = 250 µm that is ≥ 0.83–1.07 mm, and modular points (amp definition) almost vanish: 4 at τ = 1, 0 at σE = 300 µm; at σE = 200 µm there are 4,299, at 150 µm 6,999. The σE mapping decides whether any isotropic modular set exists; it is the parameter to pin down in S3.
3. **Isotropic correlation ceiling.** Across all in-band points the 2 mm correlation never exceeds ~0.21, however strong the amplification. A ring-shaped spectrum gives C(r) ≈ J0(2πr/Λ), whose envelope at ~2.4 wavelengths is ~0.2. The data's ~0.30 (Powell 2024) is out of reach for any isotropic linear sheet; heterogeneous/anisotropic kernels (S4b, Phase 2) are needed for that, as in Smith 2018 and Mulholland 2024.
4. **Only "both" route found: slow inhibition, near the oscillatory boundary.** With the amp definition, 152 points coexist, all at σE = 130 µm, τI/τE = 2 or 4, b = 5–8, σI/σE = 1.5, ISN, Λ* at the long edge of the band (0.98 mm), m_o ≈ 0.1. Their amplification sits at a temporal frequency ω ≈ 2–3/τE (period of a few τE, tens of ms), which slow calcium imaging would largely average out; their zero-frequency gain stays ≤ 3.5 and 2 mm correlation ≈ 0. Weak candidate.
5. **Lead: the same weights at different gains.** Because κ is gain-invariant, a weight set can be modular at one gain pair and CD at another. Modular and CD κ ranges overlap for σI/σE ≥ 2 (σE 200 µm) and ≥ 1.5 (σE ≤ 150 µm). Example (σI/σE 2.5, σE 200 µm): modular at (a, b, c) = (3.1, 2.5, 275), Λ* 0.88 mm, amplification 24; CD with the same weights when ρE drops ×0.34 at fixed ρI. The direction (lower ρE/ρI in the CD state) matches the paper's Fig. 4i gains (ρE/ρI 0.72 low contrast → 0.23 high), but those pairs also change ρI 5.9×, so the actual Fig. 4i trajectory has to be checked. Not yet a result.

## Implications for G1
For an isotropic linear sheet with a single operating point, the answer to Q1 is no in the measured sense (strong, long-range modular correlations at ~0.85 mm). The plan's G1-fail branch applies unless (5) holds up: modularity and CD at different operating points (spontaneous vs evoked gains), with heterogeneity supplying the correlation range.

## Not done / next
- S6b: follow real gain trajectories (Fig. 4i pairs; ρ(c) families) for each weight set and ask whether spontaneous-state gains are modular and evoked-state gains CD. Cheap with this code.
- Noise into I vs E only, and the wEI/wIE split, change the covariance; only symmetric split, equal noise tested.
- Chau et al. 2025 analytic 2D kernel cross-check not done (the FFT and Hankel routes agree to < 1%).
- I-target criteria (Fig. 5) not checked.
