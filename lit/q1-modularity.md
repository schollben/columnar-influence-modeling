# Q1 literature synthesis: can Cross-Dominance coexist with column-scale modular activity?

S2, 2026-12-05. Citations as in `bibliography.md`; numbers from the sources are in `parameter-candidates.md`.

## The target
Spontaneous activity in ferret V1 is modular, wavelength ~0.8–0.9 mm, with correlations significant at ≥2 mm (Smith 2018; Mulholland 2021; Powell 2024). The paper's data fit a Cross-Dominant Suppressive (CD) regime, wEE(wII + 1/ρI) < wEI·wIE (main text Eq. 1), and the paper explicitly leaves open whether its σI/σE is LELI-compatible (main text lines 223–228). Q1 asks whether one parameter set does both.

## What the literature already says
1. **Modular activity is generated recurrently, not inherited.** Spatially uniform optogenetic drive evokes modular patterns at the spontaneous wavelength (Mulholland 2024), and correlations survive LGN inactivation (Smith 2018). Any Q1 answer must produce the wavelength from recurrence; "inherited" modularity (plan Phase 2a) is a control, not a candidate explanation, at least for the immature cortex.
2. **The evidence is mostly pre-eye-opening.** Smith 2018, Mulholland 2021/2024 and Powell 2024 image P21–P29. The influence data are from visually experienced animals. Powell 2025 is the bridge: wavelength decreases slightly with age, and V1 long-range correlation holds or rises after eye opening while other areas decline. Smith 2018 also reports modular, long-range correlations ≥5 days after eye opening. So modularity persists into the age the CD fit describes; the paper's Discussion (lines 308–311) suggesting LELI fits early cortex better is a hypothesis, not a measured transition.
3. **Inhibition is modular too, at the same wavelength** (E 0.81, I 0.84 mm; Mulholland 2021). A model in which I activity is spatially smooth while E is modular is ruled out. This is a cheap test on Phase 1 candidates: compare R_IE(k) and R_EE(k) peaks.
4. **Effective LELI does not need anatomical LELI.** Kang, Shelley & Sompolinsky (2003) and Pinto & Ermentrout (2001) obtain Mexican-hat effective interactions from E–I networks; the paper says the same (lines 184–186). The question is therefore whether the *effective* E→E interaction can be suppressive on average (CD, a k = 0 condition) while still having a band-pass peak at k ≈ 1/0.85 mm. These are conditions at different k, so they are not contradictory a priori.
5. **Where instability first appears.** With σI > σE, stability is lost first at k ≠ 0 (Huang 2019; Rosenbaum & Doiron 2014; Ermentrout & Cowan 1979); slow inhibition pushes toward the oscillatory (trace) instability. Strong modular amplification in a linear model means det(k*) → 0 (Supp. Fig. 6). Phase 1 must track both det(k*) and tr(k*), with τI/τE as a parameter.
6. **A second route: non-normal amplification.** Balanced amplification (Murphy & Miller 2009) amplifies E–I difference patterns without an eigenvalue near 1. In a CD network, where wEI·wIE is large, this transient/non-normal gain could make modular spontaneous patterns without approaching the static instability. Worth a metric in S5 (e.g. the noise-driven power |R(k)|² vs the eigenvalue-based prediction).
7. **Heterogeneity matters for matching data.** The Smith/Kaschube models fit spontaneous statistics (dimensionality, correlation range) only with heterogeneous, anisotropic kernels (Smith 2018: H = 0.8; Mulholland 2024: h = 0.4). An isotropic sheet answers whether the spectrum peaks at the right k; matching correlation range and dimensionality may need heterogeneity, which belongs in Phase 2.

## Scoping calculation (new, not from the literature)
`src/s2_q1_scoping_spectra.py`, 2D isotropic linear sheet, published weights, ρE = ρI = 1, σE = 250 µm:

| Set | σI/σE | Peak wavelength | Peak response vs high-k response | min det over k |
|---|---|---|---|---|
| Fig. 4b LELI | 1.5 | 1.86 mm | 9.8× | 0.20 |
| Fig. 4c CD | 1.5 | 0.96 mm | 1.24× | 0.88 |
| Fig. 4c CD | 1.8 | 1.10 mm | 1.42× | 0.75 |
| Fig. 4c CD | 2.0 | 1.19 mm | 1.56× | 0.68 |

(Fig. 4b weights are unstable at σI/σE = 1.8 and 2.0.)

Reading: the published CD set is already band-pass with its peak near the measured wavelength, but the amplification is weak (power gain ~1.5×) because det stays far from 0. The published LELI set amplifies strongly but at ~1.9 mm, twice the data, under the paper's σE ≈ 250 µm mapping. So Q1 in Phase 1 is a question of amplification strength, not of wavelength: can det(k*) approach 0 while det(0) stays large enough for Eq. 1? A rough condition to test in S5–S6: higher ρE·wEE at k* without breaking wEE(wII + 1/ρI) < wEI·wIE, which favours larger σI/σE (k* moves to where W_EI·W_IE has decayed but W_EE has not). These numbers are a sanity check, not a result.

## Open questions this sets for Phase 1
- Does any CD set reach det(k*) ≤ ~0.1 (strong selective amplification) while satisfying all five CD criteria, and at what σI/σE?
- Is the σE ≈ 250 µm mapping (from fitting the 150/600 µm windows) compatible with a 0.85 mm wavelength for the LELI reference? If not, Q1 comparisons should report wavelengths in σE and in mm under both mappings.
- Do E and I spectra peak at the same k (Mulholland 2021 constraint)?
- How much modularity comes from non-normal amplification vs eigenvalue proximity?
- Prediction to carry forward: in a CD + modular set, single-cell influence should show a positive return near one wavelength (plan Phase 1), beyond the paper's 750 µm FOV.
