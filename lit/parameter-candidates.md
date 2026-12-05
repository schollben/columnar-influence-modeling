# Candidate parameter ranges for S3 (from S2 reading)

Values set plausible ranges only; nothing is fit (decisions.md, 2026-12-04). Values were extracted from the PMC/publisher full text by an automated reader on 2026-12-05; S3 confirms each against the cited figure or table and fills the gaps. "Age" matters: most modular-activity numbers are from P21–P29 ferrets, before eye opening (~P30–P34).

## Modular spontaneous activity (ferret)
| Quantity | Value | Age / condition | Source (location) |
|---|---|---|---|
| Wavelength, E (V1) | 0.81 mm [0.77–0.90] | P23–29 | Mulholland 2021, Results "Precise spatial alignment", Fig. 4e |
| Wavelength, I (V1) | 0.84 mm [0.70–0.96]; not different from E (p = 0.85) | P23–29 | Mulholland 2021, same |
| Wavelength, opto-evoked (uniform drive) | 0.82 ± 0.01 mm (SD within animal 0.15 mm), n = 8; "highly similar" to spontaneous | P23–29 | Mulholland 2024, Results |
| Wavelength across areas | V1 0.86 ± 0.02; S1 0.83; A1 0.84; PPC 0.87; PFC 0.92 (units mm, per Powell 2025 Intro "wavelengths near 1 mm") | P21–24 | Powell 2024, Results |
| Wavelength over development | "decreased slightly but significantly with age"; per-age values only in Fig. 4b | P21–24, P27–32, P39–43 | Powell 2025, Results Fig. 4b (S3: read figure) |
| Model wavelength used | Λ ≡ 1 mm | model | Smith 2018, Fig. 7 caption |
| Correlation range | significant to ≥2 mm (1.8–2.2 mm ring vs surrogates), 10/10 animals after eye opening | P21 to EO+5 or more | Smith 2018, Results and Methods |
| Correlation strength at 2 mm (V1) | 0.30 ± 0.02 (n = 5) | P21–24 | Powell 2024, Fig. 2B |
| Correlation "spatial extent" | 1.04 ± 0.12 mm (control) vs 1.13 ± 0.20 mm (LGN muscimol) | young | Smith 2018, Fig. 6 (S3: confirm how extent is defined) |
| Spontaneous vs orientation map | r_OP = 0.42 ± 0.03 (n = 8); prediction holds from pixels > 2.4 mm away | ≥ EO+5 | Smith 2018, Fig. 2, Supp. Fig. 5 |
| Dimensionality | 13 ± 3 PCs for 75% variance | young | Smith 2018 |
| Noise correlation reaches baseline | ~300 µm | adult, this paper | Paper Supp. Fig. 4 (plan constraint table) |

## E–I kernel widths and model reference values
| Quantity | Value | Source |
|---|---|---|
| σI/σE, published network | 1.5 (Fig. 4b–g); code `model_params.py` uses 1.8 | Paper SI §1.2; notes/open-decisions |
| σE mapping | 0.6σE ≈ 150 µm, 2.4σE ≈ 600 µm, so σE ≈ 250 µm | Paper, CLAUDE.md |
| LE/LI kernel, Smith 2018 | κ = σ_I/σ_E = 2, ⟨σ1⟩ = 1.8 (Λ units via Eq. 20), γ = 1.02, heterogeneity H = 0.8, input modulation η = 0.01 | Smith 2018 Methods Eqs. 18–21, Fig. 7c |
| LE/LI kernel, Mulholland 2024 | σ1 = 1.8 px, σ2 = 3.6 px (κ = 2), Λ = 11.76 px, max eigenvalue 0.99, heterogeneity h = 0.4 | Mulholland 2024 Methods |
| DoG wavelength formula (equal integrals) | Λ² = π²σ1²(κ² − 1)/ln κ; checked: σ1 = 1.8, κ = 2 gives 11.76 | Smith 2018 Eq. 20; Mulholland 2024 |
| Implied σE for Λ = 0.85 mm with an equal-integral DoG | κ = 1.5: σE ≈ 154 µm; κ = 2: σE ≈ 130 µm (computed from the formula above) | derived here |

The last row shows the tension noted in `q1-modularity.md`: a pure DoG at the measured wavelength needs σE ≈ 130–155 µm, below the paper's σE ≈ 250 µm. The E–I network wavelength also depends on the weights, so S5 should compute it directly.

## Inhibitory tuning (sets κ range, decisions.md)
| Quantity | Value | Source |
|---|---|---|
| Orientation selectivity (1 − CV) | GAD+ 0.46 ± 0.23, SOM+ 0.34 ± 0.20, PV+ 0.48 ± 0.25, Exc 0.52 ± 0.22 | Wilson 2017 |
| I selectivity vs local map | not predicted by local map homogeneity (GAD+ Spearman r = 0.04, p = 0.83, n = 35) | Wilson 2017 |
| GABAergic bouton tuning vs local map | no co-tuning (n = 141 boutons); 3/8 FOVs co-tuned above chance | Scholl 2019 |
| I input to E cells | equal fractions from co-tuned and differently tuned domains | Scholl 2019 |

## Long-range horizontal connections (Q3, Phase 3)
| Quantity | Value | Source |
|---|---|---|
| Extent (ferret) | "several millimeters"; patchy | Ruthazer & Stryker 1996, abstract |
| Development (ferret) | no patchiness at P21; clustering by P27; refinement P34–36 | Ruthazer & Stryker 1996 |
| Development (ferret, slices) | branches ~P26; clusters by P34; adult-like by P45 | Durack & Katz 1996 |
| Iso-orientation linking (ferret) | clustered connections link iso-orientation columns at eye opening | Weliky & Katz 1994 |
| Extent (tree shrew) | 2–5 mm; median max 1.77 mm along the preferred axis vs 1.16 mm orthogonal | Bosking 1997 |
| Specificity onset (tree shrew) | orientation and axial specificity strongest beyond ~500 µm | Bosking 1997 |
| Iso-orientation fraction (tree shrew) | 57.6% of boutons at sites within ~35° of the injection-site preference (angle garbled in the text extraction; confirm) (range 48–73%) vs ~39% by chance | Bosking 1997 |
| Axial anisotropy (tree shrew) | ~4× more terminals along the preferred-orientation axis | Bosking 1997 |
| Bouton patch size (tree shrew) | ~400 × 250 µm | Bosking 1997 |
| Patch spacing (ferret) | **not found yet**; expected to track map wavelength (~0.8–1 mm). S3: read Ruthazer & Stryker 1996 and Durack & Katz 1996 full text | – |
| Like-to-like strength | evidence for broader "like-to-all" rules; argues against κ_LR → 1 | Chavane 2022 |

## Map statistics
| Quantity | Value | Source |
|---|---|---|
| Pinwheel density per Λ² (ferret) | 3.15 [3.08, 3.22]; all species 3.14 | Kaschube 2010 |
| Adult ferret column spacing | **not found yet** (Kaschube 2010 reports per-animal sizes only in Fig. 2A; candidates Chapman 1996, Rao 1997) | S3 |

## Gaps for S3
Adult ferret map wavelength and horizontal patch spacing in mm; per-age wavelength from Powell 2025 Fig. 4b; how Smith 2018 defines correlation "spatial extent"; L2/3 density and E:I ratio (plan constraint table).
