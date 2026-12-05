# S4b: heterogeneous Gaussian connectivity, CD per target cell (2026-12-05)

Plan and scheme: `notes/s4b-heterogeneous-plan-2026-12-05.md`. Ben chose to run the random case first, then the map-linked case.

## Code
- `src/sheet_het.py` builds per-presynaptic-site anisotropic Gaussian kernels on a periodic 2D sheet. Each kernel has its own width s, aspect a (area-preserving), axis φ and strength d. Influence comes from a dense LU solve. Stability comes from ARPACK's rightmost eigenvalues, with a dense eigensolver as fallback; on one heterogeneous case it agreed with dense `eigvals` to 1e-8. It also provides the random-field and synthetic-orientation-map generators and `cd_per_target`.
- `tests/test_sheet_het.py` checks that with s = a = d = 1 the solver equals the S4 FFT sheet to 1e-10 and gives the same criteria for every target.
- Grid: 12σE with dx 0.2σE (60 × 60 sites, 7,200 units). For isotropic kernels, dx 0.2 against dx 0.1 changes local and average influence by at most 4% (Fig. 4c local; the others are within 1.5%), and no criterion flips for the example sets.
- Window edges now exclude sites exactly at the radius (`d < R − 1e-9`), matching the published code's strict `<`. All S4 numbers are unchanged.

## Random heterogeneity (`src/s4b_random.py`, `figures/s4b_random.png`)
Setup: smooth random fields (ℓ = 1σE) for s, a, φ, d, with independent fields for E and I. η is the log-SD of s and d; the aspect is a = exp(η|field|). s is clipped to [0.5, 2] and a to [1, 3]. Two seeds, all 3,600 E targets, wII 2.5, ρ = 1, where the two conventions coincide.

Fraction of E targets passing all five criteria (mean of 2 seeds):

| Set | η 0 | 0.1 | 0.2 | 0.3 | 0.5 |
| --- | --- | --- | --- | --- | --- |
| CD (0.6, 2.8) | 1.00 | 0.98 | 0.85 | 0.77 | 0.68 |
| CD + ISN (2.0, 6.5) | 1.00 | 0.94 | 0.71 | 0.59 | 0.52 |
| Fig. 4c (1.1, 2.89) | 0.00 | 0.20 | 0.34 | 0.38 | 0.38 |
| LELI Fig. 4b (2.49, 2.39) | 0 (stable, λ 0.82) | unstable (λ 1.05–1.13) | unstable | unstable | unstable |

- Heterogeneity turns CD from a property of the network into a fraction of target cells. The loss comes almost entirely from (c), local suppression, with (e) next for CD + ISN. Average suppression and the minimum lying away from the target barely change.
- The local-influence distribution widens with η, and its tails become strongly facilitating for some targets. The median stays negative.
- The published Fig. 4c set fails (c) when isotropic, but heterogeneity makes about 40% of targets pass.
- The near-critical LELI/ISN set (λ = 0.82) becomes unstable at η = 0.1. Heterogeneity pushes the rightmost eigenvalue out. Every CD set stays stable up to η = 0.5, with λ ≤ 0.63.

## Map-linked anisotropy (`src/s4b_maplinked.py`, `figures/s4b_maplinked.png`)
Setup: a synthetic map with Λ = 3.5σE (≈ 0.875 mm). The kernel long axis follows the presynaptic site's preferred orientation. The aspect is a = 1 + α·min(|z|, 2)/2, so a = 1 at pinwheels. Width and strength are not varied. Two variants: only E kernels anisotropic, or E and I.

- **Local E→E influence follows map position.** For the target, local influence correlates with selectivity |z| (r = 0.98 for the CD set, 0.96 for CD + ISN, E aniso, α = 2). Targets near pinwheels are the most suppressive. Targets in strongly selective domain interiors, whose kernels are most elongated, are the least suppressive or are facilitating.
  - CD (0.6, 2.8): 97% of targets locally suppressive.
  - CD + ISN (2.0, 6.5): 67% locally suppressive, so about a third are facilitating.
- With E and I both anisotropic at α = 2, the CD + ISN set is unstable (λ = 1.08). At α = 1 it is stable and 99% of targets pass.
- **Orientation-specific influence.** At 1–2.4σE, E→E influence onto iso-oriented sites is more suppressive than onto orthogonal sites. The gap grows with α (CD + ISN: −0.010 at α = 0 to −0.018 at α = 2, E aniso). The α = 0 value is not zero because of map geometry: iso and orthogonal sites sit at different distances. Only the change with α comes from anisotropy. This uses no orientation-similarity weighting in connectivity; that is Phase 2.

## Caveats
- One map seed, two random seeds, and four or two weight sets, all at ρ = 1. No weight scan yet.
- Elongation is aligned to preferred orientation in cortical coordinates. Without retinotopy this is a modeling choice, not a measured anatomy.
- Stability is computed for τE = τI only.

## Influence vs distance and orientation similarity (`src/s4b_ori_dist.py`, `figures/s4b_ori_dist.png`)
Setup: the paper's Fig. 4c CD weights at the Fig. 4i low gains (0.23, 0.32) and high gains (0.43, 1.88), on the map-linked sheet (E kernels elongated, α = 2; I kernels isotropic). Targets and recipients with |z| < 0.4, i.e. near pinwheels, are excluded. Every remaining E site is stimulated once. Influence is pooled into bins of distance (50 µm) × |Δθ| (10°). Both conventions are shown; input inside the gain is the rate-injection result × ρE.
- **Low gain:** facilitating out to about 1.1–1.2σE (≈ 290 µm) at every Δθ, then weakly suppressive. This is the 2D local-criterion failure from S4. Iso-oriented recipients are slightly more facilitating at 50 µm, cross zero earlier (≈ 1.1 vs 1.25σE), and are slightly more suppressed at 1.5–2.5σE.
- **High gain:** suppressive from ≈ 100 µm outward, with the minimum near 1.2–1.5σE (300–375 µm). The only facilitation is in iso-oriented recipients within 50–100 µm. At 0.5–2.5σE, orthogonal recipients are a little less suppressed than iso-oriented ones. The zero crossing moves out to ≈ 3.7σE.
- Orientation dependence is weak compared with distance dependence: about 10–20% of the peak influence. It comes only from kernel elongation, because connectivity has no orientation-similarity weighting. The isotropic control (dashed) shows the residual effect of map geometry alone.

### Update: I kernels follow each site's E shape (Ben, 2026-12-05)
I kernels now use the same axis and aspect as the E kernel of the same site, scaled by σI/σE (a Turing / LELI arrangement). This replaces "E aniso only" as the default. Figures: `figures/s4b_ori_dist_a1.png` and `_a2.png`. Every set stays stable (λ ≤ 0.07).
- **Low gain:** the picture is the same as before. Facilitation extends to ≈ 1.45σE (≈ 360 µm) at α = 2, and beyond that, orthogonal recipients are a little less suppressed than iso-oriented ones.
- **High gain, α = 2:** near the target (0.5–1.2σE), iso-oriented recipients are *less* suppressed than orthogonal ones (−0.020 vs −0.024 at the minimum). The order reverses beyond ≈ 1.7σE.
- Similarity still changes influence by at most ≈ 20%. Connectivity depends on orientation only through each kernel's axis, never through the recipient's tuning, so distance dominates. A larger effect needs connectivity weighted by orientation similarity (blobs that follow iso-orientation domains): the κ of Phase 2.
