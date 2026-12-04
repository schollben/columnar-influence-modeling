# Review of the published models (2026-12-04)

Scope: the 1D linearized E–I network (main text Fig. 4–5, SI §1–7) and the 2-pair reduced model (SI §5.2–5.4).

## Verified
- Full-model influences (SI Eqs. 13, 18, 39–42, 60–79) re-derived symbolically: correct.
- 2-pair model Eq. 55–57 and Eq. 50 match a direct 4×4 inverse; γI = γE^(σE²/σI²) gives 0.14 for γE = 0.012 at σI/σE = 1.5.
- The CD condition is the effective E→E weight, after integrating out I, being negative: ρE·wEE − ρEρI·wEI·wIE/(1 + ρI·wII) < 0, i.e. M_EE < det(M) with M = GW.

## Issues, most important first
1. Input convention. SI Eq. 34 puts optogenetic input inside the gain; Eqs. 39/67/76 and the reduced model treat it as a rate injection. Signs unchanged; magnitudes gain an extra factor ρ of the target. With input inside the gain, net I-E influence ≈ −hI·wEI/(wEI·wIE − wEE·wII) for strong cross-coupling, which is gain-invariant and would explain contrast-invariant I-E data.
2. The I-stim experiment is a weak test of CD. Net I-E is suppressive in every stable network (Eq. 63); "I-E more suppressive than E-E" assumes hI = hE. Stronger: exact identity ψ̃EE/hE = ρE·W̃EE(1 + ρI·W̃II)/det + ρI·W̃IE·ψ̃IE/hI; at k = 0 the ratio ψ̄EE/ψ̄IE = (hE/hI)(ρI·wIE − wEE(1 + ρI·wII)/wEI) is positive exactly in the CD regime.
3. Inside the CD regime wEE·wII < wEI·wIE, so I-I influence is suppressive for every ρE. The Discussion's inference that contrast acts mainly through ρI does not follow from I-I data.
4. Gains are free parameters, not solved from a nonlinear fixed point (Fig. 4i uses (0.22, 0.32) → (0.43, 1.88); Fig. 4l and 4g use other choices).
5. In the full model "functional coupling" γE(x) ∝ WEE(x) is a monotone function of distance, so Fig. 4i is Fig. 4g replotted. Noise correlations could be computed from C(k) = R·Σ·R†.
6. Stability is stated only at k = 0 (SI Eqs. 9–10); it needs det > 0 and tr < 0 at all k. Scan (wII = 2.5): k > 0 instabilities exist at σI/σE = 1.75 or ρ = 1.5, but none inside the CD region.
7. CD may not exclude modularity: many CD, stable parameter sets have an E-response spectrum peaking at k > 0; at σI/σE = 2 the peak was near k ≈ 0.18/σE (period about 1.3 mm). Rough exploratory result.
8. Reduced model: γI derived from Gaussian distance although "distance is not required"; the a_L factors make switch positions depend on σ units; at γ = 1 every unit has a full-strength self-connection.
9. 1D vs 2D: k-space conditions carry over; real-space shape criteria do not.
10. p-values on deterministic model output (Fig. 4g, 4j).

## Data-to-model issues
- Averaging only |d′| > 1 pairs biases "net influence"; show unfiltered means.
- GLM: called Poisson but fit by squared error; L2 term not squared; d′ subtracts the sham mean from an already sham-corrected estimate.
- Exponential link: influence in rate units scales with the nontarget's rate.

## Small fixes in the paper
SI §3 says four criteria but lists five; "(fig)" placeholder should be Supp. Fig. 9; Discussion "Fig. 4f" should be 4e; "Fig. 5a" for the I-I prediction should be Supp. Fig. 13; local window 20–200 µm (main) vs 150 µm (SI); ISN condition is ρE·wEE > 1 in general; no parameter table for Fig. 4c.

## Key definitions used in the explorer
- Stability (per 2×2 pattern): det J > 0 and tr J < 0, J = −1 + M. det(1 − M) = det J is the denominator of every influence.
- ISN: largest eigenvalue of ρE·W_EE above 1 (inhibition frozen). 2-pair: ρE·aE·wEE(1 + γE) > 1; full model: ρE·wEE > 1. Equivalent to the paradoxical effect: I rate change (1 − λ)/det < 0.
- At γE = 1 the switch depends only on ρI (horizontal in gain space); ISN depends only on ρE (vertical).
