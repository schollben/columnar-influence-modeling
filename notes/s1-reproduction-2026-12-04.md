# S1: Reproduction of the published model (2026-12-04)

Code: `vendor/influence_mapping/` (Zenodo release, v1.0.0, MIT, unmodified). Environment: Python 3.12.3, `env/requirements-py312.txt`.

## How to rerun
- `python src/s1_run_published_demos.py` runs `demos/fig4.ipynb` and `demos/fig5.ipynb` on a temp copy, saves `figures/s1_run_published_demos_fig4.png` / `_fig5.png`, and diffs every cell's text output against the released notebook. About 5 min (fig4) + 10 min (fig5) on CPU.
- `python src/s1_fig4l_reduced_model.py` makes `figures/s1_fig4l_reduced_model.png` (Fig. 4l, not in the release).

## Result
| Paper panel | Notebook panel | Outcome |
| --- | --- | --- |
| 4b, 4c (connectivity, influence vs distance) | b/b1, c/c1 | Matches paper and released output |
| 4d (avg E-E influence scan) | d | Matches; example values b = 0.04931, c = -0.01281 agree with the release to 1e-7 (float32) |
| 4e (Cross-Dominant Suppressive region) | e | Matches |
| 4g (gain sweep) | g | Matches |
| 4h, 4i (functional coupling, influence vs coupling) | h, i | Matches |
| 4j (slope map) | k | Matches |
| 4k (2-pair reduced model maps) | l, m | Matches |
| 4l (2-pair influence vs coupling) | not in notebook | Release loads `NC3.npy`/`NC4.npy` (not shipped, hard-coded local paths). Recomputed from the same closed form: low gain rises from -0.008 to +0.018, high gain falls to about -0.06. Matches the printed panel |
| 5f, 5g (I-E influence vs distance, LELI and CD) | f, g | Matches |
| 5h (avg I-E influence scan, rho 0.6 / 1.2) | h | Same regions and boundaries; colour saturation looks different from the printed panel, and the printed colourbar says "E-E" where it should say "I-E" |

Environment deviation: `statsmodels==0.14.4` (pinned in the release) fails to import with `scipy==1.17.1` (`_lazywhere` removed). `statsmodels==0.15.0` fixes it; no numerical effect seen.

## What the code actually does (relevant to our conventions)
- Ring of N = 100 E and 100 I units, periodic, sigma_E = 10 units (ring = 10 sigma_E, about 2.5 mm). Weight matrix rows = post, columns = pre: `[[EE, EI],[IE, II]]`, `EI` = I->E. Kernels `w/(sqrt(2 pi) sigma) exp(-x^2/2 sigma^2)`, width set by the presynaptic population (sigma_IE = sigma_E, sigma_EI = sigma_II = 1.5 sigma_E). Same as our convention.
- Linear steady state: `r = (1 - G W)^-1 (G W_ff inp + G_opto h)`; influence = response minus h at the target. Stability = max Re eig(GW) < 1 (valid for tau_E = tau_I).
- **Input convention is mixed across figures** (review issue 1):
  - Fig. 4b-e: gain 1, so conventions coincide.
  - Fig. 4g (`slope` = rho): opto input is multiplied by rho, i.e. input inside the gain (SI Eq. 34). Magnitudes carry an extra factor rho.
  - Fig. 4i, 4j (`slope_e`, `slope_i`): `get_opto_slope` multiplies opto by `self.slope`, which defaults to 1 when only `slope_e/slope_i` are given, so input is a rate injection (SI Eqs. 39/67/76). Checked: with rho_E = rho_I = 0.5 the two paths differ by exactly 0.5.
  - Fig. 5f-h: `slope` = rho, then divided by rho, i.e. rate injection.
- **Fig. 4e uses four criteria, not five**: mean influence < 0 within 2.4 sigma_E, mean < 0 within 0.6 sigma_E, stable, and minimum located beyond 1 unit (0.1 sigma_E). "Suppression at 2.4 sigma_E" (criterion iv in the text) is not checked.
- Fig. 4i uses rho_E = 0.23 (caption says 0.22).
- Functional coupling (Fig. 4h-j) = W_EE row normalised to max 1, as noted in the review (issue 5).
- 2-pair reduced model (`helpers.influence_4n`): weights as `eg_cross_pop`; per-unit factors b = 1/sqrt(2 pi) for I, a = 1.5 b for E; rho_I grid starts at 0.07.

## Note on `notes/open-decisions-2026-12-04.md`
That note says the published code uses σI/σE = 1.8 and input inside the gain throughout. Checked: 1.8 is only the unused default set (`default_params(kw=None)`); every figure set uses 1.5. Input inside the gain applies only when `slope` is set (Fig. 4g); Fig. 4i–j and Fig. 5 are rate injection (see above).
