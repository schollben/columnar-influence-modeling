# Status

Last updated: 2026-12-04 (after S1)

## Scope
Theoretical predictions and model exploration only: no data fitting, no GLM (decisions.md, 2026-12-04).

## Current phase
Phase 0 (literature and scoping), before gate G0. Next: S2.

## Done
- 2026-12-04: S1. Ran the Zenodo code in Python 3.12 and reproduced Fig. 4b–l and Fig. 5f–h (`src/s1_run_published_demos.py`, `src/s1_fig4l_reduced_model.py`, `figures/`). Notes and code-level findings in `notes/s1-reproduction-2026-12-04.md`; parameters in `decisions.md`.
- 2026-12-04: Reviewed the paper's network and 2-pair models; notes in `notes/model-review-2026-12-04.md`.
- 2026-12-04: Built the two-pair explorer (stability, cross-dominance and ISN panels), `tools/two-pair-explorer.html`.
- 2026-12-04: Wrote the project plan doc and created this folder.

## Next sessions, in order
- [x] S1. Import the published model code, Python 3.12 environment, reproduce Fig. 4 and 5, record parameters. Done 2026-12-04.
- [ ] S2. Verified bibliography, foundations and Q1 (`lit/`), including the Smith-lab papers used in S3.
- [ ] S3. Plausible parameter ranges from Gordon Smith's papers (modular wavelength, correlation range, patch spacing, tuning); no lab data, no fitting.
- [ ] S4. Port to a 2D isotropic sheet; re-check the five CD criteria in 2D.
- [ ] S5. Stability at all spatial frequencies; modularity measures (k*, peak gain, distance to static vs oscillatory instability).
- [ ] S6. Coexistence scan: CD only, modular only, both, neither, unstable.
- [ ] S7. Gate G1 review.

## Blockers and needs from Ben
- None.
