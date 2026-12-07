# Columnar influence modeling

Follow-up modeling project to the paper "Single-cell optogenetic perturbations reveal stimulus-dependent network interactions" (Scholl lab with the Kaschube group). Overview of phases and decision gates: `plan.md`. Full plan: the doc "Columnar Influence Modeling: Project Plan", https://claude.ai/artifact/WArjsRNpf73bs7p4YA8Nof (the doc wins if they differ).

## Questions
- Q1. Can Cross-Dominance (CD) coexist with column-scale modular activity?
- Q2. What happens with ensemble stimulation within one column vs distributed across the orientation map?
- Q3. What changes with an orientation map plus long-range horizontal connections?

## How to work here
- Start every session by reading `status.md` (where things stand, next task) and `decisions.md`; `plan.md` has the phases and gates.
- Take one task per session. Each simulation stage (e.g. two-layer T1, T2, ...) gets its own thread (Ben, 2026-12-07); do not start the next stage in the same thread. End by updating `status.md` (done, next, blockers) and logging any choice in `decisions.md` with its reason.
- Cheap before expensive: analytic, then rate models, then spiking. Do not start a phase before its gate passes.
- Every figure is reproduced by a script or notebook in this folder; save it to `figures/` named after that script.
- Citations go in `lit/` only once checked against the source; mark anything unverified.
- Background on the published model and its known issues: `notes/model-review-2026-12-04.md`.

## Conventions
- Weights w_KL are from population L onto K (paper convention: wEI = I→E). Kernels are Gaussian, width set by the presynaptic population, normalized so the integral of W_KL equals w_KL.
- Gains ρE, ρI are slopes of the transfer function at the operating point.
- Influence = recurrent part of the linear steady-state response (paper SI Eq. 12).
- Optogenetic input: compute and report both conventions. Rate injection h: response (1 − GW)⁻¹GW·h (SI Eqs. 39, 67, 76). Input inside the gain (SI Eq. 34): (1 − GW)⁻¹GW·G·h. Off-target they differ by the target's gain ρ. Label every influence result with its convention.
- Fourier convention: f̃(k) = ∫ exp(−i2πkx) f(x) dx.
- τE = τI = 1 unless stated.
- All new work is 2D; the published 1D model is the reference.
- Distances in units of σE unless stated. Published mapping: 0.6σE ≈ 150 µm and 2.4σE ≈ 600 µm, so σE ≈ 250 µm.

## Where things are
- Paper: local copies in `papers/` (gitignored): MainText.pdf, Supplemental Information.pdf, and main-text LaTeX in `papers/latex/` (read the .tex for equations and text). Originals: `~/Library/CloudStorage/Dropbox/projects/2poptostim/toSubmit/Revisions/`.
- Published model code: Zenodo, doi 10.5281/zenodo.23123963 vendored unmodified in `vendor/influence_mapping/` (MIT; see `vendor/README.md`). S1 reproduction: `notes/s1-reproduction-2026-12-04.md`. Environment: `env/requirements-py312.txt` (Python 3.12).
- Lab data (not used: no data fitting, see `decisions.md`; in Dropbox, not in this repo; data files and PDFs are gitignored): `~/Library/CloudStorage/Dropbox/projects/2poptostim/SummaryInfluenceData*.mat`, `~/Library/CloudStorage/Dropbox/projects/2poptostim/infl_*rates*.h5`, `~/Library/CloudStorage/Dropbox/projects/2poptostim/tuning_*.h5`, `~/Library/CloudStorage/Dropbox/projects/2poptostim/data/ShareData_*.mat`; MATLAB analysis code in `~/Library/CloudStorage/Dropbox/projects/2poptostim/matlab/`.
- Two-pair explorer (illustrative weights): `tools/two-pair-explorer.html`.

## Layout
`src/` code · `tests/` checks · `notebooks/` exploration · `figures/` outputs · `lit/` verified bibliography · `notes/` reviews and working notes · `tools/` standalone pages · `vendor/` third-party code, unmodified
