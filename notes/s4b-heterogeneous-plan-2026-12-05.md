# S4b plan: heterogeneous (non-isotropic) Gaussian connectivity (2026-12-05, proposal)

Ben (2026-12-05): S4 should also be run with heterogeneous Gaussian connectivity, not only isotropic, because heterogeneous connectivity is more realistic for orientation maps. This is a proposal. Scope to be agreed before building.

## Scheme
Each presynaptic site j has its own Gaussian, an anisotropic covariance C_j = R(φ_j) diag(a_j²σ², σ²/a_j²) R(φ_j)ᵀ · s_j², normalised so that ∫W_KL = w_KL × d_j:
- s_j sets the width (log-normal around 1);
- a_j ≥ 1 sets the aspect ratio (elongation), with area preserved;
- φ_j sets the elongation axis;
- d_j sets the density or strength (log-normal around 1, mean 1).

E and I kernels each get their own fields; I could also be left isotropic.

Two variants:
1. **Random (no map).** s, a, φ, d are smooth Gaussian random fields with a correlation length ℓ (≈ 0.5–2σE), scanned over a heterogeneity strength η.
2. **Map-linked.** A synthetic ferret-like orientation map is built from a band-pass Gaussian random field with wavelength Λ (range from S3, ≈ 0.8–1 mm ≈ 3.5σE), and φ_j is aligned to the local preferred orientation. Anisotropy is weak near pinwheels and strong in iso-orientation domains, plus the same random s and d. No orientation-similarity weighting yet: that, with κ, stays in Phase 2.

η = 0 must reproduce the S4 FFT results exactly, as a test.

## What it measures
The five CD criteria are evaluated **per target site** instead of once. The outputs are:
- the fraction of targets passing;
- the distribution of local and average E→E influence across targets;
- how each depends on map position (pinwheel vs domain, local anisotropy) and on η.

This gives the parameter region where CD holds for most targets rather than for the mean cell. It uses the same weight scan as S4, at ρ = 1 and the Fig. 4i gains, under both opto conventions (the signs are again convention-independent).

## Method
Translation invariance is lost, so the FFT approach no longer applies.
- **Grid:** 12σE sheet, periodic. A dense solve at dx = 0.1σE gives 28,800 units, which is too large. Use dx = 0.2σE (50 µm): 3,600 sites per population, 7,200 units.
- **Convergence check:** compare against the isotropic FFT at 0.2σE and at 0.1σE.
- **Connectivity:** kernels truncated at about 3.5σ of each kernel's width, stored as a scipy.sparse matrix (roughly 10⁷ nonzeros).
- **Influence:** use a sparse LU factorisation (`splu`) of 1 − GW once per parameter set. Then each target is one back-substitution, so all 3,600 E targets cost about the same as one dense inverse. A dense LU of 7,200 × 7,200 is the fallback (about 0.4 GB, seconds).
- **Stability:** take the rightmost eigenvalues of GW with ARPACK (`eigs`, which='LR'). Check against dense `eig` on a few points, because the matrix is non-normal.
- **Cost:** about 10² parameter sets × a few η values × 2 variants. That fits on the lab Linux machines (decisions.md: Phases 1–3 run there); a GPU is not needed.
