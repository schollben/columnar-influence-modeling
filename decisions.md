# Decisions

| Date | Decision | Reason |
| --- | --- | --- |
| 2026-12-04 | Project lives in Dropbox beside the paper (`2poptostim/modeling/`) | Ben's choice; keeps data and paper close |
| 2026-12-04 | All new work is 2D; the published 1D model stays as reference | Map, long-range connections and modular activity need 2D; isotropic spectra are the same as 1D |
| 2026-12-04 | No 1D spiking model | Ben dropped it; 2D rate models come first, spiking later |
| 2026-12-04 | Order: analytic, then rate with map, then spiking, each behind a gate | Answer each question at the lowest cost first |
| 2026-12-04 | Explorer keeps illustrative weights (wEE 1, wEI = wIE 3, wII 2.5, σI/σE 1.5) | Ben: keep as is; the page says they are not fitted values |
| 2026-12-04 | Project moved to git repo `~/Documents/claude/columnar-influence-modeling`; data and paper stay in Dropbox `2poptostim/` | Ben's choice; version control and GitHub backup. Dropbox `modeling/` copy left as is |
| 2026-12-04 | Zenodo code vendored unmodified in `vendor/influence_mapping/` | MIT license; adapt copies in `src/` |
| 2026-12-04 | Compute: Phases 1–3 (rate models) on the lab Linux machines; Phase 4+ (spiking) on Ben's lab workstation (high CPU/RAM, 2 coupled GPUs, 48 GB VRAM), planned with Brian2CUDA on one GPU (~10⁶ neurons, ~10⁹ synapses); Alpine only as fallback | Rate models are cheap with FFT kernels; 48 GB holds ~10⁹ synapses at 10–20 B each, the scale the plan expects |
| 2026-12-04 | Workflow: clone the repo on the workstation; threads push code; runs happen there by hand or via a Remote Control session; raw results stay gitignored, summaries are committed | Keeps heavy outputs off GitHub while results stay reproducible from committed code |
| 2026-12-04 | Reference parameters = the published code's (Zenodo `Model/model_params.py`, `demos/helpers.py`), below | S1 reproduced Fig. 4 and 5 from them; see `notes/s1-reproduction-2026-12-04.md` |
| 2026-12-04 | Environment: Python 3.12, `env/requirements-py312.txt` (release pins, except statsmodels 0.15.0) | statsmodels 0.14.4 does not import with scipy 1.17.1 |
| 2026-12-04 | Optogenetic input: carry both conventions and report both (rate injection (1 − GW)⁻¹GW·h, SI Eqs. 39/67/76; input inside gain (1 − GW)⁻¹GW·G·h, SI Eq. 34) | Ben's choice; the published code mixes them (Fig. 4g vs 4i–j, Fig. 5), so every influence result shows where the choice matters |
| 2026-12-04 | E–I tuning selectivity κ: drawn from a distribution we define (shape and range to be set), not free and not fit to lab data | Ben; predictions reported over that distribution |
| 2026-12-04 | Q3: iso-orientation patchy long-range E→E/E→I only; ignore retinotopy unless it proves unavoidable | Ben; keeps Q3 focused on orientation-specific coupling |
| 2026-12-04 | No data fitting. Lab data not used; values from Gordon Smith's papers only set plausible parameter ranges (e.g. modular wavelength, patch spacing) | Ben; goal is theoretical predictions and model exploration |
| 2026-12-04 | No GLM pipeline validation; project goal is theoretical predictions and model exploration, not fitting to the experimental pipeline | Ben; future ensemble experiments will not use the GLM |
| 2026-12-05 | Phase 1 code is our own NumPy FFT module (`src/sheet2d.py`), not a published package | Survey (`notes/s4-survey-2d-models-2026-12-05.md`): Chau et al. 2025/2026 (niarb) is closest but mouse (no map), fit-centred, heavy PyTorch stack; SSN codes use dense matrices or are GPL/unlicensed. Use Chau et al. as an analytic cross-check; Obeid & Miller and Huang & Doiron as references for maps, long-range, spiking |
| 2026-12-05 | 2D CD criteria: disc (area-weighted) means within 0.6 and 2.4 sigma_E, target site included, minimum away from target (> 0.1 sigma_E), value at 2.4 sigma_E; stability at all grid k | Direct 2D analogue of the published code's windows; area weighting is what pooling uniformly spread cell pairs measures |
| 2026-12-05 | A citation counts as verified only if its DOI resolves to a registry record (Crossref/OpenAlex) or PMC/publisher page matching authors, year, title, journal, volume, pages | Three DOIs recalled from memory were wrong; memory alone is not a source |
| 2026-12-05 | Literature values in `lit/` are candidates until S3 checks each against its figure/table | They were extracted from full text by an automated reader |
| 2026-12-05 | Report modular wavelengths in σE and in mm, and flag the σE ≈ 250 µm mapping as an assumption for Q1 | Under it the published LELI set peaks at ~1.9 mm, twice the measured ~0.85 mm |
| 2026-12-05 | Threads merge their own PRs once checks pass; no approval from Ben needed | Ben: exploratory project, doesn't want to approve every merge |
| 2026-12-05 | Phase 1 scans use effective parameters a = ρE wEE, b = ρI wII, c = ρEρI wEI wIE, plus σI/σE and τI/τE | det(1−M), E→E influence and all CD criteria depend only on these; gains add no dimension. κ = c/(ab) is gain-invariant |
| 2026-12-05 | Modularity = Λ* of the equal-time E covariance (Lyapunov) in 0.70–0.98 mm, plus either 2 mm correlation ≥ 0.1 (noise smoothing σn = 50 µm) or amplification ≥ 5 with band-pass ≥ 2; zero-frequency spectrum reported alongside | Measured 0.81–0.86 mm ±15%. An isotropic sheet cannot exceed ~0.2 correlation at 2 mm (J0 envelope), so the data's 0.3 is not usable as a threshold here |
| 2026-12-05 | σE mapping (130–300 µm) and τI/τE (0.5–4) are scanned, not fixed | S6: whether any isotropic modular set exists depends on σE; oscillatory stability and covariance depend on τI/τE |
| 2026-12-05 | S4b heterogeneous kernels: per-presynaptic-site anisotropic Gaussians (width, area-preserving aspect, axis, strength), dense LU on 12 sigma_E at dx 0.2; map-linked axis = local preferred orientation, aspect scaled by selectivity | Ben chose random then map-linked; dense solve is exact and fast at 7,200 units; dx 0.2 within 4% of dx 0.1 for isotropic kernels |
| 2026-12-05 | 1D ensemble work (E1–E4) uses the published ring plus an orientation axis: W = w·Gauss(Δx)·vonMises(Δθ), κE 1, κI 0.5 default | Ben: straightforward extension of the paper's ring; on a distance-only ring similarity equals proximity, the θ axis separates them. κ = 0 reproduces the ring exactly |
| 2026-12-05 | Departure from linear summation measured with f(u) = [u]₊², background set so the uniform state has the chosen gains | Linear model sums exactly; minimal nonlinearity that yields the Fig. 4i gains at its operating point |
| 2026-12-05 | Long-range term = iso-orientation Gaussian (σ_lr 6σE, κ_lr 2) on W_EE and W_IE (E→I), ratio wIE_lr/wEE_lr scanned | decisions 2026-12-04 Q3 scope; E→I is wIE in our convention |
| 2026-12-05 | Build orientation-similarity connectivity (S4c) now, ahead of G1, as exploration | Ben (decision card); S4b showed similarity barely matters without recipient-tuning dependence |
| 2026-12-05 | Tuned connectivity form: W = G(distance) × (1 + κ_KL cos 2Δθ), presynaptic column rescaled to keep total weight w_KL | Keeps the integral convention; κ per pathway |
| 2026-12-05 | Tuning strength κ is per cell, drawn from Beta(3, 2) on [0, 1] (median 0.61); E and I outputs always tuned, from the same distribution | Ben: units are not equally tuned; in ferret E and I are similarly tuned |
| 2026-12-05 | Cell-level ring (E5): per-cell output tuning κ ~ Beta(3, 2) on [0, 1], same for E and I, as cosine depth 1 + κ cos 2Δθ; functional coupling = noise correlation, varied by specific E→E assemblies or shared input, independent of tuning | Ben: κ from a distribution (median ~0.6), E and I always tuned and similar in ferret; coupling is likely shared input or specific E connectivity, not tuning |
| 2026-12-05 | Two-layer track: L4 → L2/3 network, optogenetic perturbation in L2/3 only; built simplest first, one component per stage (T0–T7) | Ben; separates tuning, functional coupling and connectivity, each with its own parameter |
| 2026-12-05 | Two-layer model is cell-level (individual cells, per-cell FF inputs); kernel field only as a test | Ben: shared input from sparse feedforward overlap and per-cell heterogeneity exist only at cell level |
| 2026-12-05 | Long-range connectivity: forms (iso-patchy, broad, sparse cell-level) and strength, extent, E→E vs E→I ratio are scanned, not fixed | Ben: strength and extent of long-range E→E and E→I are unknown |
| 2026-12-06 | Two-layer nonlinearity (D10): linear at fixed Fig. 4i gain pairs for T0–T4; per-cell power law r = k[u]₊², gains from the fixed point set by L4 drive, at T5 | Ben (decision card); at fixed gains L4 cannot change influence, so early stages isolate tuning and coupling |
| 2026-12-06 | Two-layer geometry (D1): 2D cell sheet from T0 (12σE periodic square, orientation map, ~9k L2/3 cells, dense solves) | Ben (decision card); follows the all-new-work-is-2D rule |
| 2026-12-06 | Two-layer L4 (D3): recurrent E–I cell layer from T0 | Ben (decision card) |
| 2026-12-06 | Two-layer L4 noise is parametrised by q = shared (L4) / private input variance at an L2/3 cell (before L2/3 recurrence), not by per-cell σ4 | With dense F and equal per-cell noise, q = 0.003 and L4 is invisible; q is the meaningful quantity until sparse FF (T2) sets it via convergence |
| 2026-12-07 | Two-layer D4: no L2/3 → L4 feedback until T8 | Ben (decision card) |
| 2026-12-07 | Two-layer D5: L4 projects to L2/3 E cells only (no feedforward inhibition) | Ben (decision card) |
| 2026-12-07 | Two-layer D15: L4 recurrent weights and gains = the L2/3 set in use (CD 4c or ISN+CD, same gain pair); L4 untuned at T0 | Ben (decision card) |
| 2026-12-07 | Each simulation stage (two-layer T1 onward) runs in its own thread | Ben |
| 2026-12-07 | Two-layer D6/D7: L2/3 tuning is inherited from tuned L4 via the map; L4 → L2/3 is a spatial Gaussian with no orientation term (κF = 0); σ_ff chosen so input spans several columns but is home-dominated; L2/3 E θ = preferred orientation of FF input | Ben. T1 scans σ_ff 0.2–2σE: home-dominated for ≲ 0.5σE; 0.5–0.75σE suggested working range, pending Ben |
| 2026-12-07 | E6 ensembles: n ∈ 1–32, window D ∈ 0–8σE, similar (±15°) vs any θ, assembly vs any targets; non-targets described by distance to ensemble, cos 2Δθ to the mean θ of the targets, and mean noise correlation with the targets | Ben: show size, density, similarity, distance and coupling together at low and high gain |
| 2026-12-07 | E7 readouts: mean non-target E within R of the nearest target (R = 2.4σE primary, 4σE secondary); clustered = 8 co-located, dispersed = 8 uniform in an 8σE window | Ben asked whether clustered suppression and dispersed facilitation can coexist at low gain; the paper's 2.4σE window |

## Published parameters (1D ring, from the code)
All sets: N = 100 E + 100 I on a periodic ring, σE = 10 units, σI/σE = 1.5 (σIE = σE; σEI = σII = 1.5σE), kernels normalised to integral w_KL, wII = 2.5.

| Use | wEE | wEI (I→E) | wIE (E→I) | wII | Gains |
| --- | --- | --- | --- | --- | --- |
| Fig. 4b LELI (`eg_mh`) | 2.49 | 2.39 | 2.39 | 2.5 | ρE = ρI = 1 |
| Fig. 4c CD suppressive (`eg_cross_pop`) | 1.1 | 2.89 | 2.89 | 2.5 | ρE = ρI = 1 |
| Fig. 4d, 4e scan | 0.1–2.6, step 0.1 | √(wEI·wIE) 0.1–3.1, step 0.1, wEI = wIE | | 2.5 | 1 |
| Fig. 4g | as 4c | | | | ρ ∈ {0.3, 0.5, …, 1.5}, input inside gain |
| Fig. 4i | as 4c | | | | low (0.23, 0.32), high (0.43, 1.88), rate injection |
| Fig. 4j | as 4c | | | | ρE 0.01–2 (20), ρI 0.01–2.5 (25) |
| Fig. 4k, 4l (2-pair) | as 4c | | | | γE = 0.012, γI = 0.14 (weak); 1, 1 (strong); 4l points (0.2, 0.2), (0.2, 0.5) |
| Fig. 5f–h (I-stim) | as 4b / 4c; 5h scan step 0.05 | | | | ρ = 0.6, 1.2, rate injection |

Analysis windows: average influence within 2.4σE (24 units), local within 0.6σE (6 units).
