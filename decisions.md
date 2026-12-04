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
