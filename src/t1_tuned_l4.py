"""T1 (two-layer plan): L4-inherited L2/3 tuning with a purely spatial Gaussian L4 -> L2/3 projection.

Ben, 2026-12-07 (D6, D7): L2/3 tuning is inherited from L4 through the columnar map; L4 -> L2/3 is a
Gaussian with distance falloff and no orientation term (kappaF = 0). Its width sigma_ff is set so input
spans several orientation columns but is dominated by the home column; here sigma_ff is scanned.

Setup (T0 settings otherwise): 12 sigma_E periodic sheet, 30 x 30 sites, map period 3.5 sigma_E; L2/3 8E+2I
per site; L4 6E+2I, recurrent weights/gains = L2/3 set (D15), L4 theta = map + 20 deg jitter, output kappa
~ Beta(3, 2), thalamic grating drive 1 + kappa cos 2(theta - s) to all L4 cells; F to L2/3 E only (D5); no
feedback (D4); fixed Fig. 4i gains. Per sigma_ff:
  inherited: L2/3 E theta = preferred orientation of its FF input (D6b), recurrence uses it; L2/3 I keep map + jitter.
  assigned : L2/3 theta = map + jitter regardless of F (T0 / D6a), same F, for comparison.
Readouts: home-column fraction of FF weight (+-22.5 deg of the home map orientation; chance 0.25) and orientation
coherence; FF-input and L2/3 tuned amplitude |z|/m (linear model: can exceed 1); preferred-orientation error vs map;
noise correlation (E-E; private noise, FF-only, full at q = 1) iso (<20 deg) vs ortho (>70 deg), by realised theta;
influence (rate injection, E->E) feature specificity r(psi, cos 2 dtheta | distance) and r(psi, nc | distance).
Outputs: figures/t1_tuned_l4.png, figures/t1_tuned_l4.csv
"""
from __future__ import annotations

import csv
import sys
import time
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from t0_two_layer_noise import BINS, ISO, ORTHO, binned, partial_r  # noqa: E402
from two_layer import build  # noqa: E402

FIG = Path(__file__).resolve().parents[1] / "figures"
SIGMAS = (0.2, 0.3, 0.5, 0.75, 1.0, 1.5, 2.0)
CONFIGS = (("CD (Fig. 4c)", "low"), ("CD (Fig. 4c)", "high"), ("ISN+CD (S4)", "high"))
CHECK_EIG = (0.3, 2.0)


def adiff(a, b):
    d = np.abs(a - b) % np.pi
    return np.degrees(np.minimum(d, np.pi - d))


def stats(t, mode, n_cells=1500, n_targets=150, seed=0):
    a = t.l23
    out = {}
    tu = t.tuning()
    h = t.home_column_fraction()
    E = a.is_E
    out["home_frac"] = float(h["same"].mean())
    out["coherence"] = float(h["coherence"].mean())
    out["ff_depth"] = float(np.median(np.abs(tu["ff"][1][E]) / tu["ff"][0][E]))
    out["l4_depth"] = float(np.median(np.abs(tu["L4"][1][t.l4.is_E]) / tu["L4"][0][t.l4.is_E]))
    if mode == "inherited":
        t.inherit_theta()
        tu = t.tuning()
    zf = tu["ff"][1][E]
    pref_ff = (np.angle(zf) / 2) % np.pi
    pref_r = (np.angle(tu["L23"][1][E]) / 2) % np.pi
    mapth = a.grid.theta_site[a.site[E]]
    out["ff_pref_err"] = float(np.median(adiff(pref_ff, mapth)))
    out["l23_pref_err"] = float(np.median(adiff(pref_r, mapth)))
    out["l23_depth"] = float(np.median(np.abs(tu["L23"][1][E]) / np.abs(tu["L23"][0][E])))
    out["l23_amp_vs_ff"] = float(np.median(np.abs(tu["L23"][1][E]) / np.abs(zf)))
    out["theta_err_vs_map"] = float(np.median(adiff(a.theta[E], mapth)))
    # noise correlations at q = 1 (shared/private input variance, as T0)
    rng = np.random.default_rng(seed)
    cells = rng.choice(a.NE, n_cells, replace=False)
    C_ff = t.noise_cov_sub(cells, 0.0, 1.0, recurrent23=False)["C"]
    v = np.mean(np.diag(C_ff) / a.gains[cells] ** 2)
    sig4 = np.sqrt(1.0 / v)
    Cf = t.noise_cov_sub(cells, 1.0, sig4, recurrent23=True)
    nc = {"private": t.corr(Cf["C_private"]), "FF only": t.corr(C_ff), "full": t.corr(Cf["C"])}
    out["shared_frac"] = float(np.mean(np.diag(Cf["C_shared"]) / np.diag(Cf["C"])))
    iu = np.triu_indices(n_cells, 1)
    dist = a.dist(cells[:, None], cells[None, :])[iu]
    dth = a.dtheta(cells[:, None], cells[None, :])[iu]
    out["nc"] = {k: x[iu] for k, x in nc.items()}
    out["dist"], out["dth"] = dist, dth
    tg = cells[:n_targets]
    R = t.influence(tg, "rate")["L23"][cells]
    ii, jj = np.meshgrid(np.arange(n_cells), np.arange(n_targets), indexing="ij")
    m = ii != jj
    out["psi"] = R[m]
    out["psi_dist"] = a.dist(cells[ii[m]], tg[jj[m]])
    out["psi_dth"] = a.dtheta(cells[ii[m]], tg[jj[m]])
    out["psi_nc"] = {k: x[:, :n_targets][m] for k, x in nc.items()}
    return out


def summarize(st):
    d, th = st["dist"], st["dth"]
    near = d < 1.0
    r = {}
    for k, v in st["nc"].items():
        r[f"nc_{k}_near"] = float(v[d < 0.4].mean())
        r[f"nc_{k}_iso"] = float(v[near & (th < ISO)].mean())
        r[f"nc_{k}_ortho"] = float(v[near & (th > ORTHO)].mean())
        r[f"nc_{k}_far3_5"] = float(v[(d > 3) & (d < 5)].mean())
        r[f"r_psi_nc_{k}"] = partial_r(st["psi"], st["psi_nc"][k], st["psi_dist"])
    r["r_psi_cos2dth"] = partial_r(st["psi"], np.cos(2 * st["psi_dth"]), st["psi_dist"])
    return r


def main():
    FIG.mkdir(exist_ok=True)
    rows, res = [], {}
    for set_name, gains in CONFIGS:
        for s in SIGMAS:
            for mode in ("inherited", "assigned"):
                t0 = time.time()
                t = build(set_name, gains, kappa4=(3.0, 2.0), sigmaF=s)
                st = stats(t, mode)
                res[(set_name, gains, s, mode)] = st
                lam = t.l23.max_eig() if (s in CHECK_EIG and mode == "inherited") else np.nan
                row = dict(set=set_name, gains=gains, sigma_ff=s, mode=mode, lam_L23=round(float(lam), 3),
                           **{k: round(v, 4) for k, v in st.items() if np.isscalar(v)},
                           **{k: round(v, 4) for k, v in summarize(st).items()})
                rows.append(row)
                print(set_name, gains, s, mode, f"{time.time() - t0:.0f}s", flush=True)
                with open(FIG / "t1_tuned_l4.csv", "w", newline="") as f:
                    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    plot(res)


def plot(res):
    xs = np.array(SIGMAS)
    def col(set_name, gains, mode, key, sub=None):
        return np.array([res[(set_name, gains, s, mode)][key] if sub is None else summarize(res[(set_name, gains, s, mode)])[sub] for s in SIGMAS])
    fig, ax = plt.subplots(2, 4, figsize=(17, 8), constrained_layout=True)
    c0 = CONFIGS[0]
    a = ax[0, 0]
    a.plot(xs, col(*c0[:2], "inherited", "home_frac"), "o-", label="home-column fraction of FF weight")
    a.plot(xs, col(*c0[:2], "inherited", "coherence"), "s-", label="orientation coherence")
    a.axhline(0.25, color="0.6", ls=":"); a.axhline(0.5, color="0.8", lw=0.5)
    a.set_xlabel("σ_ff (σE)"); a.set_title("FF input: home column vs spread"); a.legend(fontsize=8)
    a = ax[0, 1]
    a.plot(xs, col(*c0[:2], "inherited", "ff_pref_err"), "o-", label="FF input pref. vs map θ (median °)")
    a.plot(xs, col(*c0[:2], "inherited", "l23_pref_err"), "s-", label="L2/3 rate pref. vs map θ")
    a.set_xlabel("σ_ff (σE)"); a.set_ylabel("°"); a.set_title("preferred orientation error"); a.legend(fontsize=8)
    a = ax[0, 2]
    a.plot(xs, col(*c0[:2], "inherited", "ff_depth"), "o-", label="FF input |z|/m")
    a.plot(xs, col(*c0[:2], "inherited", "l23_depth"), "s-", label="L2/3 rate |z|/m")
    a.plot(xs, col(*c0[:2], "inherited", "l23_amp_vs_ff"), "^-", label="L2/3 |z| / FF |z| (gain on tuned part)")
    a.set_xlabel("σ_ff (σE)"); a.set_title("tuned amplitude (CD 4c, low)"); a.legend(fontsize=8); a.set_yscale("log")
    a = ax[0, 3]
    for cf, c in zip(CONFIGS, ("#4c72b0", "#dd8452", "#55a868")):
        a.plot(xs, col(*cf, "inherited", "shared_frac"), "o-", color=c, label=f"{cf[0][:7]} {cf[1]}")
    a.set_xlabel("σ_ff (σE)"); a.set_title("shared (L4) variance fraction in L2/3 (q = 1)"); a.legend(fontsize=8)
    for j, cf in enumerate(CONFIGS):
        a = ax[1, j]
        for mode, ls in (("inherited", "-"), ("assigned", "--")):
            a.plot(xs, col(*cf, mode, None, "r_psi_cos2dth"), ls, marker="o", color="#c44e52", label=f"r(ψ, cos2Δθ|d) {mode}")
            a.plot(xs, col(*cf, mode, None, "r_psi_nc_full"), ls, marker="s", color="#4c72b0", label=f"r(ψ, nc full|d) {mode}")
        a.axhline(0, color="0.7", lw=0.5)
        a.set_xlabel("σ_ff (σE)"); a.set_title(f"{cf[0]}, {cf[1]} gain: influence relations"); a.legend(fontsize=7)
    a = ax[1, 3]
    for cf, c in zip(CONFIGS, ("#4c72b0", "#dd8452", "#55a868")):
        iso = col(*cf, "inherited", None, "nc_full_iso"); ort = col(*cf, "inherited", None, "nc_full_ortho")
        a.plot(xs, iso / ort, "o-", color=c, label=f"{cf[0][:7]} {cf[1]}")
    a.axhline(1, color="0.7", lw=0.5); a.set_xlabel("σ_ff (σE)"); a.set_title("noise corr iso / ortho (<1σE, full q=1)"); a.legend(fontsize=8)
    fig.suptitle("T1: L2/3 tuning inherited from tuned L4 through a Gaussian FF of width σ_ff (no orientation term); map period 3.5σE", fontsize=11)
    fig.savefig(FIG / "t1_tuned_l4.png", dpi=130)


if __name__ == "__main__":
    main()
