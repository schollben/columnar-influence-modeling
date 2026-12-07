"""T0 (two-layer plan): 2D two-layer cell network, untuned L4 and feedforward, tuned L2/3 recurrence.

Question: with L4 supplying shared noisy input, how do L2/3 noise correlations depend on distance
and orientation similarity, and how do they relate to influence (which L4 cannot change without
feedback at fixed gains)?

Settings (D4 no feedback, D5 FF to E only, D15 L4 = L2/3 set: all Ben, 2026-12-07):
- Grid 12 sigma_E periodic, 30 x 30 sites (dx 0.4), orientation map period 3.5 sigma_E.
- L2/3: 8 E + 2 I cells per site, kappa ~ Beta(3, 2) per cell (E and I outputs), CD (Fig. 4c) and
  ISN+CD sets at Fig. 4i low and high gains.
- L4: 6 E + 2 I per site, recurrent weights and gains = the L2/3 set (D15, Ben 2026-12-07), untuned.
- F: L4 E -> L2/3 E only (D5, Ben 2026-12-07), Gaussian sigma_F = sigma_E, wFE = 1, untuned (kappaF 0). No feedback.
- Noise: private white noise inside the gains, sig23 = 1 per L2/3 cell. L4 noise sig4 is set by q, the
  ratio of shared (L4) to private input variance at an L2/3 cell before L2/3 recurrence:
  q = mean_i (F C4 F^T)_ii / sig23^2. (With sig4 = sig23 per cell, dense F averages over ~100 L4 cells
  and q ~ 0.002: shared input is negligible. So q, not sig4, is the parameter; D8.)
Conditions for noise correlation: private (L2/3 noise only = one-layer, as E5 A), FF only
(L4 noise, W23 = 0), full at q = 1 (both noises, recurrence on), shared part of full; full at q = 0.25, 4.
Influence: rate injection (input inside gain = rho_E x these, E targets).

Outputs: figures/t0_two_layer_noise.png, figures/t0_two_layer_noise.csv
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
from two_layer import build  # noqa: E402

FIG = Path(__file__).resolve().parents[1] / "figures"
BINS = np.arange(0, 5.01, 0.4)
ISO, ORTHO = np.radians(20), np.radians(70)


def pair_stats(t, n_cells=1500, n_targets=150, seed=0):
    rng = np.random.default_rng(seed)
    a = t.l23
    cells = rng.choice(a.NE, n_cells, replace=False)
    out = {}
    C_ff = t.noise_cov_sub(cells, 0.0, 1.0, recurrent23=False)["C"]
    v = np.mean(np.diag(C_ff) / a.gains[cells] ** 2)         # shared input variance per unit sig4^2
    out["q_at_equal_sigma"] = float(v)
    sig4 = lambda q: np.sqrt(q / v)
    C_full = t.noise_cov_sub(cells, 1.0, sig4(1.0), recurrent23=True)
    nc = {"private": t.corr(C_full["C_private"]),
          "FF only": t.corr(C_ff),
          "full": t.corr(C_full["C"])}
    for q in (0.25, 4.0):
        nc[f"full q={q:g}"] = t.corr(t.noise_cov_sub(cells, 1.0, sig4(q), recurrent23=True)["C"])
    d = np.diag(C_full["C"])
    nc["shared part (full)"] = C_full["C_shared"] / np.sqrt(np.outer(d, d))
    out["shared_frac_var"] = float(np.mean(np.diag(C_full["C_shared"]) / d))
    iu = np.triu_indices(n_cells, 1)
    dist = a.dist(cells[:, None], cells[None, :])[iu]
    dth = a.dtheta(cells[:, None], cells[None, :])[iu]
    out["nc"] = {k: v[iu] for k, v in nc.items()}
    out["dist"], out["dth"] = dist, dth
    # influence: targets = first n_targets of cells, onto all sampled cells (excluding self)
    tg = cells[:n_targets]
    R = t.influence(tg, "rate")["L23"][cells]            # (n_cells, n_targets)
    ii, jj = np.meshgrid(np.arange(n_cells), np.arange(n_targets), indexing="ij")
    m = ii != jj
    out["psi"] = R[m]
    out["psi_dist"] = a.dist(cells[ii[m]], tg[jj[m]])
    out["psi_dth"] = a.dtheta(cells[ii[m]], tg[jj[m]])
    out["psi_nc"] = {k: v[np.ix_(np.arange(n_cells), np.arange(n_targets))][m] for k, v in nc.items()}
    return out


def binned(x, y, bins=BINS):
    idx = np.digitize(x, bins) - 1
    return np.array([y[idx == b].mean() if np.any(idx == b) else np.nan for b in range(len(bins) - 1)])


def partial_r(x, y, d, bins=BINS):
    idx = np.digitize(d, bins) - 1
    ok = (idx >= 0) & (idx < len(bins) - 1)
    xr, yr = x[ok].copy(), y[ok].copy()
    for b in np.unique(idx[ok]):
        s = idx[ok] == b
        xr[s] -= xr[s].mean(); yr[s] -= yr[s].mean()
    return float(np.corrcoef(xr, yr)[0, 1])


def main():
    FIG.mkdir(exist_ok=True)
    rows, results = [], {}
    for set_name in ("CD (Fig. 4c)", "ISN+CD (S4)"):
        for gains in ("low", "high"):
            t0 = time.time()
            t = build(set_name, gains)
            lam = t.max_eig()
            st = pair_stats(t)
            results[(set_name, gains)] = st
            near = st["dist"] < 1.0
            for k, v in st["nc"].items():
                iso = v[near & (st["dth"] < ISO)].mean()
                ortho = v[near & (st["dth"] > ORTHO)].mean()
                rows.append(dict(set=set_name, gains=gains, condition=k,
                                 lam_L23=round(lam["L23"], 3), lam_L4=round(lam["L4"], 3),
                                 nc_0_0p4=round(float(v[st["dist"] < 0.4].mean()), 4),
                                 nc_1_2=round(float(v[(st["dist"] > 1) & (st["dist"] < 2)].mean()), 4),
                                 nc_3_5=round(float(v[(st["dist"] > 3) & (st["dist"] < 5)].mean()), 4),
                                 nc_iso_lt1=round(float(iso), 4), nc_ortho_lt1=round(float(ortho), 4),
                                 r_psi_nc_partial=round(partial_r(st["psi"], st["psi_nc"][k], st["psi_dist"]), 3),
                                 r_psi_dth_partial=round(partial_r(st["psi"], np.cos(2 * st["psi_dth"]), st["psi_dist"]), 3),
                                 shared_var_frac_q1=round(st["shared_frac_var"], 3),
                                 q_at_equal_sigma=round(st["q_at_equal_sigma"], 4)))
            print(set_name, gains, lam, f"{time.time() - t0:.0f}s", flush=True)

    with open(FIG / "t0_two_layer_noise.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)

    conds = ["private", "FF only", "full q=0.25", "full", "full q=4", "shared part (full)"]
    cols = {"private": "#4c72b0", "FF only": "#dd8452", "full": "#222222", "full q=0.25": "#999999",
            "full q=4": "#8172b3", "shared part (full)": "#55a868"}
    keys = list(results)
    fig, ax = plt.subplots(3, 4, figsize=(15, 10), constrained_layout=True)
    xc = (BINS[:-1] + BINS[1:]) / 2
    for c, key in enumerate(keys):
        st = results[key]
        a0, a1, a2 = ax[0, c], ax[1, c], ax[2, c]
        for k in conds:
            a0.plot(xc, binned(st["dist"], st["nc"][k]), color=cols[k], label=k if k != "full" else "full q=1")
        a0.axhline(0, color="0.7", lw=0.5)
        a0.set_title(f"{key[0]}, {key[1]} gain")
        a0.set_xlabel("distance (σE)"); a0.set_ylabel("noise corr (E–E)"); a0.set_yscale("symlog", linthresh=0.01)
        for k, ls in (("full", "-"), ("private", ":")):     # full = q 1
            v = st["nc"][k]
            a1.plot(xc, binned(st["dist"][st["dth"] < ISO], v[st["dth"] < ISO]), ls, color="#c44e52", label=f"{k} iso")
            a1.plot(xc, binned(st["dist"][st["dth"] > ORTHO], v[st["dth"] > ORTHO]), ls, color="#4c72b0", label=f"{k} ortho")
        a1.axhline(0, color="0.7", lw=0.5)
        a1.set_xlabel("distance (σE)"); a1.set_ylabel("noise corr, iso (<20°) vs ortho (>70°)")
        pd, pdt, psi = st["psi_dist"], st["psi_dth"], st["psi"]
        a2.plot(xc, binned(pd[pdt < ISO], psi[pdt < ISO]), color="#c44e52", label="iso")
        a2.plot(xc, binned(pd[pdt > ORTHO], psi[pdt > ORTHO]), color="#4c72b0", label="ortho")
        a2.plot(xc, binned(pd, psi), color="k", label="all")
        a2.axhline(0, color="0.7", lw=0.5)
        a2.set_xlabel("distance (σE)"); a2.set_ylabel("influence E→E (rate inj., per cell)")
    ax[0, 0].legend(fontsize=8); ax[1, 0].legend(fontsize=7); ax[2, 0].legend(fontsize=8)
    fig.suptitle("T0: two-layer 2D cell network. L4 untuned, recurrent E–I = L2/3 set; FF to L2/3 E only; "
                 "L2/3 tuned (κ~Beta(3,2)); no feedback; q = shared/private input variance. Influence is identical to one-layer.", fontsize=10)
    fig.savefig(FIG / "t0_two_layer_noise.png", dpi=130)


if __name__ == "__main__":
    main()
