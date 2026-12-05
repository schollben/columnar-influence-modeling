"""S4c (exploratory, ahead of G1; Ben 2026-12-05): orientation-similarity "blob" connectivity.

W_KL[i, j] = w_KL * G_L(x_i - x_j) * (1 + kappa_KL cos 2(theta_i - theta_j)), each presynaptic
column rescaled to keep its total weight (src/sheet_het.HetSheet.tuned). Footprints become
irregular blobs that follow iso-orientation domains.
Sheet, map, targets and binning as src/s4b_ori_dist.py (12 sigma_E, dx 0.2, map Lambda 3.5 sigma_E,
pinwheels |z| < 0.4 excluded, every remaining E site stimulated once).
Weights: paper Fig. 4c CD set (wEE 1.1, wEI = wIE 2.89, wII 2.5, sigma_I/sigma_E 1.5) at the
Fig. 4i gains low (0.23, 0.32) and high (0.43, 1.88).
Scenarios (kappa = 0.8): untuned; E outputs tuned (EE, IE); E and I outputs tuned (all four).
Base kernels: isotropic, and map-linked elongation alpha = 1 with I following each site's E shape.
Influence shown as rate injection; input inside the gain is the same map times rho_E
(0.23 low, 0.43 high) for an E target.

Usage: python src/s4c_blobs.py -> figures/s4c_blobs_iso.png, figures/s4c_blobs_aniso.png
"""
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sheet_het import HetFields, HetSheet, orientation_map  # noqa: E402
from s4b_ori_dist import binned, DB, TB, GAINS, W, L, N, LAMBDA, MAG_MIN, UM  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures"
K = 0.8
SCEN = {"untuned (κ = 0)": {},
        f"E outputs tuned (κEE = κIE = {K})": {"EE": K, "IE": K},
        f"E and I outputs tuned (all κ = {K})": {"EE": K, "IE": K, "EI": K, "II": K}}
COL = ["0.3", "#d95f02", "#7570b3"]


def run(base):
    theta, mag = orientation_map(N, L, LAMBDA, rng=7)
    keep = (mag >= MAG_MIN).ravel()
    if base == "iso":
        f = HetFields.isotropic(N)
    else:
        f = HetFields(np.ones((N, N)), 1 + 1.0 * np.minimum(mag, 2) / 2, theta, np.ones((N, N)))
    res = {}
    for g, rho in GAINS.items():
        for s, kap in SCEN.items():
            h = HetSheet(*W, f, f, rhoE=rho[0], rhoI=rho[1], L=L, n=N, theta=theta, kappa=kap)
            lam = h.max_eig()
            res[(g, s)] = (binned(h, theta, keep, rho) + (lam,)) if lam < 1 else (None, None, lam)
            M = res[(g, s)][0]
            if M is not None:
                dc = (DB[:-1] + DB[1:]) / 2
                i1, i2 = np.argmin(abs(dc - 1.0)), np.argmin(abs(dc - 2.0))
                iso_m = lambda i: np.nanmean(M[i, :2]); ort_m = lambda i: np.nanmean(M[i, 7:])
                print(f"{base} {g:24s} {s:36s} lam={lam:.3f}  1sE iso {iso_m(i1):+.4f} ortho {ort_m(i1):+.4f}"
                      f"  2sE iso {iso_m(i2):+.4f} ortho {ort_m(i2):+.4f}", flush=True)
            else:
                print(f"{base} {g} {s} UNSTABLE lam={lam:.3f}", flush=True)
            del h
    return res


def plot(res, base):
    dc = (DB[:-1] + DB[1:]) / 2
    fig, axs = plt.subplots(2, 4, figsize=(17, 7.6), gridspec_kw=dict(width_ratios=[1, 1, 1, 1.15]))
    for r, (g, rho) in enumerate(GAINS.items()):
        ms = [res[(g, s)][0] for s in SCEN]
        m = max(np.nanmax(np.abs(x)) for x in ms if x is not None)
        for c, s in enumerate(SCEN):
            ax = axs[r, c]
            M, cnt, lam = res[(g, s)]
            if M is None:
                ax.text(0.5, 0.5, f"unstable (λ = {lam:.2f})", ha="center", transform=ax.transAxes)
                ax.set_title(f"{g}\n{s}", fontsize=7.5)
                continue
            im = ax.pcolormesh(DB, TB, M.T, cmap="RdBu_r", norm=TwoSlopeNorm(0, -m, m))
            ax.contour(dc, (TB[:-1] + TB[1:]) / 2, np.nan_to_num(M.T), levels=[0], colors="k",
                       linewidths=0.8)
            for x in (0.6, 2.4):
                ax.axvline(x, color="0.4", lw=0.5, ls=":")
            cb = fig.colorbar(im, ax=ax, pad=0.02); cb.ax.tick_params(labelsize=6)
            ax.set_title(f"{g}, λ = {lam:.2f}\n{s}", fontsize=7.5)
            ax.set_ylabel("|Δθ| (deg)", fontsize=7); ax.set_xlabel(r"distance ($\sigma_E$)", fontsize=7)
            ax.set_yticks([0, 30, 60, 90]); ax.tick_params(labelsize=6)
            sec = ax.secondary_xaxis("top", functions=(lambda x: x * UM, lambda x: x / UM))
            sec.tick_params(labelsize=5)
        ax = axs[r, 3]
        for (s, col) in zip(SCEN, COL):
            M, cnt, lam = res[(g, s)]
            if M is None:
                continue
            for sl, ls, nm in ((slice(0, 2), "-", "iso 0–20°"), (slice(7, 9), "--", "ortho 70–90°")):
                w = cnt[:, sl]
                y = (np.nan_to_num(M[:, sl]) * w).sum(1) / np.maximum(w.sum(1), 1) / (w.sum(1) > 0)
                ax.plot(dc, y, ls, color=col, lw=1.3, label=f"{s.split(' (')[0]}, {nm}")
        ax.axhline(0, color="0.6", lw=0.5)
        ax.set_xlabel(r"distance ($\sigma_E$)", fontsize=7)
        ax.set_ylabel("mean E→E influence (density)", fontsize=7); ax.tick_params(labelsize=6)
        ax.set_title(f"{g}: iso (solid) vs ortho (dashed)", fontsize=7.5)
        if r == 0:
            ax.legend(fontsize=5.5, frameon=False)
    kern = "isotropic Gaussian base" if base == "iso" else \
        "base kernels elongated along preferred orientation (α = 1), I follows each site's E shape"
    fig.suptitle("Orientation-similarity ('blob') connectivity, single-site E perturbation; paper Fig. 4c "
                 f"CD weights; {kern}; pinwheels excluded.\nColour = mean E→E influence, rate injection "
                 "(input inside gain = same × ρE: 0.23 low, 0.43 high); shared colour scale per row; "
                 "black = zero contour", fontsize=8.5)
    fig.tight_layout()
    fig.savefig(OUT / f"s4c_blobs_{base}.png", dpi=200)


if __name__ == "__main__":
    for base in ("iso", "aniso"):
        plot(run(base), base)
