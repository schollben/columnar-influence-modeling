"""S4b: single-site E perturbation, E->E influence vs distance AND orientation similarity.

Model: map-linked sheet from s4b_maplinked.py (periodic 12 sigma_E, dx 0.2 sigma_E, synthetic
map with wavelength 3.5 sigma_E, map seed 7). E and I kernels are both elongated along the
presynaptic site's preferred orientation with the same aspect a = 1 + alpha min(|z|, 2)/2
(I kernel = the site's E kernel shape scaled by sigma_I/sigma_E, as in a Turing / LELI
mechanism; Ben, 2026-12-05). Default alpha = 1 (alpha = 2 is also run).
No orientation-similarity weighting in connectivity. An isotropic control (alpha = 0) is shown
as dashed lines.
Weights: paper Fig. 4c CD set (wEE 1.1, wEI = wIE 2.89, wII 2.5, sigma_I/sigma_E 1.5),
at the Fig. 4i gains: low (rho_E, rho_I) = (0.23, 0.32), high (0.43, 1.88).
Pinwheels excluded: targets and recipient sites with selectivity |z| < 0.4 (normalised to mean 1).
Every remaining E site is perturbed once; E->E influence from all targets is pooled into
bins of distance (0.2 sigma_E = 50 um) x |delta theta| (10 deg); colour = mean influence.
Both conventions: rate injection; input inside the gain = rate injection x rho_E.

Usage: python src/s4b_ori_dist.py -> figures/s4b_ori_dist_a1.png, figures/s4b_ori_dist_a2.png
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

OUT = Path(__file__).resolve().parents[1] / "figures"
L, N, LAMBDA, MAG_MIN = 12.0, 60, 3.5, 0.4
ALPHAS = (1.0, 2.0)
W = (1.1, 2.89, 2.89, 2.5)
GAINS = {"low gain (0.23, 0.32)": (0.23, 0.32), "high gain (0.43, 1.88)": (0.43, 1.88)}
DB = np.arange(0.1, 4.11, 0.2)        # distance bin edges (sigma_E); centres on grid distances
TB = np.arange(0, 91, 10)             # |dtheta| bin edges (deg)
UM = 250.0


def binned(h, theta, keep, rho):
    t = np.flatnonzero(keep)
    psi = h.influence(t, "E", "rate")["E"]
    D = h.distances_from(t)
    th = theta.ravel()
    dth = np.abs(th[None, :] - th[t, None])
    dth = np.degrees(np.minimum(dth, np.pi - dth))
    m = keep.ravel()[None, :] & (D > 1e-9) & (D <= DB[-1])
    s, _, _ = np.histogram2d(D[m], dth[m], [DB, TB], weights=psi[m])
    c, _, _ = np.histogram2d(D[m], dth[m], [DB, TB])
    return np.where(c > 0, s / np.maximum(c, 1), np.nan), c


def main(ALPHA):
    theta, mag = orientation_map(N, L, LAMBDA, rng=7)
    keep = (mag >= MAG_MIN).ravel()
    iso = HetFields.isotropic(N)
    aniso = HetFields(np.ones((N, N)), 1 + ALPHA * np.minimum(mag, 2) / 2, theta, np.ones((N, N)))
    res = {}
    for lab, rho in GAINS.items():
        for kind, fE in (("aniso", aniso), ("iso", iso)):
            h = HetSheet(*W, fE, fE, rhoE=rho[0], rhoI=rho[1], L=L, n=N)   # I follows E shape
            lam = h.max_eig()
            assert lam < 1, (lab, kind, lam)
            res[(lab, kind)] = binned(h, theta, keep, rho) + (lam,)
            print(lab, kind, f"lam = {lam:.3f}", flush=True)
            del h

    dc = (DB[:-1] + DB[1:]) / 2
    tc = (TB[:-1] + TB[1:]) / 2
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.4), gridspec_kw=dict(width_ratios=[1, 1, 1.1]))
    for r, (lab, rho) in enumerate(GAINS.items()):
        M, cnt, lam = res[(lab, "aniso")]
        for c, (conv, f) in enumerate((("rate injection", 1.0), ("input inside gain (× ρE)", rho[0]))):
            ax = axs[r, c]
            Z = M * f
            m = np.nanmax(np.abs(Z))
            im = ax.pcolormesh(DB, TB, Z.T, cmap="RdBu_r", norm=TwoSlopeNorm(0, -m, m))
            ax.contour(dc, tc, np.nan_to_num(Z.T), levels=[0], colors="k", linewidths=0.8)
            for x in (0.6, 2.4):
                ax.axvline(x, color="0.4", lw=0.5, ls=":")
            cb = fig.colorbar(im, ax=ax, pad=0.02)
            cb.ax.tick_params(labelsize=6)
            cb.set_label("mean E→E influence (density)", fontsize=6.5)
            ax.set_title(f"{lab}: {conv}", fontsize=8)
            ax.set_ylabel("|Δθ| target vs recipient (deg)", fontsize=7)
            ax.set_xlabel(r"distance ($\sigma_E$)", fontsize=7)
            ax.set_yticks([0, 30, 60, 90])
            ax.tick_params(labelsize=6)
            sec = ax.secondary_xaxis("top", functions=(lambda x: x * UM, lambda x: x / UM))
            sec.tick_params(labelsize=5)
            if r == 0:
                sec.set_xlabel("µm", fontsize=6)
        ax = axs[r, 2]
        Mi = res[(lab, "iso")][0]
        groups = [("iso (0–20°)", slice(0, 2), "#c0392b"), ("mid (40–50°)", slice(4, 5), "0.4"),
                  ("ortho (70–90°)", slice(7, 9), "#2c6fbb")]
        for g, sl, col in groups:
            w = cnt[:, sl]
            ax.plot(dc, (np.nan_to_num(M[:, sl]) * w).sum(1) / np.maximum(w.sum(1), 1) / (w.sum(1) > 0), color=col, lw=1.5,
                    label=f"{g}, map-linked")
            ax.plot(dc, (np.nan_to_num(Mi[:, sl]) * w).sum(1) / np.maximum(w.sum(1), 1) / (w.sum(1) > 0), color=col, lw=0.9,
                    ls="--", label=f"{g}, isotropic" if r == 0 else None)
        ax.axhline(0, color="0.6", lw=0.5)
        for x in (0.6, 2.4):
            ax.axvline(x, color="0.8", lw=0.5, ls=":")
        ax.set_title(f"{lab}: rate injection, by similarity (max Re λ = {lam:.2f})", fontsize=8)
        ax.set_xlabel(r"distance ($\sigma_E$)", fontsize=7)
        ax.set_ylabel("mean E→E influence (density)", fontsize=7)
        ax.tick_params(labelsize=6)
        ax.legend(fontsize=5.5, frameon=False)
    fig.suptitle(f"Single-site E perturbation, paper Fig. 4c CD weights (wEE 1.1, wEI = wIE 2.89, "
                 f"wII 2.5, σI/σE 1.5), 2D sheet,\nE and I kernels elongated along each site's preferred orientation (α = {ALPHA:g}, I = 1.5× wider copy of E); "
                 f"pinwheels (|z| < {MAG_MIN}) excluded; black = zero contour", fontsize=8.5)
    fig.text(0.01, 0.005, "White bins: no site pairs (at 50 µm, neighbours on a smooth map are never "
             "near-orthogonal).", fontsize=6.5)
    fig.tight_layout()
    fig.savefig(OUT / f"s4b_ori_dist_a{ALPHA:g}.png", dpi=200)


if __name__ == "__main__":
    for a in ALPHAS:
        main(a)
