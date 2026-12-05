"""S4c: orientation-similarity connectivity with per-cell tuning strength kappa from a distribution.

Ben (2026-12-05): kappa is drawn per unit from a distribution on [0, 1] with median ~0.6; E and I
outputs are always tuned and, in ferret, similarly tuned (same distribution).
Here kappa_j ~ Beta(3, 2) (median 0.614, mean 0.6, 10-90% 0.32-0.86), drawn independently for
every E site (applied to its E->E and E->I outputs) and every I site (I->E, I->I outputs).
W_KL[i, j] = w_KL G_L(x_i - x_j) (1 + kappa_j cos 2(theta_i - theta_j)), column-normalised.
Comparison: all kappa fixed at 0.6, and untuned.
Sheet, map, pinwheel exclusion and binning as src/s4b_ori_dist.py; isotropic base kernels.
Weights: paper Fig. 4c CD set at Fig. 4i low (0.23, 0.32) and high (0.43, 1.88) gains.
Rate injection shown; input inside the gain = same x rho_E (0.23 low, 0.43 high).

Usage: python src/s4c_kappa_dist.py -> figures/s4c_kappa_dist.png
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
from s4b_ori_dist import DB, TB, GAINS, W, L, N, LAMBDA, MAG_MIN, UM  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures" / "s4c_kappa_dist.png"
A, B = 3.0, 2.0


def binned_by_target(h, theta, keep, tsel):
    """Mean E->E influence per (distance, |dtheta|) bin; targets = keep & tsel."""
    t = np.flatnonzero(keep & tsel)
    psi = h.influence(t, "E", "rate")["E"]
    D = h.distances_from(t)
    th = theta.ravel()
    dth = np.abs(th[None, :] - th[t, None])
    dth = np.degrees(np.minimum(dth, np.pi - dth))
    m = keep[None, :] & (D > 1e-9) & (D <= DB[-1])
    s, _, _ = np.histogram2d(D[m], dth[m], [DB, TB], weights=psi[m])
    c, _, _ = np.histogram2d(D[m], dth[m], [DB, TB])
    return np.where(c > 0, s / np.maximum(c, 1), np.nan), c


def cut(M, c, sl):
    w = c[:, sl]
    return (np.nan_to_num(M[:, sl]) * w).sum(1) / np.maximum(w.sum(1), 1) / (w.sum(1) > 0)


def main():
    theta, mag = orientation_map(N, L, LAMBDA, rng=7)
    keep = (mag >= MAG_MIN).ravel()
    rng = np.random.default_rng(11)
    kE, kI = rng.beta(A, B, N * N), rng.beta(A, B, N * N)
    terc = np.quantile(kE, [1 / 3, 2 / 3])
    scen = {"κ ~ Beta(3,2) per cell": ({"EE": kE, "IE": kE}, {"EI": kI, "II": kI}),
            "κ = 0.6 for all": ({"EE": 0.6, "IE": 0.6}, {"EI": 0.6, "II": 0.6}),
            "untuned": ({}, {})}
    f = HetFields.isotropic(N)
    dc = (DB[:-1] + DB[1:]) / 2
    fig, axs = plt.subplots(2, 4, figsize=(17, 7.6), gridspec_kw=dict(width_ratios=[1, 1, 1.1, 0.8]))
    for r, (g, rho) in enumerate(GAINS.items()):
        res = {}
        for s, (ke, ki) in scen.items():
            h = HetSheet(*W, f, f, rhoE=rho[0], rhoI=rho[1], L=L, n=N, theta=theta, kappa={**ke, **ki})
            lam = h.max_eig()
            assert lam < 1, (g, s, lam)
            res[s] = dict(lam=lam, all=binned_by_target(h, theta, keep, np.ones(N * N, bool)))
            if s.startswith("κ ~"):
                res[s]["lo"] = binned_by_target(h, theta, keep, kE <= terc[0])
                res[s]["hi"] = binned_by_target(h, theta, keep, kE > terc[1])
            i1 = np.argmin(abs(dc - 1.0))
            M, c = res[s]["all"]
            print(f"{g:24s} {s:24s} lam={lam:.3f} 1sE iso {cut(M, c, slice(0, 2))[i1]:+.4f} "
                  f"ortho {cut(M, c, slice(7, 9))[i1]:+.4f}", flush=True)
            del h
        m = max(np.nanmax(np.abs(res[s]["all"][0])) for s in scen)
        for col, s in enumerate(list(scen)[:2]):
            ax = axs[r, col]
            M, c = res[s]["all"]
            im = ax.pcolormesh(DB, TB, M.T, cmap="RdBu_r", norm=TwoSlopeNorm(0, -m, m))
            ax.contour(dc, (TB[:-1] + TB[1:]) / 2, np.nan_to_num(M.T), levels=[0], colors="k",
                       linewidths=0.8)
            for x in (0.6, 2.4):
                ax.axvline(x, color="0.4", lw=0.5, ls=":")
            fig.colorbar(im, ax=ax, pad=0.02).ax.tick_params(labelsize=6)
            ax.set_title(f"{g}, λ = {res[s]['lam']:.2f}\n{s}", fontsize=7.5)
            ax.set_ylabel("|Δθ| (deg)", fontsize=7); ax.set_xlabel(r"distance ($\sigma_E$)", fontsize=7)
            ax.set_yticks([0, 30, 60, 90]); ax.tick_params(labelsize=6)
            ax.secondary_xaxis("top", functions=(lambda x: x * UM, lambda x: x / UM)).tick_params(labelsize=5)
        ax = axs[r, 2]
        lines = [("κ ~ Beta(3,2) per cell", "all", "#7570b3", 1.6, "Beta κ, all targets"),
                 ("κ ~ Beta(3,2) per cell", "hi", "#d95f02", 1.0, "Beta κ, targets κ_E top third"),
                 ("κ ~ Beta(3,2) per cell", "lo", "#1b9e77", 1.0, "Beta κ, targets κ_E bottom third"),
                 ("untuned", "all", "0.4", 1.0, "untuned")]
        for s, k, colr, lw, lab in lines:
            M, c = res[s][k]
            ax.plot(dc, cut(M, c, slice(0, 2)), "-", color=colr, lw=lw, label=f"{lab}, iso")
            ax.plot(dc, cut(M, c, slice(7, 9)), "--", color=colr, lw=lw, label=f"{lab}, ortho")
        ax.axhline(0, color="0.6", lw=0.5)
        ax.set_xlabel(r"distance ($\sigma_E$)", fontsize=7)
        ax.set_ylabel("mean E→E influence (density)", fontsize=7); ax.tick_params(labelsize=6)
        ax.set_title(f"{g}: iso 0–20° (solid) vs ortho 70–90° (dashed)", fontsize=7.5)
        if r == 0:
            ax.legend(fontsize=5.3, frameon=False, ncol=1)
        ax = axs[r, 3]
        if r == 0:
            ax.hist(kE, bins=30, range=(0, 1), color="#c0392b", alpha=0.6, label="κ_E (E cells)")
            ax.hist(kI, bins=30, range=(0, 1), color="#2c6fbb", alpha=0.6, label="κ_I (I cells)")
            ax.axvline(np.median(kE), color="k", lw=0.8)
            ax.set_title("per-cell tuning strength, Beta(3, 2)\nmedian 0.61", fontsize=7.5)
            ax.legend(fontsize=6, frameon=False); ax.tick_params(labelsize=6)
        else:
            ax.axis("off")
            ax.text(0, 0.95, "Rate injection shown.\nInput inside the gain =\nsame values × ρE\n(0.23 low, 0.43 high).\n\n"
                    "Pinwheels (|z| < 0.4)\nexcluded as targets\nand recipients.", va="top", fontsize=7)
    fig.suptitle("Orientation-tuned E and I outputs with per-cell κ (Beta(3,2), same distribution for E and I); "
                 "paper Fig. 4c CD weights (wEE 1.1, wEI = wIE 2.89, wII 2.5, σI/σE 1.5); isotropic base kernels",
                 fontsize=8.5)
    fig.tight_layout()
    fig.savefig(OUT, dpi=200)


if __name__ == "__main__":
    main()
