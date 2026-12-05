"""S4b (part 2): CD criteria per target with anisotropy tied to a synthetic orientation map.

Map: complex band-pass Gaussian random field, wavelength 3.5 sigma_E (about 0.875 mm at
sigma_E = 250 um; S2/S3 candidate range 0.8-1 mm), on the same periodic 12 sigma_E sheet
(dx 0.2). Preferred orientation theta = arg(z)/2, selectivity |z| (normalised to mean 1; low
near pinwheels).
Kernels: long axis phi = theta of the presynaptic site; aspect a = 1 + alpha * min(|z|, 2)/2
(area-preserving, so a = 1 at pinwheels), width and strength unchanged (s = d = 1).
Variants: only E kernels anisotropic ("E aniso"), or both E and I ("E+I aniso").
No orientation-similarity weighting (that is Phase 2). wII 2.5, sigma_I/sigma_E 1.5, rho = 1
(rate injection = input inside gain). All 3,600 E sites are targets.

Also reported: for each target, mean E->E influence in the annulus 1-2.4 sigma_E onto sites
with similar (|dtheta| < 22.5 deg) vs orthogonal (> 67.5 deg) preferred orientation.

Usage: python src/s4b_maplinked.py  (about 6 min) -> figures/s4b_maplinked.png, .npz
"""
from pathlib import Path
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sheet_het import HetFields, HetSheet, orientation_map, cd_per_target  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures"
NAME = "s4b_maplinked"
L, N, LAMBDA, WII = 12.0, 60, 3.5, 2.5
SETS = {"CD (0.6, 2.8)": (0.6, 2.8), "CD + ISN (2.0, 6.5)": (2.0, 6.5)}
ALPHAS = [0.0, 1.0, 2.0]
VARIANTS = ["E aniso", "E+I aniso"]


def fields(theta, mag, alpha):
    a = 1 + alpha * np.minimum(mag, 2) / 2
    o = np.ones_like(theta)
    return HetFields(o, a, theta, o.copy())


def iso_ortho(h, psi, theta, targets):
    D = h.distances_from(targets)
    th = theta.ravel()
    dth = np.abs(th[None, :] - th[targets, None])
    dth = np.minimum(dth, np.pi - dth)
    ann = (D >= 1.0) & (D <= 2.4)
    iso, ort = ann & (dth < np.pi / 8), ann & (dth > 3 * np.pi / 8)
    m = lambda msk: np.where(msk, psi, 0).sum(1) / np.maximum(msk.sum(1), 1)
    return m(iso), m(ort)


def main():
    OUT.mkdir(exist_ok=True)
    theta, mag = orientation_map(N, L, LAMBDA, rng=7)
    targets = np.arange(N * N)
    res = {}
    for lab, (wee, wx) in SETS.items():
        for var in VARIANTS:
            for alpha in ALPHAS:
                if alpha == 0 and var != VARIANTS[0]:
                    res[(lab, var, alpha)] = res[(lab, VARIANTS[0], alpha)]
                    continue
                t = time.time()
                fE = fields(theta, mag, alpha)
                fI = fields(theta, mag, alpha) if var == "E+I aniso" else HetFields.isotropic(N)
                h = HetSheet(wee, wx, wx, WII, fE, fI, L=L, n=N)
                lam = h.max_eig()
                c = cd_per_target(h, targets, stable=lam < 1)
                psi = h.influence(targets, "E", "rate")["E"] if lam < 1 else None
                iso, ort = iso_ortho(h, psi, theta, targets) if psi is not None else (np.nan, np.nan)
                ex = psi[[int(np.argmin(mag)), int(np.argmax(mag))]] if psi is not None else None
                res[(lab, var, alpha)] = dict(lam=lam, iso=iso, ort=ort, ex=ex,
                                              **{k: c[k] for k in ("local", "avg", "all5", "rmin")})
                print(f"{lab:22s} {var:10s} alpha={alpha} lam={lam:.3f} all5={np.mean(c['all5']):.3f} "
                      f"iso-ort={np.nanmean(iso - ort):+.4f} ({time.time() - t:.0f}s)", flush=True)
                del h
    np.savez_compressed(OUT / f"{NAME}.npz", theta=theta, mag=mag,
                        **{f"{a}|{b}|{c}|{k}": np.asarray(v) for (a, b, c), d in res.items()
                           for k, v in d.items() if v is not None})
    plot(res, theta, mag)


def plot(res, theta, mag):
    fig = plt.figure(figsize=(14, 7.5))
    gs = fig.add_gridspec(2, 5, wspace=0.45, hspace=0.45)
    ax = fig.add_subplot(gs[0, 0])
    ext = [0, L, 0, L]
    ax.imshow(theta.T, origin="lower", extent=ext, cmap="hsv", vmin=0, vmax=np.pi)
    ax.contour(np.linspace(0, L, N), np.linspace(0, L, N), mag.T, levels=[0.4], colors="k",
               linewidths=0.5)
    ax.set_title(f"synthetic map, Λ = {LAMBDA}σE\n(black: low selectivity, near pinwheels)", fontsize=7.5)
    ax.tick_params(labelsize=6)
    ax = fig.add_subplot(gs[1, 0])
    a = 1 + 2.0 * np.minimum(mag, 2) / 2
    ax.imshow(theta.T, origin="lower", extent=ext, cmap="hsv", vmin=0, vmax=np.pi, alpha=0.35)
    sk = 4
    X, Y = np.meshgrid(np.arange(N) * L / N, np.arange(N) * L / N, indexing="ij")
    U, V = (a - 1) * np.cos(theta), (a - 1) * np.sin(theta)
    ax.quiver(X[::sk, ::sk], Y[::sk, ::sk], U[::sk, ::sk], V[::sk, ::sk], pivot="mid",
              headwidth=0, headlength=0, headaxislength=0, scale=25, width=0.006)
    ax.set_title("kernel long axis (length ∝ a − 1), α = 2", fontsize=7.5)
    ax.tick_params(labelsize=6)

    for j, lab in enumerate(SETS):
        ax = fig.add_subplot(gs[j, 1])
        for var, ls in zip(VARIANTS, ("-", "--")):
            y = [res[(lab, var, al)]["all5"].mean() for al in ALPHAS]
            ax.plot(ALPHAS, y, "o" + ls, color="#d95f02", ms=3, label=f"all five, {var}")
            y = [(res[(lab, var, al)]["local"] < 0).mean() for al in ALPHAS]
            ax.plot(ALPHAS, y, "o" + ls, color="#1b9e77", ms=3, label=f"(c) local, {var}")
        ax.set_ylim(-0.03, 1.03); ax.set_xlabel("anisotropy α", fontsize=7)
        ax.set_ylabel("fraction of E targets", fontsize=7); ax.tick_params(labelsize=6)
        ax.set_title(lab, fontsize=8)
        if j == 0:
            ax.legend(fontsize=5.5, frameon=False)

        r = res[(lab, "E aniso", 2.0)]   # E+I at alpha 2 is unstable for the CD + ISN set
        ax = fig.add_subplot(gs[j, 2])
        img = r["local"].reshape(N, N)
        m = np.nanmax(np.abs(img))
        im = ax.imshow(img.T, origin="lower", extent=ext, cmap="RdBu_r", norm=TwoSlopeNorm(0, -m, m))
        ax.contour(np.linspace(0, L, N), np.linspace(0, L, N), mag.T, levels=[0.4], colors="k",
                   linewidths=0.5)
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03).ax.tick_params(labelsize=5)
        ax.set_title("local E→E influence per target\n(E aniso, α = 2)", fontsize=7.5)
        ax.tick_params(labelsize=6)

        ax = fig.add_subplot(gs[j, 3])
        ax.scatter(mag.ravel(), r["local"], s=1, alpha=0.3, color="k")
        ax.axhline(0, color="0.6", lw=0.5)
        ax.set_xlabel("selectivity |z| (0 = pinwheel)", fontsize=7)
        ax.set_ylabel("local E→E influence", fontsize=7); ax.tick_params(labelsize=6)
        ax.set_title("local influence vs map position (E aniso, α = 2)", fontsize=7)

        ax = fig.add_subplot(gs[j, 4])
        for var, colr in zip(VARIANTS, ("#2c6fbb", "#c0392b")):
            d = [np.nanmean(res[(lab, var, al)]["iso"] - res[(lab, var, al)]["ort"]) for al in ALPHAS]
            ax.plot(ALPHAS, d, "o-", color=colr, ms=3, label=var)
        ax.axhline(0, color="0.6", lw=0.5)
        ax.set_xlabel("anisotropy α", fontsize=7); ax.tick_params(labelsize=6)
        ax.set_ylabel("iso − ortho E→E influence\n(annulus 1–2.4σE)", fontsize=7)
        ax.set_title("orientation-specific influence\n(missing point = unstable)", fontsize=7.5)
        if j == 0:
            ax.legend(fontsize=6, frameon=False)
    fig.suptitle("Map-linked anisotropic Gaussian kernels: CD criteria per target cell "
                 "(wII 2.5, σI/σE 1.5, ρ = 1; rate injection = input inside gain)", fontsize=9)
    fig.savefig(OUT / f"{NAME}.png", dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    main()
