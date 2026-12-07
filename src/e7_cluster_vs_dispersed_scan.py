"""E7: weight scan for a regime where a clustered ensemble suppresses and a dispersed one facilitates.

Mean-field 1D ring (src/sheet2d.py dim=1; pooled over orientation, which is what the E6 pooled
non-target mean depends on), L = 40 sigma_E, dx = 0.05, wII = 2.5, sigma_I/sigma_E = 1.5.
E target -> E influence field psi(d) (per-site, rate injection; input inside gain = rho_E x, sign
unchanged). Linear: ensemble field = sum of shifted psi.
  clustered: 8 targets at one position (co-located)
  dispersed: 8 targets uniformly random within an 8 sigma_E window (100 draws, fixed seeds)
Readout: mean over non-target sites within R of the nearest target, R = 2.4 sigma_E (paper
window) and R = 4 sigma_E (footprint). Gains low (0.23, 0.32), high (0.43, 1.88).
Grid: wEE 0.1-4 (step 0.1) x wEI = wIE 0.25-10 (step 0.25); unstable points (any k) masked.

Usage: python src/e7_cluster_vs_dispersed_scan.py -> figures/e7_cluster_vs_dispersed_scan.png, outputs/e7_scan.npz
"""
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, TwoSlopeNorm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sheet2d import Sheet  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
GAINS = {"low": (0.23, 0.32), "high": (0.43, 1.88)}
WEE = np.round(np.arange(0.1, 4.01, 0.1), 2)
WX = np.round(np.arange(0.25, 10.01, 0.25), 2)
N, L, NT, NDRAW = 800, 40.0, 8, 100
RS = (2.4, 4.0)


def positions(rng, dx):
    pos = [np.zeros(NT, int)]                                   # clustered
    for _ in range(NDRAW):
        pos.append(np.round(rng.uniform(-4, 4, NT) / dx).astype(int) % N)
    return pos


def readout(psi, pos, x):
    """psi: (N,) field of a target at site 0. Returns (clustered, dispersed) means for R in RS."""
    res = np.zeros((2, len(RS)))
    for k, p in enumerate(pos):
        f = sum(np.roll(psi, int(i)) for i in p)
        tpos = x[np.unique(p)]
        d = np.abs(x[:, None] - tpos[None, :]); d = np.minimum(d, L - d).min(1)
        nt = d > 1e-9
        for j, R in enumerate(RS):
            m = nt & (d < R)
            v = f[m].mean()
            if k == 0:
                res[0, j] = v
            else:
                res[1, j] += v / NDRAW
    return res


def main():
    rng = np.random.default_rng(0)
    dx = L / N
    x = np.fft.fftfreq(N, d=1.0 / L)
    pos = positions(rng, dx)
    shp = (len(GAINS), len(WX), len(WEE), 2, len(RS))
    out = np.full(shp, np.nan)
    for gi, (g, rho) in enumerate(GAINS.items()):
        for i, wx in enumerate(WX):
            for j, wee in enumerate(WEE):
                s = Sheet(wee, wx, wx, 2.5, 1.5, rhoE=rho[0], rhoI=rho[1], dim=1, L=L, n=N)
                if s.max_eig() >= 1:
                    continue
                psi = s.influence("E", "rate")["E"] * dx
                out[gi, i, j] = readout(psi, pos, x)
        print(g, "done", flush=True)
    (ROOT / "outputs").mkdir(exist_ok=True)
    np.savez(ROOT / "outputs" / "e7_scan.npz", out=out, wee=WEE, wx=WX)

    fig, axs = plt.subplots(2, 4, figsize=(19, 9), gridspec_kw=dict(wspace=0.35, hspace=0.35))
    cls = ListedColormap(["white", "#bbbbbb", "#2c6fbb", "#d95f02", "#c0392b", "#1a9850"])
    for ri, R in enumerate(RS):
        c_l, d_l = out[0, :, :, 0, ri], out[0, :, :, 1, ri]
        c_h, d_h = out[1, :, :, 0, ri], out[1, :, :, 1, ri]
        stable = np.isfinite(c_l) & np.isfinite(c_h)
        # classes at low gain: 1 both supp, 2 clustered supp/dispersed facil (target regime),
        # 3 both facil, 4 clustered facil / dispersed supp ; target regime split by high gain
        cl = np.zeros_like(c_l)
        cl[stable & (c_l < 0) & (d_l < 0)] = 1
        cl[stable & (c_l < 0) & (d_l > 0)] = 2
        cl[stable & (c_l > 0) & (d_l > 0)] = 3
        cl[stable & (c_l > 0) & (d_l < 0)] = 4
        cl[stable & (c_l < 0) & (d_l > 0) & (c_h < 0) & (d_h < 0)] = 5   # + both suppress at high gain
        for ci, (v, ttl) in enumerate(((c_l, "clustered, low gain"), (d_l, "dispersed, low gain"))):
            a = axs[ri, ci]
            m = np.nanmax(np.abs(v)) if np.any(np.isfinite(v)) else 1
            im = a.pcolormesh(WEE, WX, np.ma.masked_invalid(v), cmap="RdBu_r",
                              norm=TwoSlopeNorm(0, -0.2 * m, 0.2 * m), shading="nearest")
            a.set_title(f"R = {R:g}σE: {ttl}", fontsize=8)
            fig.colorbar(im, ax=a, fraction=0.04).ax.tick_params(labelsize=6)
        a = axs[ri, 2]
        a.pcolormesh(WEE, WX, cl, cmap=cls, vmin=0, vmax=5, shading="nearest")
        a.set_title(f"R = {R:g}σE low-gain class: grey both suppress, blue clustered supp / dispersed facil,\n"
                    "orange both facil, red clustered facil / dispersed supp, green = blue and both suppress at high gain",
                    fontsize=6.5)
        a = axs[ri, 3]
        v = np.where(stable & (c_h < 0) & (d_h < 0), 1.0, np.where(stable, 0.5, 0.0))
        a.pcolormesh(WEE, WX, v, cmap=ListedColormap(["white", "#eeeeee", "#c0392b"]), vmin=0, vmax=1,
                     shading="nearest")
        a.set_title(f"R = {R:g}σE high gain: red = both suppress", fontsize=8)
        for a in axs[ri]:
            a.set_xlabel("wEE", fontsize=7); a.set_ylabel("wEI = wIE", fontsize=7)
            a.tick_params(labelsize=6)
            for r_, lab in ((2.0, "ISN+CD"),):
                pass
        for a in axs[ri]:
            for (wee, wx, lab) in ((2.0, 6.5, "S4"), (1.1, 2.89, "4c"), (2.49, 2.39, "4b")):
                a.plot(wee, wx, "k*", ms=6)
                a.annotate(lab, (wee, wx), xytext=(3, 3), textcoords="offset points", fontsize=6)
    fig.suptitle("E7: clustered (8 co-located) vs dispersed (8 random in 8σE) E ensembles, mean-field ring, "
                 "non-target E within R of the nearest target; rate injection (sign same for input inside gain)",
                 fontsize=9)
    fig.savefig(ROOT / "figures" / "e7_cluster_vs_dispersed_scan.png", dpi=160, bbox_inches="tight")
    for ri, R in enumerate(RS):
        c_l, d_l = out[0, :, :, 0, ri], out[0, :, :, 1, ri]
        c_h, d_h = out[1, :, :, 0, ri], out[1, :, :, 1, ri]
        reg = np.isfinite(c_l) & np.isfinite(c_h) & (c_l < 0) & (d_l > 0)
        reg2 = reg & (c_h < 0) & (d_h < 0)
        print(f"R {R}: regime points {reg.sum()}, with both suppressing at high gain {reg2.sum()}")
        for i, j in zip(*np.where(reg2)):
            if (i + j) % 7 == 0:
                print("   wEE %.1f wX %.2f  low clus %+.4f disp %+.4f | high clus %+.4f disp %+.4f" %
                      (WEE[j], WX[i], c_l[i, j], d_l[i, j], c_h[i, j], d_h[i, j]))


if __name__ == "__main__":
    main()
