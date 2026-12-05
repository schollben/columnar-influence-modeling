"""S4: is there an ISN + Cross-Dominant regime in 2D? Extended weight scan and an example.

The published Fig. 4d/e scan stops at sqrt(wEI wIE) = 3.1; within it no point is both CD (all
five criteria) and ISN (rho_E wEE > 1). Extending the coupling axis shows a large ISN-CD region.
2D sheet as in S4 (12 sigma_E, dx 0.1), wII = 2.5, sigma_I/sigma_E = 1.5, rho_E = rho_I = 1
(rate injection = input inside gain at rho = 1). wEI = wIE.

Usage: python src/s4_isn_cd.py -> figures/s4_isn_cd.png
"""
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm, ListedColormap
from matplotlib.patches import Circle

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sheet2d import Sheet, cd_criteria, radial_profile  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures" / "s4_isn_cd.png"
WII, RATIO, UM = 2.5, 1.5, 250.0
WEE = np.round(np.arange(0.1, 4.01, 0.1), 2)
WX = np.round(np.arange(0.25, 10.01, 0.25), 2)
EXAMPLES = {"CD, not ISN": (0.6, 2.8), "CD + ISN": (2.0, 6.5)}
CE, CI = "#c0392b", "#2c6fbb"


def main():
    state = np.zeros((len(WX), len(WEE)))   # 0 unstable, 1 stable, 2 CD (all five)
    for i, wx in enumerate(WX):
        for j, wee in enumerate(WEE):
            if Sheet(wee, wx, wx, WII, RATIO, L=12, n=60).max_eig() >= 1:
                continue
            c = cd_criteria(Sheet(wee, wx, wx, WII, RATIO))
            state[i, j] = 2 if c["all5"] else (1 if c["stable"] else 0)
    n_isn_cd = int(((state == 2) & (WEE[None, :] > 1)).sum())
    print("CD points:", int((state == 2).sum()), " of which ISN:", n_isn_cd)

    fig = plt.figure(figsize=(12, 6.6))
    gs = fig.add_gridspec(2, 4, wspace=0.5, hspace=0.45)
    ax = fig.add_subplot(gs[:, :2])
    ax.pcolormesh(WEE, WX, state, shading="nearest",
                  cmap=ListedColormap(["white", "#e8e8e8", "#d95f02"]), vmin=0, vmax=2)
    ax.axvline(1, color="k", lw=1, ls="--")
    ax.text(1.05, 9.7, "ISN (ρE wEE > 1) →", fontsize=8, va="top")
    ax.add_patch(plt.Rectangle((0.05, 0.05), 2.6, 3.1, fill=False, ec="0.3", lw=1, ls=":"))
    ax.text(0.1, 3.25, "published scan (Fig. 4d/e)", fontsize=7, color="0.3")
    for lab, (wee, wx) in EXAMPLES.items():
        ax.plot(wee, wx, "k*", ms=9)
        ax.annotate(lab, (wee, wx), xytext=(5, 4), textcoords="offset points", fontsize=7)
    ax.set_xlabel(r"$w_{EE}$"); ax.set_ylabel(r"$\sqrt{w_{EI}w_{IE}}$")
    ax.set_title(f"2D: orange = all five CD criteria; grey = stable, not CD; white = unstable\n"
                 f"wII = 2.5, σI/σE = 1.5, ρ = 1. CD points with ISN: {n_isn_cd}", fontsize=8)

    for row, (lab, (wee, wx)) in enumerate(EXAMPLES.items()):
        s = Sheet(wee, wx, wx, WII, RATIO)
        c = cd_criteria(s)
        f = s.influence("E", "rate")
        img = np.fft.fftshift(f["E"])
        m = np.abs(img).max()
        a = fig.add_subplot(gs[row, 2])
        im = a.imshow(img.T, origin="lower", extent=[-s.L / 2, s.L / 2 - s.dx] * 2, cmap="RdBu_r",
                      norm=TwoSlopeNorm(0, -m, m))
        a.set_xlim(-4, 4); a.set_ylim(-4, 4)
        for rr in (0.6, 2.4):
            a.add_patch(Circle((0, 0), rr, fill=False, ec="k", lw=0.5, ls=":"))
        a.plot(0, 0, "*", color="gold", mec="k", ms=7)
        fig.colorbar(im, ax=a, fraction=0.046, pad=0.03).ax.tick_params(labelsize=5)
        a.set_title(f"{lab}: E→E map\nwEE {wee}, wEI = wIE {wx}", fontsize=7.5)
        a.tick_params(labelsize=6)
        b = fig.add_subplot(gs[row, 3])
        for p, col in (("E", CE), ("I", CI)):
            r, prof = radial_profile(f[p], s, rmax=4)
            b.plot(r, prof, color=col, lw=1.3, label=f"onto {p}")
        b.axhline(0, color="0.6", lw=0.5)
        for rr in (0.6, 2.4):
            b.axvline(rr, color="0.8", lw=0.5, ls=":")
        b.set_title(f"local {c['local']:+.3f}, avg {c['avg']:+.3f}, "
                    f"min at {c['rmin'] * UM:.0f} µm\nmax Re λ = {c['max_eig']:.2f}", fontsize=7)
        b.tick_params(labelsize=6)
        b.set_ylabel(r"influence density ($\sigma_E^{-2}$)", fontsize=6.5)
        if row == 0:
            b.legend(fontsize=6, frameon=False)
        else:
            b.set_xlabel(r"distance ($\sigma_E$)", fontsize=7)
    fig.suptitle("ISN + Cross-Dominance in the 2D sheet: E-target influence (rate injection; "
                 "= input inside gain at ρ = 1)", fontsize=9)
    OUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUT, dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    main()
