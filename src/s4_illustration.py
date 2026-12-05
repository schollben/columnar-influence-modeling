"""S4: illustration of the 2D sheet model and single-cell influence for one CD and one ISN set.

Model: periodic 2D sheet (12 sigma_E, dx = 0.1 sigma_E), one E and one I unit per site,
Gaussian kernels (sigma_E = 1 for EE, IE; sigma_I = 1.5 for EI, II), wII = 2.5,
rho_E = rho_I = 1 (so rate injection and input inside the gain coincide).
Perturbation: unit point input to the E unit at the centre.

Sets:
  CD  : wEE 0.6, wEI = wIE 2.8   (passes all five CD criteria in 2D; not ISN, rho_E wEE < 1)
  ISN : wEE 2.49, wEI = wIE 2.39 (published Fig. 4b LELI set; ISN, rho_E wEE > 1)
No point of the Fig. 4d/e scan is both CD (all five) and ISN at the gains tested
(rho = 1, (0.23, 0.32), (0.43, 1.88)).

Usage: python src/s4_illustration.py -> figures/s4_illustration.png
"""
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm
from matplotlib.patches import Circle, FancyArrowPatch

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sheet2d import Sheet, cd_criteria, radial_profile  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures" / "s4_illustration.png"
UM = 250.0  # um per sigma_E (published mapping)
SETS = {"CD": (0.6, 2.8), "ISN (LELI, Fig. 4b)": (2.49, 2.39)}
WII, RATIO, VIEW = 2.5, 1.5, 4.0
CE, CI = "#c0392b", "#2c6fbb"


def schematic(ax):
    ax.set_xlim(-3.2, 3.2); ax.set_ylim(-3.2, 3.2); ax.set_aspect("equal")
    g = np.arange(-3, 3.01, 0.75)
    for x in g:
        for y in g:
            ax.plot(x - 0.08, y, "^", color=CE, ms=3.2, alpha=0.5)
            ax.plot(x + 0.08, y, "o", color=CI, ms=2.4, alpha=0.5)
    for r, c, lab in ((1, CE, r"$\sigma_E$: E$\to$E, E$\to$I"), (1.5, CI, r"$\sigma_I=1.5\sigma_E$: I$\to$E, I$\to$I")):
        ax.add_patch(Circle((0, 0), r, fill=False, ec=c, lw=1.5, ls="-"))
        ax.add_patch(Circle((0, 0), 2 * r, fill=False, ec=c, lw=0.8, ls=":"))
        ax.text(0, -r - 0.05, lab, color=c, ha="center", va="top", fontsize=6.5,
                bbox=dict(fc="white", ec="none", pad=0.5))
    ax.plot(0, 0, "*", color="gold", mec="k", ms=14, zorder=5)
    ax.add_patch(FancyArrowPatch((2.2, 2.2), (0.25, 0.25), arrowstyle="->", color="k", lw=1,
                                 mutation_scale=8))
    ax.text(2.2, 2.25, "opto: unit input\nto one E cell", fontsize=6, ha="center", va="bottom",
            bbox=dict(fc="white", ec="none", pad=0.5))
    ax.set_title("Model: periodic 2D sheet\nE (▲) + I (●) per site; kernel 1σ, 2σ", fontsize=7.5)
    ax.set_xticks([-2, 0, 2]); ax.set_yticks([-2, 0, 2])
    ax.set_xlabel(r"x ($\sigma_E$ ≈ 250 µm)", fontsize=7)


def kernels(ax):
    r = np.linspace(0, 4, 200)
    g = lambda s: np.exp(-r ** 2 / (2 * s ** 2)) / (2 * np.pi * s ** 2)
    for (lab, (wee, wx)), ls in zip(SETS.items(), ("-", "--")):
        ax.plot(r, wee * g(1), ls, color=CE, lw=1.2, label=f"{lab}: $W_{{EE}}$" if ls == "-" else None)
        ax.plot(r, -wx * g(RATIO), ls, color=CI, lw=1.2)
        ax.plot(r, wee * g(1) - wx * g(RATIO), ls, color="k", lw=0.8)
    ax.axhline(0, color="0.7", lw=0.5)
    ax.set_xlabel(r"distance ($\sigma_E$)", fontsize=7)
    ax.set_title("Kernels onto E: $W_{EE}$, $-W_{EI}$, sum\n"
                 "solid = CD set, dashed = ISN set", fontsize=7.5)
    ax.tick_params(labelsize=6)


def main():
    fig = plt.figure(figsize=(12.5, 8))
    gs = fig.add_gridspec(3, 4, height_ratios=[1, 1, 1], hspace=0.6, wspace=0.55)
    schematic(fig.add_subplot(gs[0, 0]))
    kernels(fig.add_subplot(gs[0, 1]))

    ax_t = fig.add_subplot(gs[0, 2:]); ax_t.axis("off")
    lines = ["Parameters (wII = 2.5, σI/σE = 1.5, ρE = ρI = 1; conventions coincide at ρ = 1)", ""]
    for lab, (wee, wx) in SETS.items():
        s = Sheet(wee, wx, wx, WII, RATIO)
        c = cd_criteria(s)
        lines.append(f"{lab}: wEE = {wee}, wEI = wIE = {wx}")
        lines.append(f"   max Re λ(GW̃) = {c['max_eig']:.2f}   ISN (ρE wEE > 1): {wee > 1}")
        lines.append(f"   mean E→E within 0.6σE: {c['local']:+.3f};  within 2.4σE: {c['avg']:+.3f}")
        lines.append(f"   min at r = {c['rmin']:.2f}σE ({c['rmin'] * UM:.0f} µm);  at 2.4σE: {c['ld']:+.3f}")
        lines.append(f"   all five CD criteria: {c['all5']}")
        lines.append("")
    lines.append("No scan point is both CD (all five) and ISN at the gains tested.")
    ax_t.text(0, 1, "\n".join(lines), va="top", fontsize=7.2, family="monospace")

    for row, (lab, (wee, wx)) in enumerate(SETS.items(), start=1):
        s = Sheet(wee, wx, wx, WII, RATIO)
        f = s.influence("E", "rate")
        n = s.n
        for col, p in enumerate("EI"):
            ax = fig.add_subplot(gs[row, col])
            img = np.fft.fftshift(f[p])
            m = np.abs(img).max()
            ext = [-s.L / 2, s.L / 2 - s.dx] * 2
            im = ax.imshow(img.T, origin="lower", extent=ext, cmap="RdBu_r",
                           norm=TwoSlopeNorm(0, -m, m))
            ax.set_xlim(-VIEW, VIEW); ax.set_ylim(-VIEW, VIEW)
            for rr in (0.6, 2.4):
                ax.add_patch(Circle((0, 0), rr, fill=False, ec="k", lw=0.5, ls=":"))
            ax.plot(0, 0, "*", color="gold", mec="k", ms=7)
            cb = fig.colorbar(im, ax=ax, fraction=0.046, pad=0.03); cb.ax.tick_params(labelsize=5)
            ax.set_title(f"{lab}: E target → {p}", fontsize=7.5)
            ax.tick_params(labelsize=6)
        ax = fig.add_subplot(gs[row, 2:])
        for p, c in (("E", CE), ("I", CI)):
            r, prof = radial_profile(f[p], s, rmax=VIEW)
            ax.plot(r, prof, color=c, lw=1.4, label=f"onto {p}")
            s1 = Sheet(wee, wx, wx, WII, RATIO, dim=1, L=10.0, n=100)
            f1 = s1.influence("E", "rate")[p]
            r1, p1 = radial_profile(f1, s1, rmax=VIEW)
            ax.plot(r1, p1, color=c, lw=0.8, ls="--",
                    label=f"onto {p}, 1D ring" if row == 1 else None)
        ax.axhline(0, color="0.6", lw=0.5)
        for rr in (0.6, 2.4):
            ax.axvline(rr, color="0.8", lw=0.5, ls=":")
        ax.set_title(f"{lab}: radial profile (2D solid; published 1D ring dashed, own units)",
                     fontsize=7.5)
        ax.set_ylabel(r"influence density ($\sigma_E^{-d}$)", fontsize=7)
        ax.tick_params(labelsize=6)
        sec = ax.secondary_xaxis("top", functions=(lambda x: x * UM, lambda x: x / UM))
        sec.tick_params(labelsize=5); sec.set_xlabel("µm", fontsize=6, labelpad=1)
        if row == 1:
            ax.legend(fontsize=6, frameon=False, ncol=2)
        if row == 2:
            ax.set_xlabel(r"distance from target ($\sigma_E$)", fontsize=7)
    fig.suptitle("2D isotropic E/I sheet: single-cell E perturbation, influence = recurrent part "
                 "of linear response (rate injection; = input-inside-gain at ρ = 1)", fontsize=9)
    OUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUT, dpi=200, bbox_inches="tight")


if __name__ == "__main__":
    main()
