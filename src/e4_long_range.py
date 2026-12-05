"""E4: iso-orientation long-range E->E and E->I added to the ring (Q3 scope, decisions.md).

W_EE += wEE_lr * Gauss_{sigma_lr}(dx) * vM_{kappa_lr}(dth), W_IE += wIE_lr * (same).
sigma_lr = 6 sigma_E (1.5 mm at 250 um), kappa_lr = 2 (iso-specific); local tuning kappaE 1,
kappaI 0.5; L = 40 sigma_E, 16 orientations. Ratio beta_lr = wIE_lr / wEE_lr.
Panels: (a) stability vs wEE_lr for each set, ratio and gain pair; (b) far influence
(3-8 sigma_E) on iso and ortho E vs wEE_lr, at low and high gains (contrast);
(c) profiles; (d) 1D columnar map layout (theta(x) = pi x / Lam, Lam = 3.5 sigma_E): patchy
influence. Rate injection; input inside gain = rho_E x these (E targets).

Usage: python src/e4_long_range.py -> figures/e4_long_range.png
"""
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from feature_ring import FeatureRing, SETS  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures" / "e4_long_range.png"
BASE = dict(L=40.0, nx=800, ntheta=16, kappaE=1.0, kappaI=0.5, sigma_lr=6.0, kappa_lr=2.0)
GAINS = {"ρ (1, 1)": (1.0, 1.0), "low (0.23, 0.32)": (0.23, 0.32),
         "high (0.43, 1.88)": (0.43, 1.88)}
RATIOS = (0.0, 1.0, 2.0)
WLR = np.round(np.linspace(0, 4.0, 41), 2)


def far(f, g, j):
    x = np.abs(f.x)
    return g[(x >= 3) & (x <= 8), j].mean()


def main():
    fig, axs = plt.subplots(3, 4, figsize=(17, 11), gridspec_kw=dict(wspace=0.35, hspace=0.5))
    gcol = dict(zip(GAINS, ("k", "#7f7f7f", "#d95f02")))
    summary = []
    for r, (name, p) in enumerate(SETS.items()):
        a, b = axs[r, 0], axs[r, 1]
        for ratio, ls in zip(RATIOS, (":", "-", "--")):
            for g, rho in GAINS.items():
                ev, fi, fo = [], [], []
                for w in WLR:
                    f = FeatureRing(**p, **BASE, wEE_lr=w, wIE_lr=ratio * w,
                                    rhoE=rho[0], rhoI=rho[1])
                    ev.append(f.max_eig())
                    if ev[-1] < 1 and g != "ρ (1, 1)":
                        e = f.influence("E")["E"]
                        fi.append(far(f, e, 0)); fo.append(far(f, e, f.ntheta // 2))
                    else:
                        fi.append(np.nan); fo.append(np.nan)
                a.plot(WLR, ev, ls, color=gcol[g], lw=1,
                       label=f"{g}, wIE_lr/wEE_lr {ratio:g}" if r == 0 else None)
                if g != "ρ (1, 1)":
                    b.plot(WLR, fi, ls, color=gcol[g], lw=1.2,
                           label=f"iso, {g}, ratio {ratio:g}" if r == 0 else None)
                    b.plot(WLR, fo, ls, color=gcol[g], lw=0.6, alpha=0.6)
                stab = WLR[np.array(ev) < 1]
                summary.append((name, g, ratio, stab.max() if stab.size else np.nan))
        a.axhline(1, color="r", lw=0.6)
        a.set_title(f"{name}: stability", fontsize=8)
        a.set_xlabel("wEE_lr", fontsize=7); a.set_ylabel("max Re λ(M)", fontsize=7)
        b.axhline(0, color="0.6", lw=0.5)
        b.set_title(f"{name}: far (3–8σE) E influence\nthick iso, thin ortho", fontsize=8)
        b.set_xlabel("wEE_lr", fontsize=7)
        # profiles at wEE_lr = 0.5, ratio 1, low vs high gain
        c = axs[r, 2]
        for g in ("low (0.23, 0.32)", "high (0.43, 1.88)"):
            rho = GAINS[g]
            for w, lw in ((0.0, 0.7), (0.5, 1.5)):
                f = FeatureRing(**p, **BASE, wEE_lr=w, wIE_lr=w, rhoE=rho[0], rhoI=rho[1])
                e = f.influence("E")["E"]
                o = np.argsort(f.x); keep = f.x[o] > 0.05
                c.plot(f.x[o][keep], e[o, 0][keep], color=gcol[g], lw=lw,
                       label=f"iso, {g}, wlr {w}" if r == 0 else None)
                c.plot(f.x[o][keep], e[o, 8][keep], ":", color=gcol[g], lw=lw)
        c.axhline(0, color="0.6", lw=0.5); c.set_xlim(0, 15)
        c.set_title(f"{name}: E→E profile, wEE_lr = wIE_lr = 0.5\nsolid iso, dotted ortho",
                    fontsize=8)
        c.set_xlabel("Δx (σE)", fontsize=7)
        # 1D columnar map layout
        d = axs[r, 3]
        for w, col in ((0.0, "0.5"), (0.5, "#c0392b")):
            f = FeatureRing(**p, L=40.0, nx=800, ntheta=1, map_period=3.5, kappaE=1.0,
                            kappaI=0.5, sigma_lr=6.0, kappa_lr=2.0, wEE_lr=w, wIE_lr=w,
                            rhoE=0.43, rhoI=1.88)
            e = f.influence("E")["E"]
            o = np.argsort(f.x); keep = f.x[o] > 0.05
            d.plot(f.x[o][keep], e[o][keep], color=col, lw=1,
                   label=f"wEE_lr = wIE_lr = {w} (max λ {f.max_eig():.2f})")
        for k in range(1, 5):
            d.axvline(3.5 * k, color="0.85", lw=0.5)
        d.axhline(0, color="0.6", lw=0.5); d.set_xlim(0, 15)
        d.set_title(f"{name}: 1D map θ = πx/Λ, Λ = 3.5σE, high gains", fontsize=8)
        d.set_xlabel("Δx (σE); grey lines = iso columns", fontsize=7)
        d.legend(fontsize=5.5, frameon=False)
        for ax in axs[r]:
            ax.tick_params(labelsize=6)
    axs[0, 0].legend(fontsize=5, frameon=False)
    axs[0, 1].legend(fontsize=5, frameon=False)
    axs[0, 2].legend(fontsize=5, frameon=False)
    fig.suptitle("E4: iso-orientation long-range E→E and E→I (σ_lr 6σE, κ_lr 2), rate "
                 "injection, E target. Densities σE⁻¹ per unit mass.", fontsize=9)
    fig.savefig(OUT, dpi=170, bbox_inches="tight")
    print("max stable wEE_lr on grid (set, gains, ratio):")
    for s in summary:
        print("  ", s)


if __name__ == "__main__":
    main()
