"""E1: single E-target influence on the ring with an orientation dimension.

Fields psi(dx, dth) onto E and I for the three reference sets, rate injection, rho = 1
(= input inside gain at rho_E = 1), kappaE = 1 (E outputs tuned), kappaI = 0.5.
Also: stability vs tuning (kappaE, kappaI) at three gain pairs.

Usage: python src/e1_single_target.py -> figures/e1_single_target.png
"""
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from feature_ring import FeatureRing, SETS  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures" / "e1_single_target.png"
TUNE = dict(ntheta=16, kappaE=1.0, kappaI=0.5)
GAINS = {"ρ = (1, 1)": (1, 1), "low (0.23, 0.32)": (0.23, 0.32), "high (0.43, 1.88)": (0.43, 1.88)}


def main():
    fig, axs = plt.subplots(3, 4, figsize=(14, 9), gridspec_kw=dict(wspace=0.4, hspace=0.5))
    for row, (name, p) in enumerate(SETS.items()):
        f = FeatureRing(**p, **TUNE)
        g = f.influence("E", "rate")
        ox, ot = np.argsort(f.x), np.argsort(f.theta)
        x, th = f.x[ox], np.degrees(f.theta[ot])
        for col, q in enumerate("EI"):
            a = axs[row, col]
            img = g[q].copy()
            if q == "E":
                img[0, 0] = np.nan                            # target site
            img = img[ox][:, ot]
            m = np.nanmax(np.abs(img[np.abs(x) > 0.05]))
            im = a.pcolormesh(x, th, img.T, cmap="RdBu_r", norm=TwoSlopeNorm(0, -m, m),
                              shading="nearest")
            a.set_xlim(-4, 4)
            fig.colorbar(im, ax=a, fraction=0.05).ax.tick_params(labelsize=6)
            a.set_title(f"{name}: E target → {q}", fontsize=8)
            a.set_xlabel("Δx (σE)", fontsize=7); a.set_ylabel("Δθ (deg)", fontsize=7)
            a.tick_params(labelsize=6)
        a = axs[row, 2]
        for q, ls in (("E", "-"), ("I", "--")):
            for j, lab, c in ((0, "iso", "#c0392b"), (f.ntheta // 2, "ortho", "#2c6fbb")):
                y = g[q][:, j].copy()
                if q == "E" and j == 0:
                    y[0] = np.nan
                a.plot(x, y[ox], ls, color=c, lw=1.1, label=f"→{q} {lab}")
            a.plot(x, (g[q].mean(1) if q == "I" else np.r_[np.nan, g[q].mean(1)[1:]])[ox], ls, color="0.4", lw=0.8,
                   label=f"→{q} θ-avg (= ring)")
        a.axhline(0, color="0.7", lw=0.5); a.set_xlim(0, 4)
        a.set_xlabel("Δx (σE)", fontsize=7); a.set_title("profiles: iso vs ortho", fontsize=8)
        a.tick_params(labelsize=6)
        if row == 0:
            a.legend(fontsize=5.5, frameon=False, ncol=2)
        # stability vs tuning
        a = axs[row, 3]
        kE = np.linspace(0, 3, 31)
        for (lab, rho), c in zip(GAINS.items(), ("k", "#7f7f7f", "#d95f02")):
            for kI, ls in ((0.0, ":"), (0.5, "-"), (1.0, "--")):
                ev = [FeatureRing(**p, nx=200, L=20, ntheta=16, kappaE=k, kappaI=kI,
                                  rhoE=rho[0], rhoI=rho[1]).max_eig() for k in kE]
                a.plot(kE, ev, ls, color=c, lw=1,
                       label=f"{lab}, κI {kI}" if row == 0 else None)
        a.axhline(1, color="r", lw=0.6)
        a.set_xlabel("κE", fontsize=7); a.set_ylabel("max Re λ(M)", fontsize=7)
        a.set_title("stability vs tuning", fontsize=8); a.tick_params(labelsize=6)
        if row == 0:
            a.legend(fontsize=4.5, frameon=False)
    fig.suptitle("E1: single E-target influence density (σE⁻¹ per unit input mass) on the "
                 "(x, θ) ring; κE = 1, κI = 0.5, rate injection, ρ = 1", fontsize=9)
    OUT.parent.mkdir(exist_ok=True)
    fig.savefig(OUT, dpi=170, bbox_inches="tight")
    for name, p in SETS.items():
        f = FeatureRing(**p, **TUNE)
        g = f.influence("E")["E"]
        x = f.x
        print(name, "maxeig %.3f" % f.max_eig(),
              "iso local %.3f ortho local %.3f" % (g[(np.abs(x) < 0.6) & (x != 0), 0].mean(),
                                                   g[np.abs(x) < 0.6, 8].mean()),
              "iso avg %.3f ortho avg %.3f" % (g[np.abs(x) < 2.4, 0].mean(), g[np.abs(x) < 2.4, 8].mean()))


if __name__ == "__main__":
    main()
