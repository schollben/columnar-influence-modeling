"""Reproduce paper Fig. 4l: E-E influence vs functional coupling in the 2-pair reduced model.

The Zenodo notebook loads Fig. 4l from NC3.npy / NC4.npy, which are not in the release.
Here it is recomputed from the same closed form the notebook uses for Fig. 4k
(helpers.influence_4n), sweeping coupling gamma_E in [gamma_min, 1] with
gamma_I = gamma_E**(sigma_E^2/sigma_I^2) (SI §5.4; gives gamma_I = 0.14 at gamma_E = 0.012).

Usage: python s1_fig4l_reduced_model.py   -> ../figures/s1_fig4l_reduced_model.png
"""
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# Parameters from Influence_mapping demos/helpers.py::influence_4n (same as 'eg_cross_pop')
W = dict(wEE=1.1, wII=2.5, wEI=2.89, wIE=2.89)
SIGMA_RATIO = 1.5                    # sigma_I / sigma_E
LOW, HIGH = (0.2, 0.2), (0.2, 0.5)   # (rho_E, rho_I), Fig. 4l caption


def influence_2pair(rhoE, rhoI, gE, gI, wEE, wII, wEI, wIE, ratio=SIGMA_RATIO, delta=1.0):
    """E1 -> E2 influence; verbatim algebra of helpers.influence_4n, scalar gains."""
    b = 1 / np.sqrt(2 * np.pi)   # I kernel peak factor (code convention)
    a = b * ratio                # E kernel peak factor: a/b = sigma_I/sigma_E

    def mode(s):  # s=+1 symmetric, s=-1 antisymmetric mode
        cE, cI = 1 + s * gE, 1 + s * gI
        num = delta * (1 + cI * rhoI * b * wII)
        den = 2 * ((1 - cE * rhoE * a * wEE) * (1 + cI * rhoI * b * wII)
                   + cI * cE * rhoE * rhoI * a * b * wEI * wIE)
        return num / den

    return mode(1) - mode(-1)


def main():
    gE = np.linspace(0.012, 1, 200)
    gI = gE ** (1 / SIGMA_RATIO**2)
    assert abs(0.012 ** (1 / SIGMA_RATIO**2) - 0.14) < 0.005
    fig, ax = plt.subplots(figsize=(2.2, 1.8), dpi=200)
    for (rE, rI), c, lab in [(LOW, "darkgrey", "low"), (HIGH, "dimgrey", "high")]:
        y = influence_2pair(rE, rI, gE, gI, **W)
        ax.plot(gE, y, color=c, label=rf"{lab}: $\rho_E$={rE}, $\rho_I$={rI}")
        print(f"{lab}: infl(gE=0.012)={y[0]:.4f}, infl(gE=1)={y[-1]:.4f}, min={y.min():.4f}")
    ax.axhline(0, color="k", ls="--", lw=0.7)
    ax.set(xlabel=r"Functional coupling ($\gamma_E$)", ylabel="Influence (a.u.)", xticks=[0, 1])
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(fontsize=5, frameon=False, loc="lower left")
    fig.tight_layout()
    out = Path(__file__).resolve().parent.parent / "figures" / (Path(__file__).stem + ".png")
    fig.savefig(out, bbox_inches="tight")
    print("saved", out)


if __name__ == "__main__":
    main()
