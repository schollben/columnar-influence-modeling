"""S4: five Cross-Dominant-Suppressive criteria, published 1D ring vs 2D isotropic sheet.

Scan as in paper Fig. 4d/e and Supp. Fig. 8: wEE 0.1-2.6, sqrt(wEI wIE) 0.1-3.1 (wEI = wIE),
step 0.1, wII = 2.5, sigma_I/sigma_E = 1.5. Gains: rho = 1 (Fig. 4e) and the Fig. 4i pairs
low (0.23, 0.32), high (0.43, 1.88).
1D: periodic ring, 10 sigma_E, 100 sites (the published model; reproduces the release).
2D: periodic sheet, 12 sigma_E, dx = 0.1 sigma_E; convergence check on 16 sigma_E, dx = 0.05.

Criterion signs do not depend on the opto convention (rate injection vs input inside
the gain differ by rho_E > 0 for an E target); profile magnitudes do, so Fig. B shows both.

Usage: python src/s4_cd_criteria_2d.py
  -> figures/s4_cd_criteria_2d_regions.png   (criteria maps, rho = 1, 1D vs 2D)
  -> figures/s4_cd_criteria_2d_gains.png     (all-five region at the three gain settings)
  -> figures/s4_cd_criteria_2d_profiles.png  (E-E and E-I influence vs distance, 1D vs 2D)
  -> figures/s4_cd_criteria_2d_summary.csv   (counts per criterion)
"""
from pathlib import Path
import csv
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sheet2d import Sheet, cd_criteria, radial_profile  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures"
NAME = "s4_cd_criteria_2d"
WEE = np.round(np.arange(0.1, 2.65, 0.1), 2)
WX = np.round(np.arange(0.1, 3.15, 0.1), 2)
WII, RATIO = 2.5, 1.5
GAINS = {"rho = 1": (1.0, 1.0), "low (0.23, 0.32)": (0.23, 0.32), "high (0.43, 1.88)": (0.43, 1.88)}
GEOMS = {"1D ring": dict(dim=1, L=10.0, n=100),
         "2D sheet": dict(dim=2, L=12.0, n=120),
         "2D fine": dict(dim=2, L=16.0, n=320)}
CRIT = [("stable", "(a) stable, all k"), ("c_avg", "(b) mean < 0 within 2.4"),
        ("c_local", "(c) mean < 0 within 0.6"), ("c_min_away", "(d) min away from target"),
        ("c_ld", "(e) < 0 at 2.4"), ("all5", "all five")]
EG = {"LELI (Fig. 4b)": (2.49, 2.39), "CD (Fig. 4c)": (1.1, 2.89)}


def scan(geom, rho):
    keys = [k for k, _ in CRIT] + ["published4", "c_net_k0"]
    res = {k: np.zeros((len(WX), len(WEE)), bool) for k in keys}
    for i, wx in enumerate(WX):
        for j, wee in enumerate(WEE):
            c = cd_criteria(Sheet(wee, wx, wx, WII, RATIO, *rho, **geom))
            for k in keys:
                res[k][i, j] = c[k]
    return res


def show(ax, mask, title, color):
    ax.pcolormesh(WEE, WX, mask, cmap=matplotlib.colors.ListedColormap(["#f2f2f2", color]),
                  vmin=0, vmax=1, shading="nearest")
    ax.set_title(title, fontsize=8)
    ax.set_aspect("equal")
    for lab, (x, y) in EG.items():
        ax.plot(x, y, "k+", ms=5)
        ax.annotate(lab.split()[0], (x, y), xytext=(3, 3), textcoords="offset points", fontsize=6)


def main():
    OUT.mkdir(exist_ok=True)
    results = {(g, r): scan(GEOMS[g], GAINS[r]) for g in GEOMS for r in GAINS}

    # --- summary table ---
    rows = []
    for (g, r), res in results.items():
        row = dict(geometry=g, gains=r, n_points=res["stable"].size)
        row.update({k: int(res[k].sum()) for k in res})
        rows.append(row)
    with open(OUT / f"{NAME}_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    for row in rows:
        print(row)
    for r in GAINS:   # 2D grid convergence
        a, b = results[("2D sheet", r)], results[("2D fine", r)]
        print(f"2D vs 2D fine, {r}: points that differ per criterion:",
              {k: int((a[k] != b[k]).sum()) for k in a})
        d1 = results[("1D ring", r)]
        print(f"1D vs 2D, {r}: all5 only 1D {int((d1['all5'] & ~a['all5']).sum())}, "
              f"only 2D {int((a['all5'] & ~d1['all5']).sum())}")

    # --- Fig. A: criteria maps at rho = 1 ---
    fig, axs = plt.subplots(2, len(CRIT), figsize=(13, 4.8), sharex=True, sharey=True)
    for r_i, g in enumerate(["1D ring", "2D sheet"]):
        res = results[(g, "rho = 1")]
        for c_i, (k, lab) in enumerate(CRIT):
            show(axs[r_i, c_i], res[k], lab if r_i == 0 else "",
                 "#1b9e77" if k != "all5" else "#d95f02")
        axs[r_i, 0].set_ylabel(f"{g}\n" + r"$\sqrt{w_{EI}w_{IE}}$")
    for ax in axs[-1]:
        ax.set_xlabel(r"$w_{EE}$")
    fig.suptitle(r"Cross-Dominant-Suppressive criteria, $w_{II}$ = 2.5, $\sigma_I/\sigma_E$ = 1.5, "
                 r"$\rho_E=\rho_I=1$ (signs convention-independent)", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / f"{NAME}_regions.png", dpi=200)

    # --- Fig. B: all-five region at three gain settings, 1D outline over 2D fill ---
    fig, axs = plt.subplots(1, 3, figsize=(9, 3.4), sharey=True)
    for ax, r in zip(axs, GAINS):
        show(ax, results[("2D sheet", r)]["all5"], f"gains {r}", "#d95f02")
        ax.contour(WEE, WX, results[("1D ring", r)]["all5"].astype(float), levels=[0.5],
                   colors="k", linewidths=1)
        ax.contour(WEE, WX, results[("2D sheet", r)]["stable"].astype(float), levels=[0.5],
                   colors="0.4", linewidths=0.8, linestyles="--")
        ax.set_xlabel(r"$w_{EE}$")
    axs[0].set_ylabel(r"$\sqrt{w_{EI}w_{IE}}$")
    fig.suptitle("All five criteria: 2D (fill), 1D ring (black outline); dashed = 2D stability edge",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / f"{NAME}_gains.png", dpi=200)

    # --- Fig. C: influence profiles, 1D vs 2D, both conventions ---
    fig, axs = plt.subplots(2, 2, figsize=(8, 5.6), sharex=True)
    for col, (lab, (wee, wx)) in enumerate(EG.items()):
        for g, ls in (("1D ring", "--"), ("2D sheet", "-")):
            for rho_lab, rho, colr in (("rho = 1", (1, 1), "k"),
                                       ("high (0.43, 1.88)", (0.43, 1.88), "#d95f02")):
                s = Sheet(wee, wx, wx, WII, RATIO, *rho, **GEOMS[g])
                for conv, mk in (("rate", None), ("gain", ".")):
                    if rho == (1, 1) and conv == "gain":
                        continue
                    f = s.influence("E", conv)
                    for row, p in enumerate("EI"):
                        r, prof = radial_profile(f[p], s, rmax=4.0)
                        axs[row, col].plot(r, prof, ls=ls, color=colr, marker=mk, ms=2,
                                           markevery=4, lw=1,
                                           label=f"{g}, {rho_lab}, {conv}" if row == 0 else None)
        for row, p in enumerate("EI"):
            ax = axs[row, col]
            ax.axhline(0, color="0.7", lw=0.5)
            for x in (0.6, 2.4):
                ax.axvline(x, color="0.85", lw=0.5)
            ax.set_title(f"{lab}: E target -> {p}", fontsize=8)
            ax.set_ylabel(r"influence density (per unit input, $\sigma_E^{-d}$)", fontsize=7)
        axs[1, col].set_xlabel(r"distance ($\sigma_E$)")
    axs[0, 0].legend(fontsize=5.5, frameon=False)
    fig.suptitle("E-target influence vs distance. 1D dashed, 2D solid; markers = input inside gain",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / f"{NAME}_profiles.png", dpi=200)


if __name__ == "__main__":
    main()
