"""E2: linear ensemble influence vs number, spacing and orientation similarity of E targets.

Ring with orientation dimension (L = 40 sigma_E, dx = 0.05, 16 orientations, kappaE = 1,
kappaI = 0.5), rho = 1, rate injection (= input inside gain at rho_E = 1; at other gains
the gain convention multiplies every number by rho_E). Targets: n E sites in a line with
spacing s (sigma_E); orientations spread evenly over `spread` degrees around 0, randomly
assigned to positions (5 seeds averaged). In the linear model the ensemble field is
exactly the sum of single-target fields, so everything here is overlap geometry:
- target term: mean over targets of the recurrent input from the other targets
  (ensemble response at a target minus its single-target recurrent response);
- non-target means within 0.6 sigma_E and 2.4 sigma_E of the nearest target (all orientations),
  and the iso subset (within 22.5 deg of that target's orientation).
Densities per unit input mass per target (sigma_E^-1); single-target value shown for scale.

Gain pairs: rho = 1, low (0.23, 0.32), high (0.43, 1.88) (Fig. 4i), one figure each.

Usage: python src/e2_ensemble_linear.py -> figures/e2_ensemble_linear_{rho1,low,high}.png, .csv
"""
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from feature_ring import FeatureRing, SETS  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "figures" / "e2_ensemble_linear.png"
GAINS = {"rho1": (1.0, 1.0), "low": (0.23, 0.32), "high": (0.43, 1.88)}
GRID = dict(L=40.0, nx=800, ntheta=16, kappaE=1.0, kappaI=0.5)
NS = (1, 2, 4, 8, 16, 32)
SS = (0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0)
SPREADS = (0, 45, 90, 180)
SEEDS = 5


def layout(f, n, s, spread, seed):
    ix = np.round((np.arange(n) - (n - 1) / 2) * s / f.dx).astype(int) % f.nx
    if spread >= 180:
        th = np.arange(n) * f.ntheta // n if n <= f.ntheta else np.arange(n) % f.ntheta
    else:
        th = np.round((np.arange(n) / max(n - 1, 1) - 0.5) * spread / (180 / f.ntheta))
    th = np.random.default_rng(seed).permutation(th.astype(int) % f.ntheta)
    return ix, th


def metrics(f, fields, single, ix, ith):
    P = np.zeros((f.nx, f.ntheta)); P[ix, ith] = 1
    tgt = P > 0
    out = dict(target=fields["E"][tgt].mean() - single["E"][0, 0])
    # distance (x) to nearest target, and that target's orientation
    d = np.abs(f.x[:, None] - f.x[ix][None, :])
    d = np.minimum(d, f.L - d)
    near = np.argmin(d, 1)
    dmin = d[np.arange(f.nx), near]
    dth = np.abs(np.arange(f.ntheta)[None, :] - ith[near][:, None]) % f.ntheta
    dth = np.minimum(dth, f.ntheta - dth) * 180 / f.ntheta
    D = np.broadcast_to(dmin[:, None], P.shape)
    for q in "EI":
        nt = ~tgt if q == "E" else np.ones_like(tgt)
        for lab, r in (("near", 0.6), ("avg", 2.4)):
            w = nt & (D < r)
            out[f"{q}_{lab}"] = fields[q][w].mean()
            out[f"{q}_{lab}_iso"] = fields[q][w & (dth <= 22.5)].mean()
    return out


def run(p, rho=(1.0, 1.0)):
    f = FeatureRing(**p, **GRID, rhoE=rho[0], rhoI=rho[1])
    single = f.influence("E")
    rows = []
    for spread in SPREADS:
        for n in NS:
            for s in SS:
                if (n - 1) * s > f.L / 2 - 3:
                    continue
                acc = []
                for seed in range(SEEDS if spread and n > 1 else 1):
                    ix, ith = layout(f, n, s, spread, seed)
                    P = np.zeros((f.nx, f.ntheta)); P[ix, ith] = 1
                    acc.append(metrics(f, f.influence("E", pattern=P), single, ix, ith))
                rows.append(dict(spread=spread, n=n, s=s,
                                 **{k: np.mean([a[k] for a in acc]) for k in acc[0]}))
    return f, single, rows


def main():
    import csv
    allrows = []
    for gname, rho in GAINS.items():
        allrows += figure(gname, rho)
    with open(OUT.with_suffix(".csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(allrows[0]))
        w.writeheader(); w.writerows(allrows)


def figure(gname, rho):
    panels = [("target", 0, "target term: input from other targets (E)"),
              ("target", 180, "target term, orientations spread 180°"),
              ("E_near", 0, "non-target E within 0.6σE (iso ensemble)"),
              ("E_near", 180, "non-target E within 0.6σE (spread 180°)"),
              ("I_near", 0, "I within 0.6σE (iso ensemble)")]
    fig, axs = plt.subplots(3, 6, figsize=(19, 9), gridspec_kw=dict(wspace=0.35, hspace=0.45))
    cols = plt.cm.viridis(np.linspace(0, 0.9, len(NS)))
    allrows = []
    for r, (name, p) in enumerate(SETS.items()):
        f, single, rows = run(p, rho)
        allrows += [dict(set=name, gains=gname, **x) for x in rows]
        for c, (key, spread, title) in enumerate(panels):
            a = axs[r, c]
            for n, col in zip(NS, cols):
                xs = [x for x in rows if x["n"] == n and x["spread"] == spread]
                a.plot([x["s"] for x in xs], [x[key] for x in xs], "o-", ms=2, lw=1,
                       color=col, label=f"n = {n}")
            a.axhline(0, color="0.7", lw=0.5)
            a.set_xscale("log"); a.tick_params(labelsize=6)
            a.set_title(f"{name}\n{title}", fontsize=7)
            a.set_xlabel("spacing s (σE)", fontsize=7)
        # similarity at fixed n
        a = axs[r, 5]
        for s, ls in ((0.1, ":"), (0.5, "-"), (1.0, "--"), (2.0, "-.")):
            for key, col in (("target", "k"), ("E_near", "#c0392b")):
                xs = [x for x in rows if x["n"] == 8 and x["s"] == s]
                a.plot([x["spread"] for x in xs], [x[key] for x in xs], ls, color=col, lw=1,
                       label=f"{key}, s = {s}")
        a.axhline(0, color="0.7", lw=0.5); a.tick_params(labelsize=6)
        a.set_xlabel("orientation spread (deg)", fontsize=7)
        a.set_title(f"{name}\nn = 8: similarity (black target, red non-target E)", fontsize=7)
        if r == 0:
            axs[0, 0].legend(fontsize=6, frameon=False)
            a.legend(fontsize=5, frameon=False, ncol=2)
    fig.suptitle("E2: linear ensemble influence (total field, unit input mass per target, densities; rate "
                 f"injection; gains (ρE, ρI) = {rho}; κE = 1, κI = 0.5). Input inside gain: × ρE.",
                 fontsize=9)
    fig.savefig(OUT.with_name(f"{OUT.stem}_{gname}.png"), dpi=170, bbox_inches="tight")
    plt.close(fig)
    return allrows


if __name__ == "__main__":
    main()
