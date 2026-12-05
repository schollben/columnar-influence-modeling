"""S4b (part 1): CD criteria per target cell under random heterogeneous Gaussian connectivity.

Sheet: periodic 12 sigma_E, dx 0.2 sigma_E (60 x 60 sites, one E + one I each; isotropic
results at this dx agree with dx 0.1 within 4%, see notes). wII = 2.5, sigma_I/sigma_E = 1.5,
rho_E = rho_I = 1 (rate injection = input inside gain).
Heterogeneity (src/sheet_het.random_fields): per presynaptic site, smooth random fields
(correlation length 1 sigma_E) set width factor s, aspect ratio a (area-preserving),
long-axis angle phi and strength d; strength eta in {0, 0.1, 0.2, 0.3, 0.5}; E and I kernels
get independent fields. All 3,600 E sites are used as targets.

Usage: python src/s4b_random.py  (about 25 min on 4 cores)
  -> figures/s4b_random.npz, figures/s4b_random.png
"""
from pathlib import Path
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sheet_het import HetSheet, random_fields, cd_per_target  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures"
NAME = "s4b_random"
L, N = 12.0, 60
WII = 2.5
SETS = {"CD (0.6, 2.8)": (0.6, 2.8), "CD + ISN (2.0, 6.5)": (2.0, 6.5),
        "Fig. 4c (1.1, 2.89)": (1.1, 2.89), "LELI Fig. 4b (2.49, 2.39)": (2.49, 2.39)}
ETAS = [0.0, 0.1, 0.2, 0.3, 0.5]
SEEDS = [0, 1]
KEYS = ["c_avg", "c_local", "c_min_away", "c_ld", "all5"]


def run():
    targets = np.arange(N * N)
    res = {}
    for lab, (wee, wx) in SETS.items():
        for eta in ETAS:
            for seed in (SEEDS if eta > 0 else SEEDS[:1]):
                t = time.time()
                h = HetSheet(wee, wx, wx, WII, random_fields(N, L, eta, rng=100 + seed),
                             random_fields(N, L, eta, rng=200 + seed), L=L, n=N)
                lam = h.max_eig()
                c = cd_per_target(h, targets, stable=lam < 1)
                res[(lab, eta, seed)] = dict(lam=lam, **{k: c[k] for k in
                                                         ["local", "avg", "rmin", "ld"] + KEYS})
                print(f"{lab:28s} eta={eta:.1f} seed={seed} lam={lam:.3f} "
                      f"all5={np.mean(c['all5']):.3f} ({time.time() - t:.0f}s)", flush=True)
                del h
    flat = {f"{lab}|{eta}|{seed}|{k}": np.asarray(v)
            for (lab, eta, seed), d in res.items() for k, v in d.items()}
    np.savez_compressed(OUT / f"{NAME}.npz", **flat)
    return res


def load():
    z = np.load(OUT / f"{NAME}.npz")
    res = {}
    for key in z.files:
        lab, eta, seed, k = key.split("|")
        res.setdefault((lab, float(eta), int(seed)), {})[k] = z[key]
    return res


def plot(res):
    fig, axs = plt.subplots(2, len(SETS), figsize=(14, 6.4))
    cols = dict(zip(KEYS, ["#7570b3", "#1b9e77", "#66a61e", "#e6ab02", "#d95f02"]))
    labs = dict(c_avg="(b) mean<0 within 2.4", c_local="(c) mean<0 within 0.6",
                c_min_away="(d) min away", c_ld="(e) <0 at 2.4", all5="all five")
    for j, lab in enumerate(SETS):
        ax = axs[0, j]
        for k in KEYS:
            m = [np.mean([res[(lab, e, s)][k].mean() for s in SEEDS if (lab, e, s) in res]) for e in ETAS]
            ax.plot(ETAS, m, "o-", color=cols[k], lw=2.2 if k == "all5" else 1, ms=3, label=labs[k])
        st = [all(res[(lab, e, s)]["lam"] < 1 for s in SEEDS if (lab, e, s) in res) for e in ETAS]
        for e, ok in zip(ETAS, st):
            if not ok:
                ax.axvspan(e - 0.03, e + 0.03, color="0.85")
        ax.set_ylim(-0.03, 1.03)
        ax.set_title(lab, fontsize=8)
        ax.set_xlabel("heterogeneity η", fontsize=7)
        ax.tick_params(labelsize=6)
        if j == 0:
            ax.set_ylabel("fraction of E targets passing", fontsize=7)
            ax.legend(fontsize=5.5, frameon=False)
        ax = axs[1, j]
        data = [np.concatenate([res[(lab, e, s)]["local"] for s in SEEDS if (lab, e, s) in res])
                for e in ETAS]
        ok = [np.isfinite(d).all() for d in data]
        if any(ok):
            ax.violinplot([d for d, o in zip(data, ok) if o],
                          positions=[e for e, o in zip(ETAS, ok) if o], widths=0.07, showmedians=True)
        ax.set_xlim(-0.05, 0.55)
        ax.axhline(0, color="0.5", lw=0.6)
        ax.set_xlabel("heterogeneity η", fontsize=7)
        ax.tick_params(labelsize=6)
        if j == 0:
            ax.set_ylabel("mean E→E influence within 0.6σE\n(per target, density)", fontsize=7)
    fig.suptitle("Random heterogeneous Gaussian kernels (width, aspect, axis, strength; ℓ = 1σE): "
                 "CD criteria per target cell. wII 2.5, σI/σE 1.5, ρ = 1. Grey band = unstable",
                 fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / f"{NAME}.png", dpi=200)


if __name__ == "__main__":
    OUT.mkdir(exist_ok=True)
    res = load() if "--plot" in sys.argv else run()
    plot(res)
