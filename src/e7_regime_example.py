"""E7e: example of the regime 'clustered ensemble suppresses, dispersed ensemble facilitates' (low gain).

Found by e7_lr_scan.py: needs iso long-range E->E (wide, strong) on a weakly self-exciting local circuit.
Example (Fig. 4i gains, wII = 2.5, wEI = wIE = 3.0, sigma_I/sigma_E = 1.5):
  wEE = 0.3 local; long-range iso E->E wEE_lr = 2.0, sigma_lr = 4 sigma_E (1 mm), kappa_lr = 2, no long-range E->I.
Orientation-resolved ring (src/feature_ring.py, kappaE 1, kappaI 0.5, 8 orientations, L = 40, dx 0.05),
linear, E targets with a common orientation (similar) or random orientations.
  clustered = n targets at one position; dispersed = n targets uniform in an 8 sigma_E window (100 draws).
Readout: non-target E; pooled over orientation unless stated. Rate injection (sign same for input inside gain).

Usage: python src/e7_regime_example.py -> figures/e7_regime_example.png
"""
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from feature_ring import FeatureRing  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
W = dict(wEE=0.3, wEI=3.0, wIE=3.0, wII=2.5)
LR = dict(wEE_lr=2.0, wIE_lr=0.0, sigma_lr=4.0, kappa_lr=2.0)
GAINS = {"low": (0.23, 0.32), "high": (0.43, 1.88)}
G = dict(L=40.0, nx=800, ntheta=8, kappaE=1.0, kappaI=0.5)
NS = (1, 2, 4, 8, 16, 32)
NDRAW = 100


def ring(rho, lr=True):
    return FeatureRing(**W, **(LR if lr else {}), **G, rhoE=rho[0], rhoI=rho[1])


def pattern(f, rng, n, kind, sim):
    P = np.zeros((f.nx, f.ntheta))
    if kind == "clustered":
        xs = np.zeros(n, int)
    else:
        xs = np.round(rng.uniform(-4, 4, n) / f.dx).astype(int) % f.nx
    ths = np.zeros(n, int) if sim else rng.integers(0, f.ntheta, n)
    np.add.at(P, (xs, ths), 1.0)
    return P, xs, ths


def readouts(f, field, P, xs, ths):
    d = np.abs(f.x[:, None] - f.x[np.unique(xs)][None, :]); d = np.minimum(d, f.L - d).min(1)
    tgt = P > 0
    out = {}
    for R in (0.6, 2.4, 4.0):
        m = (d < R)[:, None] & ~tgt
        out[R] = field[m].mean()
    th_bar = np.angle(np.exp(2j * f.theta[0] * 0 + 2j * np.arange(f.ntheta)[ths] * np.pi / f.ntheta).mean()) / 2
    dth = np.abs((np.arange(f.ntheta) * np.pi / f.ntheta - th_bar + np.pi / 2) % np.pi - np.pi / 2)
    m24 = (d < 2.4)[:, None] & ~tgt
    out["iso"] = field[m24 & (dth <= np.pi / 8)[None, :]].mean()
    out["ortho"] = field[m24 & (dth >= 3 * np.pi / 8)[None, :]].mean()
    return out, d


def main():
    rng = np.random.default_rng(0)
    fig, axs = plt.subplots(2, 4, figsize=(18, 8.5), gridspec_kw=dict(wspace=0.35, hspace=0.42))
    summary = {}
    for gi, (g, rho) in enumerate(GAINS.items()):
        f = ring(rho)
        psi = f.influence("E")["E"]
        print(g, "max eig", round(f.max_eig(), 3))
        # (a) single-target field pooled over orientation vs distance, with / without LR
        a = axs[gi, 0]
        o = np.argsort(f.x); keep = f.x[o] > 0.05
        for lr, ls, lab in ((True, "-", "with long-range"), (False, "--", "local only")):
            ff = ring(rho, lr).influence("E")["E"].sum(1) * 1.0
            a.plot(f.x[o][keep], (ff * 0 + ff)[o][keep] / f.ntheta * f.ntheta / f.ntheta, ls, color="k", lw=1.2, label=lab)
        a.axhline(0, color="0.6", lw=0.5); a.set_xlim(0, 12)
        a.set_xlabel("distance from target (σE)", fontsize=8)
        a.set_ylabel("single-target E→E influence (θ-summed)", fontsize=8)
        a.set_title(f"{g} gain: one E target", fontsize=9); a.tick_params(labelsize=7)
        if gi == 0:
            a.legend(fontsize=7, frameon=False)
        # (b) n scan: clustered vs dispersed readout (R = 2.4)
        b = axs[gi, 1]
        res = {}
        for kind in ("clustered", "dispersed"):
            for sim in (True, False):
                y = []
                for n in NS:
                    vals = []
                    for _ in range(1 if kind == "clustered" else NDRAW):
                        P, xs, ths = pattern(f, rng, n, kind, sim)
                        fld = f.influence("E", pattern=P)["E"]
                        vals.append(readouts(f, fld, P, xs, ths)[0][2.4])
                    y.append(np.mean(vals))
                res[(kind, sim)] = y
                b.plot(NS, y, marker="o", ms=3, lw=1.2, color="#c0392b" if kind == "clustered" else "#2c6fbb",
                       ls="-" if sim else "--",
                       label=f"{kind}, {'similar' if sim else 'random'} θ" if gi == 0 else None)
        b.axhline(0, color="0.6", lw=0.5); b.set_xscale("log", base=2)
        b.set_xlabel("n targets", fontsize=8); b.set_ylabel("mean non-target E change within 2.4σE", fontsize=8)
        b.set_title(f"{g} gain: size scan", fontsize=9); b.tick_params(labelsize=7)
        if gi == 0:
            b.legend(fontsize=7, frameon=False)
        summary[g] = res
        # (c) distance profiles, n = 8, similar orientation
        c = axs[gi, 2]
        for kind, col in (("clustered", "#c0392b"), ("dispersed", "#2c6fbb")):
            prof = np.zeros(int(8 / f.dx)); cnt = np.zeros_like(prof)
            for _ in range(1 if kind == "clustered" else NDRAW):
                P, xs, ths = pattern(f, rng, 8, kind, True)
                fld = f.influence("E", pattern=P)["E"].mean(1)
                d = np.abs(f.x[:, None] - f.x[np.unique(xs)][None, :]); d = np.minimum(d, f.L - d).min(1)
                bi = np.rint(d / f.dx).astype(int)
                m = (bi < prof.size) & (d > 1e-9)
                np.add.at(prof, bi[m], fld[m]); np.add.at(cnt, bi[m], 1)
            c.plot(np.arange(prof.size) * f.dx, prof / np.maximum(cnt, 1), color=col, label=kind)
        c.axhline(0, color="0.6", lw=0.5); c.set_xlim(0, 8)
        c.set_xlabel("distance to nearest target (σE)", fontsize=8)
        c.set_ylabel("non-target E change (θ-mean)", fontsize=8)
        c.set_title(f"{g} gain: n = 8 similar targets", fontsize=9); c.tick_params(labelsize=7)
        if gi == 0:
            c.legend(fontsize=7, frameon=False)
        # (d) iso vs ortho non-targets within 2.4σE
        d_ = axs[gi, 3]
        labs, vals = [], []
        for kind in ("clustered", "dispersed"):
            for key in ("iso", "ortho"):
                v = []
                for _ in range(1 if kind == "clustered" else NDRAW):
                    P, xs, ths = pattern(f, rng, 8, kind, True)
                    fld = f.influence("E", pattern=P)["E"]
                    v.append(readouts(f, fld, P, xs, ths)[0][key])
                labs.append(f"{kind}\n{key}"); vals.append(np.mean(v))
        d_.bar(range(4), vals, color=["#c0392b", "#e6a8a0", "#2c6fbb", "#9bbbdc"])
        d_.set_xticks(range(4)); d_.set_xticklabels(labs, fontsize=7)
        d_.axhline(0, color="0.5", lw=0.5)
        d_.set_title(f"{g} gain: n = 8 similar, within 2.4σE\niso vs ortho non-targets", fontsize=9)
        d_.tick_params(labelsize=7)
    fig.suptitle("E7: a regime where clustered ensembles suppress and dispersed ensembles facilitate "
                 "at low gain (iso long-range E→E, wEE 0.3, wEI = wIE 3.0, wEE_lr 2.0, σ_lr 4σE). "
                 "Linear, rate injection", fontsize=9)
    fig.savefig(ROOT / "figures" / "e7_regime_example.png", dpi=160, bbox_inches="tight")
    for g, res in summary.items():
        print(g, {f"{k[0]}-{'sim' if k[1] else 'rand'}": [round(x, 5) for x in v] for k, v in res.items()})


if __name__ == "__main__":
    main()
