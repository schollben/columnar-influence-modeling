"""Plots for E6 (src/e6_ensembles_cell_ring.py). Figures named e6_ensembles_cell_ring_*.png."""
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

from e6_ensembles_cell_ring import GAINS, SCEN, NS, DS, SIMS, COUPS, DBIN, SBIN, NQ

FIG = Path(__file__).resolve().parents[1] / "figures"
STEM = "e6_ensembles_cell_ring"
S, G = list(SCEN), list(GAINS)
CONV = "rate injection (input inside gain: × ρE)"


def _div(a, b):
    with np.errstate(invalid="ignore", divide="ignore"):
        return np.where(b > 0, a / b, np.nan)


def _norm(v):
    m = np.nanmax(np.abs(v)) if np.any(np.isfinite(v)) else 1
    return TwoSlopeNorm(0, -m, m)


def plot_geometry(z):
    cen = (DBIN[:-1] + DBIN[1:]) / 2
    fig, axs = plt.subplots(2, 4, figsize=(17, 7), gridspec_kw=dict(wspace=0.3, hspace=0.4))
    cols = plt.cm.viridis(np.linspace(0, 0.9, len(NS)))
    for gi, g in enumerate(G):
        for pi, pop in enumerate("EI"):
            for k, (D, sim) in enumerate(((0.0, "any"), (8.0, "any"))):
                a = axs[pi, 2 * gi + k]
                for ni, n in enumerate(NS):
                    idx = (0, gi, ni, DS.index(D), SIMS.index(sim), 0)
                    y = _div(z["prof"][idx][pi], z["cprof"][idx][pi])
                    if np.all(np.isnan(y)):
                        continue
                    a.plot(cen, y, color=cols[ni], lw=1.2, label=f"n = {n}")
                a.axhline(0, color="0.6", lw=0.5)
                a.set_title(f"{g} gain, onto {pop}: "
                            f"{'co-located (one position)' if D == 0 else f'dispersed over {D:g}σE'}",
                            fontsize=8)
                a.set_xlabel("distance to nearest target (σE)", fontsize=7)
                a.set_ylabel("influence (per cell, summed over targets)", fontsize=7)
                a.tick_params(labelsize=6)
    axs[0, 0].legend(fontsize=6, frameon=False)
    fig.suptitle(f"E6 (1) Geometry: non-target influence vs distance, scenario A, any orientation. "
                 f"ISN+CD, {CONV}", fontsize=9)
    fig.savefig(FIG / f"{STEM}_geometry.png", dpi=160, bbox_inches="tight")


def plot_size_density(z):
    metrics = (("E_near", "non-target E < 0.6σE"), ("E_avg", "non-target E < 2.4σE"),
               ("I_near", "I < 0.6σE"), ("E_avg_per", "non-target E < 2.4σE, per target"))
    fig, axs = plt.subplots(4, 4, figsize=(16, 13), gridspec_kw=dict(wspace=0.35, hspace=0.5))
    for r, (g, sim) in enumerate([(g, s) for g in G for s in SIMS]):
        gi, mi = G.index(g), SIMS.index(sim)
        for c_, (key, lab) in enumerate(metrics):
            a = axs[r, c_]
            v = z["E_avg"][0, gi, :, :, mi, 0] / np.array(NS)[:, None] if key == "E_avg_per" \
                else z[key][0, gi, :, :, mi, 0]
            im = a.imshow(v, origin="lower", aspect="auto", cmap="RdBu_r", norm=_norm(v))
            a.set_xticks(range(len(DS))); a.set_xticklabels([f"{d:g}" for d in DS], fontsize=6)
            a.set_yticks(range(len(NS))); a.set_yticklabels(NS, fontsize=6)
            a.set_xlabel("window D (σE); 0 = co-located", fontsize=7); a.set_ylabel("n targets", fontsize=7)
            a.set_title(f"{g} gain, {sim} θ: {lab}", fontsize=8)
            fig.colorbar(im, ax=a, fraction=0.05).ax.tick_params(labelsize=6)
    fig.suptitle(f"E6 (2) Size × density, scenario A (mean of 40 random ensembles; blank = not "
                 f"realisable). ISN+CD, {CONV}", fontsize=9)
    fig.savefig(FIG / f"{STEM}_size_density.png", dpi=160, bbox_inches="tight")


def plot_function(z):
    n = 8
    ni = NS.index(n)
    fig, axs = plt.subplots(4, 4, figsize=(17, 13), gridspec_kw=dict(wspace=0.35, hspace=0.55))
    for r, (g, D) in enumerate([(g, D) for g in G for D in (0.5, 4.0)]):
        gi, di = G.index(g), DS.index(D)
        a = axs[r, 0]
        idx = (0, gi, ni, di, 0, 0)
        v = _div(z["acc_ds"][idx], z["cnt_ds"][idx])
        im = a.imshow(v.T, origin="lower", aspect="auto", cmap="RdBu_r", norm=_norm(v),
                      extent=[DBIN[0], DBIN[-1], SBIN[0], SBIN[-1]])
        a.set_xlabel("distance to nearest target (σE)", fontsize=7)
        a.set_ylabel("similarity to ensemble cos2Δθ", fontsize=7)
        a.set_title(f"{g} gain, n {n} in {D:g}σE: A, distance × similarity", fontsize=8)
        fig.colorbar(im, ax=a, fraction=0.05).ax.tick_params(labelsize=6)
        for k, scn in enumerate(S):
            a = axs[r, k + 1]
            si = S.index(scn)
            ki = 1 if scn != "A" else 0
            idx = (si, gi, ni, di, 0, ki)
            v = _div(z["acc_dc"][idx], z["cnt_dc"][idx])
            im = a.imshow(v.T, origin="lower", aspect="auto", cmap="RdBu_r", norm=_norm(v),
                          extent=[DBIN[0], DBIN[-1], 0, NQ])
            a.set_xlabel("distance to nearest target (σE)", fontsize=7)
            a.set_ylabel("coupling to ensemble (noise-corr sextile)", fontsize=7)
            a.set_title(f"{g}, {D:g}σE: {scn} ({'assembly ensemble' if ki else 'any ensemble'}), "
                        "distance × coupling", fontsize=8)
            fig.colorbar(im, ax=a, fraction=0.05).ax.tick_params(labelsize=6)
        for a in axs[r]:
            a.tick_params(labelsize=6)
    fig.suptitle(f"E6 (3) Non-target E influence vs distance, similarity and functional coupling "
                 f"to the ensemble (n = {n}). A tuning only, B specific E→E, C shared input. "
                 f"ISN+CD, {CONV}", fontsize=9)
    fig.savefig(FIG / f"{STEM}_function.png", dpi=160, bbox_inches="tight")


def plot_targets(z):
    fig, axs = plt.subplots(2, 4, figsize=(17, 7), gridspec_kw=dict(wspace=0.3, hspace=0.45))
    cols = plt.cm.viridis(np.linspace(0, 0.9, len(NS)))
    panels = (("A", "any", "any"), ("A", "similar", "any"), ("B", "any", "assembly"),
              ("C", "any", "assembly"))
    for gi, g in enumerate(G):
        for c_, (scn, sim, coup) in enumerate(panels):
            a = axs[gi, c_]
            for ni, n in enumerate(NS[1:], 1):
                y = z["target"][S.index(scn), gi, ni, :, SIMS.index(sim), COUPS.index(coup)]
                a.plot(range(len(DS)), y, "o-", ms=3, color=cols[ni], label=f"n = {n}")
            a.axhline(0, color="0.6", lw=0.5)
            a.set_xticks(range(len(DS))); a.set_xticklabels([f"{d:g}" for d in DS], fontsize=6)
            a.set_xlabel("window D (σE); 0 = co-located", fontsize=7)
            a.set_ylabel("input to each target from the others", fontsize=7)
            a.set_title(f"{g} gain: {scn}, {sim} θ, {coup} targets", fontsize=8)
            a.tick_params(labelsize=6)
    axs[0, 0].legend(fontsize=6, frameon=False)
    fig.suptitle(f"E6 (4) Targets: recurrent input each target receives from the rest of the "
                 f"ensemble. ISN+CD, {CONV}", fontsize=9)
    fig.savefig(FIG / f"{STEM}_targets.png", dpi=160, bbox_inches="tight")


def plot_all(path):
    z = dict(np.load(path))
    FIG.mkdir(exist_ok=True)
    plot_geometry(z); plot_size_density(z); plot_function(z); plot_targets(z)
