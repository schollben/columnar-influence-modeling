"""E5: cell-level ring. Does single-cell influence follow tuning similarity, distance, or
functional coupling, and does it matter whether coupling comes from shared input or from
specific E->E connectivity?

CellRing (src/cell_ring.py): 12 sigma_E ring, 120 positions x (8 E + 2 I) cells, 1D map
theta = pi x / 3.5 sigma_E with 20 deg jitter, per-cell kappa ~ Beta(3, 2) for E and I outputs,
dense expected weights. Functional coupling = noise correlation of the zero-frequency rate
covariance (input noise inside the gain). Three scenarios, each with 40 assemblies of 10 E cells
drawn at random (independent of position and orientation):
  A  baseline: assemblies are labels only (no extra coupling)
  B  connectivity: extra E->E within assemblies (w_assem = 0.5)
  C  shared input: common input noise to assembly members (sigma_shared = sigma_private)
Influence: rate injection (input inside gain = rho_E x these for E targets), E target -> E.
Gain pairs: low (0.23, 0.32) and high (0.43, 1.88).

Usage: python src/e5_coupling_vs_similarity.py -> figures/e5_coupling_vs_similarity.{png,csv}
"""
from pathlib import Path
import csv
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cell_ring import CellRing, SETS  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures" / "e5_coupling_vs_similarity.png"
GAINS = {"low": (0.23, 0.32), "high": (0.43, 1.88)}
SCEN = {"A baseline": dict(w_assem=0.0, shared=0.0),
        "B specific E→E": dict(w_assem=0.5, shared=0.0),
        "C shared input": dict(w_assem=0.0, shared=1.0)}
BINS = np.arange(0, 3.01, 0.25)


def pairs(c, scen):
    R = c.influence("rate")
    C = c.corr(c.noise_cov(1.0, scen["shared"]))
    E = np.where(c.is_E)[0]
    i, j = np.meshgrid(E, E, indexing="ij")
    off = i != j
    i, j = i[off], j[off]
    d = c.dist(i, j)
    keep = d <= BINS[-1]
    i, j, d = i[keep], j[keep], d[keep]
    sim = np.cos(2 * c.dtheta(i, j))
    partner = (c.assem[i] == c.assem[j]) & (c.assem[i] >= 0)
    return dict(psi=R[i, j], nc=C[i, j], sim=sim, d=d, partner=partner, W=c.W()[i, j])


def demean_by_bin(v, d):
    b = np.digitize(d, BINS)
    out = v.copy()
    for k in np.unique(b):
        m = b == k
        out[m] -= v[m].mean()
    return out


def stats(P):
    """Partial correlations of influence with similarity and noise corr, distance removed."""
    psi = demean_by_bin(P["psi"], P["d"])
    out = {}
    for k in ("sim", "nc"):
        out[f"r_psi_{k}"] = np.corrcoef(psi, demean_by_bin(P[k], P["d"]))[0, 1]
    far = P["d"] > 1.0
    out["psi_partner_far"] = P["psi"][far & P["partner"]].mean()
    out["psi_nonpartner_far"] = P["psi"][far & ~P["partner"]].mean()
    out["nc_partner_far"] = P["nc"][far & P["partner"]].mean()
    out["nc_nonpartner_far"] = P["nc"][far & ~P["partner"]].mean()
    return out


def main():
    rows = []
    cases = [(s, g) for s in ("CD (Fig. 4c)", "ISN+CD (S4)") for g in GAINS]
    fig, axs = plt.subplots(len(cases), 6, figsize=(21, 3.3 * len(cases)),
                            gridspec_kw=dict(wspace=0.38, hspace=0.6))
    rng = np.random.default_rng(0)
    for r, (sname, gname) in enumerate(cases):
        rho = GAINS[gname]
        for k, (scn, scen) in enumerate(SCEN.items()):
            c = CellRing(**SETS[sname], rhoE=rho[0], rhoI=rho[1], n_assem=40,
                         w_assem=scen["w_assem"])
            P = pairs(c, scen)
            st = stats(P)
            rows.append(dict(set=sname, gains=gname, scenario=scn, max_eig=c.max_eig(), **st))
            a, b = axs[r, 2 * k], axs[r, 2 * k + 1]
            cen = (BINS[:-1] + BINS[1:]) / 2
            bi = np.digitize(P["d"], BINS) - 1
            for lab, m, col, ls in (("similar (cos2Δθ > 0.5)", P["sim"] > 0.5, "#c0392b", "-"),
                                    ("dissimilar (< −0.5)", P["sim"] < -0.5, "#2c6fbb", "-"),
                                    ("assembly partners", P["partner"], "k", "--")):
                y = [P["psi"][m & (bi == q)].mean() if np.any(m & (bi == q)) else np.nan
                     for q in range(len(cen))]
                a.plot(cen, y, ls, color=col, lw=1.2, marker="o", ms=2, label=lab)
            a.axhline(0, color="0.6", lw=0.5)
            a.set_title(f"{sname}, {gname} gain\n{scn}: influence vs distance", fontsize=7.5)
            a.set_xlabel("distance (σE)", fontsize=7); a.set_ylabel("E→E influence (per cell)", fontsize=7)
            # influence vs functional coupling (noise corr), distance removed
            sub = rng.choice(P["psi"].size, min(6000, P["psi"].size), replace=False)
            psi_r = demean_by_bin(P["psi"], P["d"])
            nc_r = demean_by_bin(P["nc"], P["d"])
            b.scatter(nc_r[sub], psi_r[sub], s=2, c=np.where(P["partner"][sub], "k", "0.75"), alpha=0.6)
            pm = P["partner"]
            b.scatter(nc_r[pm], psi_r[pm], s=3, c="k", alpha=0.8, label="partners")
            b.axhline(0, color="0.6", lw=0.5); b.axvline(0, color="0.6", lw=0.5)
            b.set_title(f"influence vs functional coupling (distance removed)\n"
                        f"r(ψ, noise corr) {st['r_psi_nc']:+.2f}, r(ψ, cos2Δθ) {st['r_psi_sim']:+.2f}",
                        fontsize=7.5)
            b.set_xlabel("noise corr − distance mean", fontsize=7)
            b.set_ylabel("ψ − distance mean", fontsize=7)
            for ax in (a, b):
                ax.tick_params(labelsize=6)
            if r == 0 and k == 0:
                a.legend(fontsize=5.5, frameon=False)
    fig.suptitle("E5: cell-level ring (κ ~ Beta(3,2) for E and I outputs, 1D map). Influence vs "
                 "distance, tuning similarity and functional coupling; rate injection, E targets",
                 fontsize=9)
    fig.savefig(OUT, dpi=160, bbox_inches="tight")
    with open(OUT.with_suffix(".csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    for x in rows:
        print({k: (round(v, 4) if isinstance(v, float) else v) for k, v in x.items()})


if __name__ == "__main__":
    main()
