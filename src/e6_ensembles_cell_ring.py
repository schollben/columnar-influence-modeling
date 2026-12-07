"""E6: ensembles on the cell-level ring: size, spatial density, similarity and coupling among
targets, and non-target influence vs distance, similarity and coupling to the ensemble.

Model: CellRing (src/cell_ring.py), 20 sigma_E ring (5 mm), 200 positions x (8 E + 2 I), 1D map
(period 3.5 sigma_E, 20 deg jitter), per-cell kappa ~ Beta(3, 2) for E and I outputs. 10 random
E assemblies of 80 cells (independent of x and theta). Scenarios: A tuning only (assemblies are
labels), B specific E->E within assemblies (w_assem 0.5), C shared input to assemblies
(sigma_shared = sigma_private). Gains low (0.23, 0.32), high (0.43, 1.88). ISN+CD weights.
Linear: R = (1 - M)^-1 M computed once (rate injection; input inside gain = rho_E x, E targets);
an ensemble's response is the sum of its targets' columns.

Ensembles (E targets), 40 random draws per condition:
  n in NS; window D in DS (targets drawn from E cells with x in [x0, x0 + D]; D = 0 is one
  position, co-located); similarity: 'similar' = |theta - theta0| <= 15 deg (theta0 = a random
  candidate's theta) or 'any'; coupling: 'assembly' = members of one assembly or 'any'.
Per non-target cell: distance to nearest target; similarity cos 2(theta_i - mean theta_T);
coupling = mean noise correlation with the targets.

Usage: python src/e6_ensembles_cell_ring.py          -> outputs/e6.npz and figures/e6_*.png
       python src/e6_ensembles_cell_ring.py --plot   (plots from outputs/e6.npz)
"""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cell_ring import CellRing, SETS  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "outputs" / "e6.npz"
GAINS = {"low": (0.23, 0.32), "high": (0.43, 1.88)}
SCEN = {"A": dict(w_assem=0.0, shared=0.0), "B": dict(w_assem=0.5, shared=0.0),
        "C": dict(w_assem=0.0, shared=1.0)}
NS = (1, 2, 4, 8, 16, 32)
DS = (0.0, 0.25, 0.5, 1.0, 2.0, 4.0, 8.0)
SIMS = ("any", "similar")
COUPS = ("any", "assembly")
NDRAW = 40
DBIN = np.arange(0, 6.01, 0.25)                 # distance to nearest target
SBIN = np.linspace(-1, 1, 6)                    # similarity to ensemble
NQ = 6                                          # coupling quantile bins
MODEL = dict(L=20.0, npos=200, nE=8, nI=2, n_assem=10, assem_size=80)


def build(scn, gname):
    rho = GAINS[gname]
    c = CellRing(**SETS["ISN+CD (S4)"], rhoE=rho[0], rhoI=rho[1], w_assem=SCEN[scn]["w_assem"],
                 **MODEL)
    R = c.influence("rate")
    NC = c.corr(c.noise_cov(1.0, SCEN[scn]["shared"]))
    return c, R, NC


def draw(c, rng, n, D, sim, coup):
    """Return target indices or None if the condition cannot be met."""
    E = np.where(c.is_E)[0]
    for _ in range(50):
        x0 = rng.choice(c.x[E])
        dx = (c.x[E] - x0) % c.L
        cand = E[dx <= D + 1e-9]
        if coup == "assembly":
            a = rng.choice(np.unique(c.assem[cand][c.assem[cand] >= 0])) if np.any(c.assem[cand] >= 0) else None
            if a is None:
                continue
            cand = cand[c.assem[cand] == a]
        if sim == "similar":
            th0 = c.theta[rng.choice(cand)]
            dth = np.abs((c.theta[cand] - th0 + np.pi / 2) % np.pi - np.pi / 2)
            cand = cand[dth <= np.radians(15)]
        if cand.size >= n:
            return rng.choice(cand, n, replace=False)
    return None


def describe(c, NC, T):
    """Non-target descriptors: distance to nearest target, similarity, coupling."""
    d = np.abs(c.x[:, None] - c.x[T][None, :])
    d = np.minimum(d, c.L - d).min(1)
    z = np.exp(2j * c.theta[T]).mean()
    th_bar = np.angle(z) / 2
    sim = np.cos(2 * (c.theta - th_bar))
    coup = NC[:, T].mean(1)
    return d, sim, coup


def run():
    rng = np.random.default_rng(0)
    shp = (len(SCEN), len(GAINS), len(NS), len(DS), len(SIMS), len(COUPS))
    out = {k: np.full(shp, np.nan) for k in
           ("E_near", "E_avg", "I_near", "I_avg", "target", "E_near_iso", "E_near_ortho", "frac_ok")}
    # binned accumulators: distance x similarity, distance x coupling-quantile (E non-targets)
    nb, ns = len(DBIN) - 1, len(SBIN) - 1
    acc_ds = np.zeros(shp + (nb, ns)); cnt_ds = np.zeros(shp + (nb, ns))
    acc_dc = np.zeros(shp + (nb, NQ)); cnt_dc = np.zeros(shp + (nb, NQ))
    prof = np.zeros(shp + (2, nb)); cprof = np.zeros(shp + (2, nb))
    qedges = {}
    for si, scn in enumerate(SCEN):
        for gi, g in enumerate(GAINS):
            c, R, NC = build(scn, g)
            E = c.is_E
            offd = NC[np.ix_(E, E)][~np.eye(E.sum(), dtype=bool)]
            qe = np.quantile(offd, np.linspace(0, 1, NQ + 1)); qe[0], qe[-1] = -np.inf, np.inf
            qedges[(scn, g)] = qe
            for ni, n in enumerate(NS):
                for di, D in enumerate(DS):
                    for mi, sim in enumerate(SIMS):
                        for ki, coup in enumerate(COUPS):
                            vals = {k: [] for k in out if k != "frac_ok"}
                            ok = 0
                            for _ in range(NDRAW):
                                T = draw(c, rng, n, D, sim, coup)
                                if T is None:
                                    continue
                                ok += 1
                                r = R[:, T].sum(1)
                                nt = np.ones(c.x.size, bool); nt[T] = False
                                d, s, k = describe(c, NC, T)
                                idx = (si, gi, ni, di, mi, ki)
                                for q, pm in (("E", E), ("I", ~E)):
                                    m = nt & pm
                                    vals[f"{q}_near"].append(r[m & (d < 0.6)].mean())
                                    vals[f"{q}_avg"].append(r[m & (d < 2.4)].mean())
                                m = nt & E & (d < 0.6)
                                vals["E_near_iso"].append(r[m & (s > 0.5)].mean() if np.any(m & (s > 0.5)) else np.nan)
                                vals["E_near_ortho"].append(r[m & (s < -0.5)].mean() if np.any(m & (s < -0.5)) else np.nan)
                                vals["target"].append((R[np.ix_(T, T)].sum(1) - np.diag(R)[T]).mean())
                                bd = np.digitize(d, DBIN) - 1
                                bs = np.clip(np.digitize(s, SBIN) - 1, 0, ns - 1)
                                bc = np.clip(np.digitize(k, qe) - 1, 0, NQ - 1)
                                for pi, pm in enumerate((E, ~E)):
                                    m = nt & pm & (bd < nb)
                                    np.add.at(prof[idx][pi], bd[m], r[m])
                                    np.add.at(cprof[idx][pi], bd[m], 1)
                                m = nt & E & (bd < nb)
                                np.add.at(acc_ds[idx], (bd[m], bs[m]), r[m])
                                np.add.at(cnt_ds[idx], (bd[m], bs[m]), 1)
                                np.add.at(acc_dc[idx], (bd[m], bc[m]), r[m])
                                np.add.at(cnt_dc[idx], (bd[m], bc[m]), 1)
                            out["frac_ok"][si, gi, ni, di, mi, ki] = ok / NDRAW
                            for kk, v in vals.items():
                                if v:
                                    out[kk][si, gi, ni, di, mi, ki] = np.nanmean(v)
            print(scn, g, "done", flush=True)
    DATA.parent.mkdir(exist_ok=True)
    np.savez(DATA, **out, acc_ds=acc_ds, cnt_ds=cnt_ds, acc_dc=acc_dc, cnt_dc=cnt_dc, prof=prof,
             cprof=cprof, qedges=np.array([qedges[(s, g)] for s in SCEN for g in GAINS]))


if __name__ == "__main__":
    if "--plot" not in sys.argv:
        run()
    from e6_plots import plot_all  # noqa: E402
    plot_all(DATA)
