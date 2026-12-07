"""E7c: can a clustered E ensemble suppress while a dispersed one facilitates? Nonlinear route.

Linear model (e7_fast_scan.py): no regime at R = 2.4 sigma_E (mean-field superposition). Idea tested
here: weights that are net facilitating at the low-gain state (a(1+b) > c) but suppressive at the
high-gain state, f(u) = [u]^2 with baseline at the low-gain pair (0.23, 0.32); a clustered drive
raises local rates (gain rho = 2 sqrt(r)) and moves the neighbourhood towards the CD state, a
dispersed drive does not.
Cell-level ring (src/cell_ring.py, untuned kappa = 0, 100 positions x (8 E + 2 I), L = 10 sigma_E).
Clustered: 8 E cells at one position; dispersed: 8 E cells at random positions in an 8 sigma_E window
(6 draws). Drive per target A x baseline rate (rate) or A x baseline input (gain convention).
Readout: mean change of non-target E within 2.4 sigma_E of the nearest target.
Weights: wII = 2.5, wEI = wIE = wX; wEE, wX scanned.

Usage: python src/e7_nonlinear_cluster_vs_dispersed.py -> outputs/e7_nl.csv, figures/e7_nonlinear_cluster_vs_dispersed.png
"""
from pathlib import Path
import csv
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cell_ring import CellRing  # noqa: E402
from e6_nonlinear_check import solve  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RHO_L, RHO_H = (0.23, 0.32), (0.43, 1.88)
WEE = (0.5, 1.0, 1.5, 2.0, 2.5, 3.0)
WX = (1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 6.0)
AMPS = (4.0, 16.0)
NDRAW = 6


def lin_class(wee, wx, rho):
    a, b, c = rho[0] * wee, rho[1] * 2.5, rho[0] * rho[1] * wx * wx
    return a * (1 + b) - c            # > 0: net facilitating (non-CD), < 0: CD


def layouts(c, rng):
    E = np.where(c.is_E)[0]
    pos = c.x[E]
    clus = E[(pos == pos[0])][:8]
    disp = []
    for _ in range(NDRAW):
        x0 = rng.choice(c.x[E])
        cand = E[((c.x[E] - x0) % c.L) < 8.0]
        disp.append(rng.choice(cand, 8, replace=False))
    return clus, disp


def readout(c, dr, T):
    d = np.abs(c.x[:, None] - c.x[T][None, :]); d = np.minimum(d, c.L - d).min(1)
    m = c.is_E & (d < 2.4) & ~np.isin(np.arange(c.x.size), T)
    return dr[m].mean()


def main():
    rng = np.random.default_rng(0)
    rows = []
    for wee in WEE:
        for wx in WX:
            c = CellRing(wEE=wee, wEI=wx, wIE=wx, wII=2.5, rhoE=RHO_L[0], rhoI=RHO_L[1],
                         L=10.0, npos=100, nE=8, nI=2, kappa_ab=None)
            if c.max_eig() >= 1:
                continue
            ch = CellRing(wEE=wee, wEI=wx, wIE=wx, wII=2.5, rhoE=RHO_H[0], rhoI=RHO_H[1],
                          L=10.0, npos=100, nE=8, nI=2, kappa_ab=None)
            if ch.max_eig() >= 1:
                continue
            rho = np.where(c.is_E, RHO_L[0], RHO_L[1])
            r0 = rho ** 2 / 4
            b = rho / 2 - c.W() @ r0
            clus, disp = layouts(c, rng)
            for conv in ("rate", "gain"):
                for A in AMPS:
                    def h(T):
                        v = np.zeros(c.x.size)
                        v[T] = A * r0[T] / (1.0 if conv == "rate" else RHO_L[0])
                        return v
                    d = solve(c, b, h(clus), conv, r0)
                    vc = readout(c, d - r0, clus) if d is not None else np.nan
                    vd = []
                    for T in disp:
                        d = solve(c, b, h(T), conv, r0)
                        if d is not None:
                            vd.append(readout(c, d - r0, T))
                    rows.append(dict(wEE=wee, wX=wx, lin_low=lin_class(wee, wx, RHO_L),
                                     lin_high=lin_class(wee, wx, RHO_H), conv=conv, A=A,
                                     clustered=vc, dispersed=np.mean(vd) if vd else np.nan,
                                     n_disp=len(vd)))
            print(wee, wx, flush=True)
    (ROOT / "outputs").mkdir(exist_ok=True)
    with open(ROOT / "outputs" / "e7_nl.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    hit = [r for r in rows if r["clustered"] < 0 < r["dispersed"]]
    print("regime rows (clustered suppresses, dispersed facilitates):", len(hit), "of", len(rows))
    for r in sorted(hit, key=lambda r: -(r["dispersed"] - r["clustered"]))[:15]:
        print({k: (round(v, 5) if isinstance(v, float) else v) for k, v in r.items()})


if __name__ == "__main__":
    main()
