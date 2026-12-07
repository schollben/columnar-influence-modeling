"""E6 nonlinear check: departure from linear summation on the cell-level ring (f(u) = [u]_+^2).

Same ring as E6 (scenario A, ISN+CD), per-cell background so the uniform state has the chosen gains
(rho = f'(u0) -> u0 = rho/2, r0 = rho^2/4). Targets get rate injection A*r0E (rate) or input
A*r0E/rho_E (gain). beta = <dr_ens, S>/<S, S> over non-targets within 2.4 sigma_E of the nearest
target (S = sum of single-target nonlinear responses); beta < 1 sublinear. 8 ensembles per cell, on a 10 sigma_E ring (1000 cells).

Usage: python src/e6_nonlinear_check.py -> figures/e6_nonlinear_check.png, outputs/e6_nonlinear.csv
"""
from pathlib import Path
import csv
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import e6_ensembles_cell_ring as e6  # noqa: E402
from e6_ensembles_cell_ring import build, draw, GAINS  # noqa: E402

e6.MODEL.update(L=10.0, npos=100)          # 2.5 mm ring, 1000 cells: dense Newton is cheap
NDRAW = 8

ROOT = Path(__file__).resolve().parents[1]
AMPS = (1.0, 4.0, 16.0)
CASES = [(8, 0.0), (8, 4.0), (16, 0.5), (16, 4.0)]   # (n, D)


def solve(c, b, h, conv, r_init):
    """Newton for r = [W r + b + h_in]^2 + h_rate; returns r or None."""
    W = c.W()
    hin = h if conv == "gain" else 0.0
    hr = h if conv == "rate" else 0.0
    r = r_init.copy()
    for _ in range(25):
        u = W @ r + b + hin
        F = r - np.maximum(u, 0) ** 2 - hr
        if np.abs(F).max() < 1e-11:
            return r
        if not np.isfinite(F).all() or np.abs(F).max() > 1e6:
            return None
        J = np.eye(r.size) - (2 * np.maximum(u, 0))[:, None] * W
        try:
            r = r + np.linalg.solve(J, -F)
        except np.linalg.LinAlgError:
            return None
    return None


def main():
    rng = np.random.default_rng(1)
    rows = []
    for g in GAINS:
        c, R, NC = build("A", g)
        rho = np.where(c.is_E, c.rhoE, c.rhoI)
        r0 = rho ** 2 / 4
        b = rho / 2 - c.W() @ r0
        singles = {}
        for conv in ("rate", "gain"):
            for A in AMPS:
                for n, D in CASES:
                    bs, sz = [], []
                    for _ in range(NDRAW):
                        T = draw(c, rng, n, D, "any", "any")
                        if T is None:
                            continue
                        def hvec(idx):
                            h = np.zeros(c.x.size)
                            h[idx] = A * r0[idx] / (1.0 if conv == "rate" else c.rhoE)
                            return h
                        d = solve(c, b, hvec(T), conv, r0)
                        if d is None:
                            rows.append(dict(gains=g, conv=conv, A=A, n=n, D=D, beta=np.nan, size=np.nan)); continue
                        S = np.zeros(c.x.size); ok = True
                        for t in T:
                            key = (g, conv, A, t)
                            if key not in singles:
                                s1 = solve(c, b, hvec([t]), conv, r0)
                                singles[key] = None if s1 is None else s1 - r0
                            if singles[key] is None:
                                ok = False; break
                            S += singles[key]
                        if not ok:
                            continue
                        dd = np.abs(c.x[:, None] - c.x[T][None, :]); dd = np.minimum(dd, c.L - dd).min(1)
                        m = np.ones(c.x.size, bool); m[T] = False; m &= c.is_E & (dd < 2.4)
                        dr = d - r0
                        bs.append((dr[m] * S[m]).sum() / (S[m] ** 2).sum())
                        sz.append(np.sqrt((S[m] ** 2).mean()) / r0[m].mean())
                    rows.append(dict(gains=g, conv=conv, A=A, n=n, D=D,
                                     beta=np.mean(bs) if bs else np.nan,
                                     size=np.mean(sz) if sz else np.nan))
            print(g, conv, "done", flush=True)
    (ROOT / "outputs").mkdir(exist_ok=True)
    with open(ROOT / "outputs" / "e6_nonlinear.csv", "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
    fig, axs = plt.subplots(2, 2, figsize=(11, 7), gridspec_kw=dict(wspace=0.3, hspace=0.4))
    for gi, g in enumerate(GAINS):
        for ci, conv in enumerate(("rate", "gain")):
            a = axs[gi, ci]
            for (n, D), ls in zip(CASES, ("-", "--", "-", "--")):
                xs = [r for r in rows if r["gains"] == g and r["conv"] == conv and r["n"] == n and r["D"] == D]
                a.plot([r["A"] for r in xs], [r["beta"] - 1 for r in xs], ls, marker="o", ms=3,
                       color="#c0392b" if n == 8 else "#2c6fbb", label=f"n {n}, D {D:g}σE")
            a.axhline(0, color="0.6", lw=0.5); a.set_xscale("log")
            a.set_xlabel("drive per target A (× baseline rate)", fontsize=8)
            a.set_ylabel("β − 1 (<0 sublinear)", fontsize=8)
            a.set_title(f"{g} gain, {conv} convention", fontsize=9); a.tick_params(labelsize=7)
    axs[0, 0].legend(fontsize=7, frameon=False)
    fig.suptitle("E6 nonlinear check: non-target E (<2.4σE), f(u) = u², cell-level ring, ISN+CD, scenario A",
                 fontsize=9)
    fig.savefig(ROOT / "figures" / "e6_nonlinear_check.png", dpi=160, bbox_inches="tight")
    for r in rows:
        pass
    import collections
    agg = collections.defaultdict(list)
    for r in rows:
        agg[(r["gains"], r["conv"], r["A"], r["n"], r["D"])].append(r["beta"])
    for k, v in agg.items():
        print(k, round(float(np.nanmean(v)), 4) if np.any(np.isfinite(v)) else "runaway")


if __name__ == "__main__":
    main()
