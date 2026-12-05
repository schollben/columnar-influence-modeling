"""E3: departure from linear summation of single-target influences (power-law rate model).

Same ring as E2 but L = 20 sigma_E (nx 400, 16 orientations, kappaE 1, kappaI 0.5).
Transfer f(u) = [u]_+^2; background b sets the uniform operating point to the gains rho
(three gain pairs). E targets in a line (n, spacing s, orientation spread 0 or 180 deg).
Drive per target: rate injection adds A*r0E to the target's rate; input inside gain adds
h = A*r0E/rho_E to its input (same direct effect to first order).
Sum of singles S = sum of shifted single-target nonlinear responses (exact by translation
invariance). Departure: projection slope beta = <dr_ens, S> / <S, S> over non-targets within
2.4 sigma_E of the nearest target (E and I separately); beta > 1 supralinear, < 1 sublinear.
Target beta uses the targets' total rate change. Size of the evoked response:
rms(S)/r0 over the same sites. NaN: no fixed point near the operating point (runaway).

Usage: python src/e3_ensemble_nonlinear.py -> figures/e3_ensemble_nonlinear.{png,csv}
"""
from pathlib import Path
import csv
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
from feature_ring import FeatureRing, SETS  # noqa: E402
from e2_ensemble_linear import layout  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures" / "e3_ensemble_nonlinear.png"
GRID = dict(L=20.0, nx=400, ntheta=16, kappaE=1.0, kappaI=0.5)
GAINS = {"ρ (1, 1)": (1.0, 1.0), "low (0.23, 0.32)": (0.23, 0.32),
         "high (0.43, 1.88)": (0.43, 1.88)}
NS, SS, SPREADS, AMPS = (2, 8, 32), (0.1, 0.5, 2.0), (0, 180), (1, 4, 16)


def solve(f, P, A, conv):
    r0 = f.operating_point()[0]
    h = np.zeros((2, f.nx, f.ntheta))
    h[0] = P * A * r0[0] / (1.0 if conv == "rate" else f.rhoE)
    try:
        return f.steady_state(h, conv)
    except RuntimeError:
        return None


def run_one(args):
    name, gname = args
    p, rho = SETS[name], GAINS[gname]
    f = FeatureRing(**p, **GRID, rhoE=rho[0], rhoI=rho[1])
    r0 = f.operating_point()[0]
    rows = []
    for conv in ("rate", "gain"):
        failed = set()
        for A in AMPS:                                    # ascending: a failure stays failed
            P1 = np.zeros((f.nx, f.ntheta)); P1[0, 0] = 1
            d1 = solve(f, P1, A, conv)
            for spread in SPREADS:
                for n in NS:
                    for s in SS:
                        if (n - 1) * s > f.L / 2 - 3:
                            continue
                        row = dict(set=name, gains=gname, conv=conv, A=A, spread=spread, n=n, s=s)
                        ix, ith = layout(f, n, s, spread, 0)
                        P = np.zeros((f.nx, f.ntheta)); P[ix, ith] = 1
                        key = (spread, n, s)
                        d = None if (d1 is None or key in failed) else solve(f, P, A, conv)
                        if d is None:
                            if key not in failed:
                                h = np.zeros((2, f.nx, f.ntheta))
                                h[0] = P * A * r0[0] / (1.0 if conv == "rate" else f.rhoE)
                                row["runaway"] = f.runaway(h, conv)
                            failed.add(key)
                            rows.append(dict(row, ok=False)); continue
                        S = sum(np.roll(np.roll(d1, i, 1), j, 2) for i, j in zip(ix, ith))
                        dd = np.abs(f.x[:, None] - f.x[ix][None, :])
                        dmin = np.minimum(dd, f.L - dd).min(1)
                        win = np.broadcast_to((dmin < 2.4)[:, None], P.shape)
                        for q, pop in enumerate("EI"):
                            m = win & (P == 0) if pop == "E" else win
                            row[f"beta_{pop}"] = (d[q][m] * S[q][m]).sum() / (S[q][m] ** 2).sum()
                            row[f"size_{pop}"] = np.sqrt((S[q][m] ** 2).mean()) / r0[q]
                        row["beta_T"] = d[0][P > 0].mean() / S[0][P > 0].mean()
                        rows.append(dict(row, ok=True))
    print(name, gname, "done", flush=True)
    return rows


def run():
    from multiprocessing import Pool
    jobs = [(n, g) for n in SETS for g in GAINS]
    with Pool(4) as pool:
        return [r for rows in pool.map(run_one, jobs) for r in rows]


def main():
    rows = run()
    keys = ["set", "gains", "conv", "A", "spread", "n", "s", "ok", "runaway", "beta_E",
            "size_E", "beta_I", "size_I", "beta_T"]
    with open(OUT.with_suffix(".csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=keys, restval=""); w.writeheader(); w.writerows(rows)
    ok = [r for r in rows if r["ok"]]
    fig, axs = plt.subplots(2, 4, figsize=(17, 8), gridspec_kw=dict(wspace=0.35, hspace=0.4))
    cols = dict(zip(SETS, ("#7f7f7f", "#2c6fbb", "#c0392b")))
    mk = dict(zip(GAINS, ("o", "v", "^")))
    for r_, conv in enumerate(("rate", "gain")):
        for c_, (pop, lab) in enumerate((("E", "non-target E"), ("I", "I"))):
            a = axs[r_, c_]
            for name in SETS:
                for g in GAINS:
                    xs = [r for r in ok if r["set"] == name and r["gains"] == g and r["conv"] == conv]
                    a.scatter([r[f"size_{pop}"] for r in xs], [r[f"beta_{pop}"] - 1 for r in xs],
                              s=10, color=cols[name], marker=mk[g], alpha=0.7,
                              label=f"{name}, {g}" if (r_, c_) == (0, 0) else None)
            a.axhline(0, color="0.6", lw=0.5); a.set_xscale("log")
            a.set_xlabel(f"evoked response size rms(Σ singles)/r0 ({pop})", fontsize=7)
            a.set_ylabel("β − 1 (>0 supralinear)", fontsize=7)
            a.set_title(f"{lab}, {conv} convention", fontsize=8); a.tick_params(labelsize=6)
        # geometry at fixed drive: beta_E vs n for spacings, ISN+CD and CD, rho 1, A = 16
        for c_, name in ((2, "CD (Fig. 4c)"), (3, "ISN+CD (S4)")):
            a = axs[r_, c_]
            for s, ls in zip(SS, (":", "-", "--")):
                for spread, col in ((0, "k"), (180, "#d95f02")):
                    xs = [r for r in ok if r["set"] == name and r["gains"] == "ρ (1, 1)" and
                          r["conv"] == conv and r["A"] == 16 and r["s"] == s and r["spread"] == spread]
                    a.plot([r["n"] for r in xs], [r["beta_E"] - 1 for r in xs], ls, color=col,
                           marker="o", ms=3, lw=1, label=f"s {s}, spread {spread}°")
            a.axhline(0, color="0.6", lw=0.5); a.set_xscale("log", base=2)
            a.set_xlabel("number of targets n", fontsize=7); a.set_ylabel("β_E − 1", fontsize=7)
            a.set_title(f"{name}, ρ = 1, A = 16 r0, {conv}", fontsize=8); a.tick_params(labelsize=6)
            if r_ == 0:
                a.legend(fontsize=5.5, frameon=False)
    axs[0, 0].legend(fontsize=5, frameon=False)
    nfail = sum(not r["ok"] for r in rows)
    fig.suptitle(f"E3: departure from linear summation, f(u) = u², κE 1, κI 0.5. "
                 f"{nfail} of {len(rows)} configurations had no nearby fixed point (runaway).",
                 fontsize=9)
    fig.savefig(OUT, dpi=170, bbox_inches="tight")


if __name__ == "__main__":
    main()
