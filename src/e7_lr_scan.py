"""E7d: does iso-orientation long-range E->E / E->I coupling make 'clustered suppresses, dispersed
facilitates' possible? Mean-field ring (readouts pooled over orientation depend only on the
orientation-averaged kernels, so the iso long-range term is an extra wide Gaussian on W_EE and W_IE).

Closed form (k): aE = a gE + alr gLR, c2E = c2 gE + c2lr gLR, det = (1 - aE)(1 + b gI) + c1 c2E gI^... :
    psi~ = (1 + b gI)/det - 1,   det = (1 - aE)(1 + b gI) + c1 gI c2E
with a = rhoE wEE, alr = rhoE wEE_lr, b = rhoI wII, c1 = rhoE wEI, c2 = rhoI wIE, c2lr = rhoI wIE_lr.
Low state: Fig. 4i low gains (0.23, 0.32); high state: (0.43, 1.88) (weights fixed, gains change).
wII = 2.5, wEI = wIE = wX, sigma_I/sigma_E = 1.5. Readouts as in e7_fast_scan.py (clustered 8 co-located
vs 8 random in an 8 sigma_E window; non-target E within R of the nearest target, R = 2.4 and 4).

Usage: python src/e7_lr_scan.py -> outputs/e7_lr_scan.npz, prints the regime summary
"""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from e7_fast_scan import layouts, N, L, RS  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
RHO = {"low": (0.23, 0.32), "high": (0.43, 1.88)}
WEE = np.round(np.arange(0.1, 4.01, 0.1), 2)
WX = np.round(np.arange(0.25, 10.01, 0.25), 2)
WLR = (0.0, 0.25, 0.5, 1.0, 2.0)
RATIO = (0.0, 0.5, 1.0, 2.0, 4.0)
SLR = (3.0, 4.0, 6.0)
SI, WII = 1.5, 2.5


def psi_field(wee, wx, wlr, rlr, slr, rho, k):
    gE = np.exp(-2 * np.pi ** 2 * k ** 2)
    gI = np.exp(-2 * np.pi ** 2 * k ** 2 * SI ** 2)
    gL = np.exp(-2 * np.pi ** 2 * k ** 2 * slr ** 2)
    a, alr = rho[0] * wee, rho[0] * wlr
    b, c1 = rho[1] * WII, rho[0] * wx
    c2, c2lr = rho[1] * wx, rho[1] * wlr * rlr
    aE = a * gE + alr * gL
    c2E = c2 * gE + c2lr * gL
    det = (1 - aE) * (1 + b * gI) + c1 * gI * c2E
    tr = aE - b * gI
    detM = -aE * b * gI + c1 * gI * c2E
    re = tr / 2 + np.sqrt(np.clip(tr ** 2 / 4 - detM, 0, None))
    stable = (re.max(-1) < 1) & (det.min(-1) > 0)
    return (1 + b * gI) / det - 1, stable


def main():
    Wm = layouts()
    k = np.fft.rfftfreq(N, d=L / N)
    hits = []
    tot = 0
    best = {}
    for slr in SLR:
        for wlr in WLR:
            for rlr in (RATIO if wlr > 0 else (0.0,)):
                ww, xx = np.meshgrid(WEE, WX, indexing="ij")
                ww, xx = ww.ravel(), xx.ravel()
                res, ok = {}, np.ones(ww.size, bool)
                for g, rho in RHO.items():
                    pk, st = psi_field(ww[:, None], xx[:, None], wlr, rlr, slr, rho, k[None, :])
                    ps = np.fft.irfft(pk, n=N, axis=-1)
                    res[g] = np.einsum("ps,sdr->pdr", ps, Wm)
                    ok &= st
                tot += int(ok.sum())
                for ri, R in enumerate(RS[1:], 1):
                    cl, di = res["low"][:, 0, ri], res["low"][:, 1, ri]
                    ch, dh = res["high"][:, 0, ri], res["high"][:, 1, ri]
                    reg = ok & (cl < 0) & (di > 0)
                    reg2 = reg & (ch < 0) & (dh < 0)
                    for p in np.where(reg)[0]:
                        hits.append((R, slr, wlr, rlr, ww[p], xx[p], cl[p], di[p], ch[p], dh[p],
                                     res["low"][p, 0, 1], res["low"][p, 1, 1]))
    hits = np.array(hits)
    np.save(ROOT / "outputs" / "e7_lr_hits.npy", hits)
    print("stable points scanned:", tot, " hits:", len(hits))
    for R in (2.4, 4.0):
        h = hits[hits[:, 0] == R] if len(hits) else hits
        print(f"R {R}: {len(h)} low-gain regime points; with high-gain both suppressing: "
              f"{int(((h[:, 8] < 0) & (h[:, 9] < 0)).sum()) if len(h) else 0}")
        if len(h):
            rel = h[:, 7] / np.abs(h[:, 6])
            for i in np.argsort(-rel)[:12]:
                r = h[i]
                print("   slr %.0f wEE_lr %.2f ratio %.1f | wEE %.1f wX %.2f | low clus %+.5f disp %+.5f | "
                      "high clus %+.5f disp %+.5f | (R2.4 low) %+.5f %+.5f" % tuple(r[1:]))


if __name__ == "__main__":
    main()
