"""E7b: fast scan for 'clustered suppresses, dispersed facilitates' over (a, b, c, sigma_I/sigma_E).

Mean-field 1D ring, closed form in k (L = 40 sigma_E, N = 800). E->E influence
  psi~(k) = (1 + b gI) / det - 1,  det = (1 - a gE)(1 + b gI) + c gE gI,
  gE = exp(-2 pi^2 k^2), gI = exp(-2 pi^2 k^2 s^2); a = rhoE wEE, b = rhoI wII, c = rhoE rhoI wEI wIE
(identical to src/sheet2d.py; checked in main()). Ensemble readouts are linear in psi, so each
readout is a dot product psi . W with W precomputed from the target layouts:
  clustered: 8 co-located targets; dispersed: 8 targets uniform in an 8 sigma_E window (200 draws)
  readout(R): mean over non-target sites within R of the nearest target (R = 0.6, 2.4, 4).
Low state (a, b, c); the high state follows from the Fig. 4i gains: a, b, c scaled by
rhoE_h/rhoE_l = 1.870, rhoI_h/rhoI_l = 5.875, product for c. Stability at all k in both states.

Usage: python src/e7_fast_scan.py -> outputs/e7_fast_scan.npz (prints regime summary)
"""
from pathlib import Path
import sys

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from sheet2d import Sheet  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
N, L, NT, NDRAW = 800, 40.0, 8, 200
RS = (0.6, 2.4, 4.0)
RHO_L, RHO_H = (0.23, 0.32), (0.43, 1.88)
SR = (1.25, 1.5, 2.0, 2.5)
A = np.round(np.geomspace(0.03, 3.0, 56), 4)
B = np.round(np.geomspace(0.1, 3.0, 10), 4)
SQC = np.round(np.geomspace(0.03, 8.0, 64), 4)


def layouts():
    rng = np.random.default_rng(0)
    dx = L / N
    x = np.fft.fftfreq(N, d=1.0 / L)
    lay = [np.zeros(NT, int)] + [np.round(rng.uniform(-4, 4, NT) / dx).astype(int) % N
                                 for _ in range(NDRAW)]
    Wm = np.zeros((N, 2, len(RS)))
    for k, p in enumerate(lay):
        tpos = x[np.unique(p)]
        d = np.abs(x[:, None] - tpos[None, :]); d = np.minimum(d, L - d).min(1)
        nt = d > 1e-9
        for j, R in enumerate(RS):
            mask = nt & (d < R)
            cnt = mask.sum()
            # readout = sum_s psi(s) * sum_i mask(p_i + s) / cnt
            w = np.zeros(N)
            for i in p:
                w += np.roll(mask.astype(float), -int(i))
            w /= cnt
            if k == 0:
                Wm[:, 0, j] = w
            else:
                Wm[:, 1, j] += w / NDRAW
    return Wm


def psi_site(a, b, c, s, k):
    gE = np.exp(-2 * np.pi ** 2 * k ** 2)
    gI = np.exp(-2 * np.pi ** 2 * k ** 2 * s ** 2)
    det = (1 - a * gE) * (1 + b * gI) + c * gE * gI
    tr = a * gE - b * gI
    detM = -a * b * gE * gI + c * gE * gI
    disc = tr ** 2 / 4 - detM
    re = tr / 2 + np.sqrt(np.clip(disc, 0, None))
    stable = (re.max(-1) < 1) & (det.min(-1) > 0)
    psi_k = (1 + b * gI) / det - 1
    return psi_k, stable


def main():
    Wm = layouts()
    k = np.fft.rfftfreq(N, d=L / N)
    # check vs Sheet
    a_, b_, c_, s_ = 0.5, 1.0, 1.5, 1.5
    psi_k, st = psi_site(np.array(a_), np.array(b_), np.array(c_), s_, k)
    ref = Sheet(a_, np.sqrt(c_), np.sqrt(c_), b_, s_, dim=1, L=L, n=N).influence("E")["E"] * (L / N)
    mine = np.fft.irfft(psi_k, n=N)
    assert np.allclose(mine, ref, atol=2e-4), np.abs(mine - ref).max()
    g_e = RHO_H[0] / RHO_L[0]; g_i = RHO_H[1] / RHO_L[1]
    out = np.full((len(SR), len(A), len(B), len(SQC), 2, 2, len(RS)), np.nan)   # [..., state, clus/disp, R]
    for si, s in enumerate(SR):
        for ai, a in enumerate(A):
            aa, bb, cc = np.meshgrid([a], B, SQC ** 2, indexing="ij")
            aa, bb, cc = aa.ravel(), bb.ravel(), cc.ravel()
            res = []
            ok = np.ones(aa.size, bool)
            for scale in ((1.0, 1.0), (g_e, g_i)):
                a2, b2, c2 = aa * scale[0], bb * scale[1], cc * scale[0] * scale[1]
                pk, st = psi_site(a2[:, None], b2[:, None], c2[:, None], s, k[None, :])
                ps = np.fft.irfft(pk, n=N, axis=-1)
                res.append(np.einsum("ps,sdr->pdr", ps, Wm))
                ok &= st
            r = np.stack(res, 1)                                  # (pts, state, d, R)
            r[~ok] = np.nan
            out[si, ai] = r.reshape(len(B), len(SQC), 2, 2, len(RS))
        print("sigma ratio", s, "done", flush=True)
    np.savez(ROOT / "outputs" / "e7_fast_scan.npz", out=out, A=A, B=B, SQC=SQC, SR=SR)
    for ri, R in enumerate(RS):
        cl, di = out[..., 0, 0, ri], out[..., 0, 1, ri]
        ch, dh = out[..., 1, 0, ri], out[..., 1, 1, ri]
        reg = (cl < 0) & (di > 0)
        reg2 = reg & (ch < 0) & (dh < 0)
        reg3 = reg & (ch < 0)
        print(f"R {R}: low-gain regime {int(np.nansum(reg))}; + clustered suppresses at high gain "
              f"{int(np.nansum(reg3))}; + dispersed also suppresses at high gain {int(np.nansum(reg2))}")


if __name__ == "__main__":
    main()
