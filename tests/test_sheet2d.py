"""Checks for src/sheet2d.py. Run: python -m pytest tests/ (from the repo root)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sheet2d import Sheet, cd_criteria  # noqa: E402

EG_MH = dict(wEE=2.49, wEI=2.39, wIE=2.39, wII=2.5)
EG_CD = dict(wEE=1.1, wEI=2.89, wIE=2.89, wII=2.5)


def dense_ring_influence(wEE, wEI, wIE, wII, rhoE=1.0, rhoI=1.0, N=100, sigma=10.0, a=1.5):
    """Re-implementation of the published ring (vendor Model/ring.py), dense inverse."""
    i = np.arange(N)
    d = np.abs(i[:, None] - i[None, :])
    d = np.minimum(d, N - d)
    g = lambda s, w: w / (np.sqrt(2 * np.pi) * s) * np.exp(-d ** 2 / (2 * s ** 2))
    W = np.block([[g(sigma, wEE), -g(a * sigma, wEI)], [g(sigma, wIE), -g(a * sigma, wII)]])
    M = np.diag(np.r_[np.full(N, rhoE), np.full(N, rhoI)]) @ W
    h = np.zeros(2 * N); h[0] = 1
    r = np.linalg.solve(np.eye(2 * N) - M, h) - h       # rate injection, recurrent part
    return r[:N], r[N:], np.max(np.linalg.eigvals(M).real)


def ring(p, **kw):
    return Sheet(**p, dim=1, L=10.0, n=100, **kw)


def test_matches_dense_ring():
    for p in (EG_MH, EG_CD):
        for rho in ((1, 1), (0.23, 0.32), (0.43, 1.88)):
            s = ring(p, rhoE=rho[0], rhoI=rho[1])
            e, i, lam = dense_ring_influence(**p, rhoE=rho[0], rhoI=rho[1])
            f = s.influence("E")
            assert np.allclose(f["E"] * s.dx, e, atol=1e-10)
            assert np.allclose(f["I"] * s.dx, i, atol=1e-10)
            assert np.isclose(s.max_eig(), lam, atol=1e-10)


def test_published_fig4d_examples():
    # Released fig4.ipynb panel d prints AverageEE_Infl[24, 23] = 0.049309768 and
    # [29, 11] = -0.012810725, i.e. grid points (wEE, sqrt(wEI wIE)) = (2.4, 2.5), (1.2, 3.0)
    for (wee, wei), ref in (((2.4, 2.5), 0.049309768), ((1.2, 3.0), -0.012810725)):
        s = Sheet(wee, wei, wei, 2.5, dim=1, L=10.0, n=100)
        assert abs(cd_criteria(s)["avg"] * s.dx - ref) < 1e-7  # release is float32


def test_conventions_differ_by_target_gain():
    s = Sheet(**EG_CD, rhoE=0.43, rhoI=1.88, L=8, n=64)
    for t, rho in (("E", 0.43), ("I", 1.88)):
        a, b = s.influence(t, "rate"), s.influence(t, "gain")
        assert np.allclose(b["E"], rho * a["E"]) and np.allclose(b["I"], rho * a["I"])


def test_2d_dense_small():
    # 2D FFT solution equals a dense inverse on the same periodic grid
    s = Sheet(**EG_CD, rhoE=0.8, rhoI=1.2, L=6.0, n=24)
    X, Y = s.coords()
    P = np.c_[X.ravel(), Y.ravel()]
    D = P[:, None, :] - P[None, :, :]
    D = (D + s.L / 2) % s.L - s.L / 2
    r2 = (D ** 2).sum(-1)
    g = lambda sg, w: w * np.exp(-r2 / (2 * sg ** 2)) / (2 * np.pi * sg ** 2) * s.dx ** 2
    W = np.block([[g(1, s.wEE), -g(1.5, s.wEI)], [g(1, s.wIE), -g(1.5, s.wII)]])
    n2 = P.shape[0]
    M = np.diag(np.r_[np.full(n2, s.rhoE), np.full(n2, s.rhoI)]) @ W
    h = np.zeros(2 * n2); h[0] = 1
    r = np.linalg.solve(np.eye(2 * n2) - M, h) - h
    f = s.influence("E")
    assert np.allclose(f["E"].ravel() * s.dx ** 2, r[:n2], atol=1e-10)
    assert np.allclose(f["I"].ravel() * s.dx ** 2, r[n2:], atol=1e-10)


def test_2d_k0_integral():
    s = Sheet(**EG_CD, L=16, n=160)
    f = s.influence("E")["E"]
    assert np.isclose(f.sum() * s.dx ** 2, s.net_influence_k0(), rtol=1e-6)
