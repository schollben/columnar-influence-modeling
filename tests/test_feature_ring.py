"""Checks for src/feature_ring.py. Run: python -m pytest tests/"""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from feature_ring import FeatureRing, SETS  # noqa: E402
from sheet2d import Sheet  # noqa: E402

CD = SETS["CD (Fig. 4c)"]


def test_untuned_equals_published_ring():
    # ntheta > 1 with kappa = 0: every orientation sees the sheet2d 1D ring (itself = dense ring)
    for p in SETS.values():
        for rho in ((1, 1), (0.43, 1.88)):
            s = Sheet(**p, dim=1, L=10.0, n=100, rhoE=rho[0], rhoI=rho[1])
            f = FeatureRing(**p, L=10.0, nx=100, ntheta=8, rhoE=rho[0], rhoI=rho[1])
            ref = s.influence("E")
            g = f.influence("E")
            for q in "EI":
                avg = g[q].mean(1)                    # theta average = ring field
                assert np.allclose(avg, ref[q], atol=1e-10)
                off = g[q][1:] if q == "E" else g[q]   # away from target: uniform across theta
                assert np.allclose(off, off[:, :1], atol=1e-10)
            assert np.isclose(f.max_eig(), s.max_eig(), atol=1e-12)


def dense(f):
    th = np.arange(f.ntheta) * np.pi / f.ntheta
    x = np.arange(f.nx) * f.dx
    X, T = np.meshgrid(x, th, indexing="ij")
    X, T = X.ravel(), T.ravel()
    dx = (X[:, None] - X[None, :] + f.L / 2) % f.L - f.L / 2
    dt = T[:, None] - T[None, :]
    vm = lambda k: np.exp(k * np.cos(2 * dt)) / np.exp(k * np.cos(2 * th)).mean()
    g = lambda s, k: np.exp(-dx ** 2 / (2 * s ** 2)) / np.sqrt(2 * np.pi * s ** 2) * vm(k) * f.mu
    a = f.sigma_ratio
    EE = f.wEE * g(1, f.kappaE) + f.wEE_lr * g(f.sigma_lr, f.kappa_lr)
    IE = f.wIE * g(1, f.kappaE) + f.wIE_lr * g(f.sigma_lr, f.kappa_lr)
    W = np.block([[EE, -f.wEI * g(a, f.kappaI)], [IE, -f.wII * g(a, f.kappaI)]])
    n = X.size
    return np.diag(np.r_[np.full(n, f.rhoE), np.full(n, f.rhoI)]) @ W


def test_tuned_and_long_range_vs_dense():
    f = FeatureRing(**CD, rhoE=0.8, rhoI=1.3, L=8.0, nx=32, ntheta=6, kappaE=1.0, kappaI=0.5,
                    wEE_lr=0.3, wIE_lr=0.4, sigma_lr=2.0, kappa_lr=2.0)
    M = dense(f)
    n = f.nx * f.ntheta
    h = np.zeros(2 * n); h[0] = 1 / f.mu
    r = np.linalg.solve(np.eye(2 * n) - M, h) - h
    g = f.influence("E")
    assert np.allclose(g["E"].ravel(), r[:n], atol=1e-9)
    assert np.allclose(g["I"].ravel(), r[n:], atol=1e-9)
    assert np.isclose(f.max_eig(), np.linalg.eigvals(M).real.max(), atol=1e-9)


def test_ensemble_is_superposition():
    f = FeatureRing(**CD, L=10, nx=100, ntheta=4, kappaE=1.0)
    P = np.zeros((100, 4)); P[0, 0] = 1; P[17, 2] = 1
    e = f.influence("E", pattern=P)["E"]
    s = f.influence("E")["E"]
    assert np.allclose(e, s + np.roll(np.roll(s, 17, 0), 2, 1), atol=1e-10)


def test_nonlinear_small_input_is_linear_both_conventions():
    f = FeatureRing(**CD, rhoE=0.6, rhoI=1.2, L=10, nx=100, ntheta=4, kappaE=1.0, kappaI=0.3)
    r0, u0, b = f.operating_point()
    d = f._conv(np.broadcast_to(r0[:, None, None], (2, 100, 4)).copy())
    assert np.allclose(2 * (d + b[:, None, None]), np.array([0.6, 1.2])[:, None, None])
    eps = 1e-6
    for conv in ("rate", "gain"):
        h = np.zeros((2, 100, 4)); h[0, 0, 0] = eps
        dr = f.steady_state(h, conv)
        lin = f.influence("E", conv)
        direct = eps * (1 if conv == "rate" else f.rhoE)
        dr[0, 0, 0] -= direct
        assert np.allclose(dr[0] / (eps * f.mu), lin["E"], rtol=1e-3, atol=1e-4)
        assert np.allclose(dr[1] / (eps * f.mu), lin["I"], rtol=1e-3, atol=1e-4)
