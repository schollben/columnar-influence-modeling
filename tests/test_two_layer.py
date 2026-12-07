"""Checks for src/cell_sheet.py and src/two_layer.py (two-layer plan, T0)."""
import sys
from pathlib import Path

import numpy as np
import scipy.linalg as sl

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cell_sheet import CellSheet, Grid, SETS, gauss2  # noqa: E402
from sheet2d import Sheet  # noqa: E402
from two_layer import TwoLayer, build  # noqa: E402


def small(**kw):
    return build(n=8, L=8.0, nE=3, nI=2, nE4=2, nI4=1, **kw)


def test_untuned_cell_average_equals_sheet2d():
    grid = Grid(L=8.0, n=12)
    for p in SETS.values():
        for rho in ((0.23, 0.32), (0.43, 1.88)):
            c = CellSheet(**p, grid=grid, nE=3, nI=2, kappa_ab=None, rhoE=rho[0], rhoI=rho[1])
            W = c.W().copy()
            d = np.where(c.is_E, c.wEE / c.nE, -c.wII / c.nI) * grid.dx ** 2 \
                * np.where(c.is_E, gauss2(0.0, 1.0), gauss2(0.0, c.sigma_ratio))
            W[np.diag_indices_from(W)] = d                       # restore autapses
            M = c.gains[:, None] * W
            h = np.zeros(c.N); h[:c.nE] = 1.0                    # all E cells at site 0
            r = np.linalg.solve(np.eye(c.N) - M, h) - h
            s = Sheet(**p, dim=2, L=8.0, n=12, rhoE=rho[0], rhoI=rho[1]).influence("E")
            e = r[:c.NE].reshape(-1, c.nE).mean(1).reshape(12, 12)
            i = r[c.NE:].reshape(-1, c.nI).mean(1).reshape(12, 12)
            assert np.allclose(e, s["E"] * grid.dx ** 2, atol=1e-10)
            assert np.allclose(i, s["I"] * grid.dx ** 2, atol=1e-10)


def test_influence_independent_of_L4_without_feedback():
    t = small(gains="high", kappaF=0.7)
    cols = np.arange(0, t.l23.NE, 7)
    full = np.linalg.solve(np.eye(t.l23.N + t.l4.N) - t.M_full(), t.M_full())
    for conv in ("rate", "gain"):
        R = t.influence(cols, conv)["L23"]
        ref = full[: t.l23.N][:, cols] * (t.l23.gains[cols] if conv == "gain" else 1.0)
        assert np.allclose(R, ref, atol=1e-10)
        # changing L4 entirely leaves L2/3 influence unchanged
        u = small(gains="high", l4=dict(wEE=1.1, wEI=2.89, wIE=2.89, wII=2.5), wFE=3.0, wFI=0.0)
        assert np.allclose(u.influence(cols, conv)["L23"], R, atol=1e-12)


def test_feedback_changes_influence_and_reaches_L4():
    t0, t1 = small(), small(wB=0.5)
    assert t1.max_eig()["full"] < 1
    a, b = t0.influence([0])["L23"], t1.influence([0])
    assert np.abs(b["L4"]).max() > 1e-4 and np.abs(a - b["L23"]).max() > 1e-6


def test_block_covariance_equals_full_system():
    t = small(gains="low", kappaF=0.5)
    C = t.noise_cov(sig23=0.7, sig4=1.3)
    G = np.r_[t.l23.gains, t.l4.gains]
    S = np.diag(np.r_[np.full(t.l23.N, 0.7 ** 2), np.full(t.l4.N, 1.3 ** 2)])
    AG = np.linalg.solve(np.eye(G.size) - t.M_full(), np.diag(G))
    Cf = AG @ S @ AG.T
    assert np.allclose(C["C"], Cf[: t.l23.N, : t.l23.N], atol=1e-10)
    assert np.allclose(C["C4"], Cf[t.l23.N:, t.l23.N:], atol=1e-10)


def test_covariance_matches_simulation():
    # Euler-Maruyama on a tiny network; covariance of long-window means * T -> zero-frequency C
    t = build(n=2, L=4.0, nE=2, nI=1, nE4=1, nI4=1, gains="low", seed=3)
    N23, N = t.l23.N, t.l23.N + t.l4.N
    M, G = t.M_full(), np.r_[t.l23.gains, t.l4.gains]
    C = t.noise_cov()["C"]
    rng = np.random.default_rng(0)
    dt, T, nwin, nrep = 0.05, 40.0, 25, 64                   # windows x parallel copies
    steps = int(T / dt)
    r = np.zeros((N, nrep)); means = []
    A = np.eye(N) + dt * (M - np.eye(N))
    for w in range(nwin):
        acc = np.zeros((N, nrep))
        for _ in range(steps):
            r = A @ r + np.sqrt(dt) * G[:, None] * rng.standard_normal((N, nrep))
            acc += r
        if w >= 1:                                            # drop burn-in window
            means.append(acc[:N23] / steps)
    X = np.concatenate(means, axis=1)
    Cs = np.cov(X) * T
    assert np.allclose(Cs, C, rtol=0.15, atol=0.05 * np.abs(C).max())


def test_noise_cov_sub_matches_full():
    t = small(gains="high", kappaF=0.3)
    cells = np.array([0, 5, 9, 40, 77])
    for rec in (True, False):
        full, sub = t.noise_cov(0.8, 1.2, rec), t.noise_cov_sub(cells, 0.8, 1.2, rec)
        for k in ("C", "C_shared", "C_private"):
            assert np.allclose(sub[k], full[k][np.ix_(cells, cells)], atol=1e-10)


# ---- T1 ---------------------------------------------------------------------------------
def test_tuning_harmonics_equal_direct_solve():
    t = small(gains="high", kappa4=(3.0, 2.0), sigmaF=0.6)
    tu = t.tuning()
    b, a = t.l4, t.l23
    for s in (0.0, 0.4, 1.3, 2.9):
        h = 1 + b.kappa * np.cos(2 * (b.theta - s))
        u = np.linalg.solve(np.eye(b.N) - b.M(), b.gains * h)
        r = np.linalg.solve(np.eye(a.N) - a.M(), a.gains * (t.F() @ u))
        for (m, z), x in ((tu["L4"], u), (tu["L23"], r)):
            assert np.allclose(m + (z * np.exp(-2j * s)).real, x, atol=1e-10)


def test_untuned_L4_gives_untuned_L23():
    t = small(gains="low", kappa4=None)
    for k in ("L4", "ff", "L23"):
        assert np.abs(t.tuning()[k][1]).max() < 1e-12


def test_home_column_fraction_limits():
    narrow = small(kappa4=(3.0, 2.0), sigmaF=0.05).home_column_fraction()
    broad = build(n=16, L=16.0, nE=1, nI=1, nE4=1, nI4=1, kappa4=(3.0, 2.0), sigmaF=6.0).home_column_fraction()
    assert narrow["same"].min() > 0.999 and narrow["coherence"].min() > 0.999
    assert abs(broad["same"].mean() - 0.25) < 0.1 and broad["coherence"].mean() < 0.2


def test_inherit_theta_follows_input_and_keeps_identity():
    t = small(gains="high", kappa4=(3.0, 2.0), sigmaF=0.4)
    th = t.inherit_theta()
    z = t.tuning()["ff"][1][t.l23.is_E]
    assert np.allclose(np.exp(2j * th[t.l23.is_E]), z / np.abs(z))
    # influence still = one-layer sheet with the same theta (no feedback)
    one = CellSheet(**SETS["CD (Fig. 4c)"], grid=t.l23.grid, rhoE=0.43, rhoI=1.88, nE=3, nI=2, seed=1)
    one.theta = th
    cols = np.arange(0, t.l23.NE, 5)
    assert np.allclose(t.influence(cols)["L23"], one.influence(cols), atol=1e-12)
