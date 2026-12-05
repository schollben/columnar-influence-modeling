"""Checks for src/spectra2d.py against sheet2d.py (grid) and scipy. Run: python -m pytest tests/"""
import sys
from pathlib import Path

import numpy as np
from scipy.linalg import solve_continuous_lyapunov

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
import spectra2d as sp  # noqa: E402
from sheet2d import Sheet, cd_criteria, radial_profile  # noqa: E402


def test_lyapunov_closed_form():
    rng = np.random.default_rng(0)
    for _ in range(20):
        a, b, c = rng.uniform(0, 2), rng.uniform(0.5, 5), rng.uniform(0, 20)
        tau, dI = rng.uniform(0.5, 2), rng.uniform(0, 2)
        st = sp.stability(a, b, c, 1.5, tau)
        if not st["stable"][0]:
            continue
        k = np.array([0.0, 0.1, 0.3])
        CEE, CII = sp.lyapunov(a, b, c, 1.5, tau, dI, k)
        J11, J12, J21, J22 = (x[0] if np.ndim(x) else x for x in sp.jacobian(a, b, c, 1.5, tau, k))
        for i in range(len(k)):
            A = np.array([[J11[i], J12[i]], [J21[i], J22[i]]])
            Q = np.diag([1.0, dI / tau ** 2])
            X = solve_continuous_lyapunov(A, -Q)
            assert np.allclose([CEE[0, i], CII[0, i]], [X[0, 0], X[1, 1]], rtol=1e-10)


def test_influence_profile_matches_grid():
    """Continuum Hankel profile vs the fine FFT grid of sheet2d (published CD example)."""
    s = Sheet(1.1, 2.89, 2.89, 2.5, 1.5, L=16.0, n=320)
    r, prof = radial_profile(s.influence("E")["E"], s, rmax=4.0)
    cont = sp.psi_EE(1.1, 2.5, 2.89 ** 2, 1.5) @ sp.hankel_matrix(r).T
    assert np.max(np.abs(cont[0] - prof)) < 1e-2 * np.max(np.abs(prof))   # annulus binning of the grid


def test_cd_criteria_match_s4_grid():
    """all-five region on the published scan (rho = 1, wII = 2.5) agrees with S4 to a few
    boundary points (grid sampling vs continuum)."""
    wee = np.round(np.arange(0.1, 2.65, 0.2), 2)
    wx = np.round(np.arange(0.1, 3.15, 0.2), 2)
    A, X = np.meshgrid(wee, wx)
    a, c = A.ravel(), X.ravel() ** 2
    st = sp.stability(a, 2.5, c, 1.5, 1.0)
    cont = sp.cd_criteria(a, np.full_like(a, 2.5), c, 1.5)["all5"] & st["stable"]
    grid = np.array([cd_criteria(Sheet(x, y, y, 2.5, 1.5, L=16.0, n=160))["all5"]
                     for x, y in zip(a, X.ravel())])
    assert (cont != grid).sum() <= 2, (cont != grid).sum()
    assert cont.sum() > 10


def test_static_stability_matches_grid_at_tau1():
    for wee, wx in [(2.49, 2.39), (1.1, 2.89), (2.6, 2.0), (2.0, 3.1)]:
        st = sp.stability(wee, 2.5, wx ** 2, 1.5, 1.0)
        grid = Sheet(wee, wx, wx, 2.5, 1.5, L=16, n=320).max_eig() < 1
        assert bool(st["stable"][0]) == grid


def test_correlation_matches_fft():
    """C(r)/C(0) from the Hankel route vs a direct 2D FFT on a large grid (LELI example)."""
    a, b, c, sn = 2.49, 2.5, 2.39 ** 2, 0.2
    L, n = 40.0, 800
    kx = np.fft.fftfreq(n, d=L / n)
    KX, KY = np.meshgrid(kx, kx, indexing="ij")
    kk = np.sqrt(KX ** 2 + KY ** 2)
    CEE, _ = sp.lyapunov(a, b, c, 1.5, 1.0, 1.0, kk.ravel())
    spec = (CEE[0] * np.exp(-4 * np.pi ** 2 * sn ** 2 * kk.ravel() ** 2)).reshape(n, n)
    C = np.fft.ifft2(spec).real
    C /= C[0, 0]
    r = np.arange(1, 40) * (L / n)
    ref = C[np.arange(1, 40), 0]
    CEE_k, _ = sp.lyapunov(a, b, c, 1.5, 1.0)
    got = sp.correlation(CEE_k, r, sn)[0]
    assert np.max(np.abs(got - ref)) < 5e-3
