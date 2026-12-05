"""Checks for src/cell_ring.py."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from cell_ring import CellRing, SETS  # noqa: E402
from sheet2d import Sheet  # noqa: E402


def test_untuned_cell_average_equals_ring():
    # kappa = 0, dense: cell-averaged influence of one E cell equals the ring (no autapse only
    # removes a self term; compare responses to stimulating all nE cells at one position)
    for p in SETS.values():
        for rho in ((1, 1), (0.43, 1.88)):
            c = CellRing(**p, L=10, npos=100, nE=4, nI=2, kappa_ab=None, rhoE=rho[0], rhoI=rho[1])
            W = c.W().copy()
            # restore autapses so the block structure is exactly the ring
            d = np.where(c.is_E, c.wEE / c.nE * c.dx / np.sqrt(2 * np.pi),
                         -c.wII / c.nI * c.dx / np.sqrt(2 * np.pi * c.sigma_ratio ** 2))
            W[np.diag_indices_from(W)] = d
            M = c.gains[:, None] * W
            h = np.zeros(M.shape[0]); h[:c.nE] = 1.0                # unit input to the site-0 E population
            r = np.linalg.solve(np.eye(M.shape[0]) - M, h) - h
            s = Sheet(**p, dim=1, L=10.0, n=100, rhoE=rho[0], rhoI=rho[1]).influence("E")  # densities
            e = r[:c.NE].reshape(100, c.nE).mean(1)
            i = r[c.NE:].reshape(100, c.nI).mean(1)
            assert np.allclose(e, s["E"] * c.dx, atol=1e-10)
            assert np.allclose(i, s["I"] * c.dx, atol=1e-10)


def test_sparse_is_unbiased():
    c = CellRing(**SETS["CD (Fig. 4c)"], sparse_c=0.5, seed=1)
    d = CellRing(**SETS["CD (Fig. 4c)"], seed=1)
    a, b = c.W(), d.W()
    assert abs(a.sum() / b.sum() - 1) < 0.02


def test_conventions():
    c = CellRing(**SETS["CD (Fig. 4c)"], rhoE=0.43, rhoI=1.88, npos=40, L=8)
    a, b = c.influence("rate"), c.influence("gain")
    assert np.allclose(b, a * c.gains[None, :])
