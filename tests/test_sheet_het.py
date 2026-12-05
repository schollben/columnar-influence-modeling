"""Checks for src/sheet_het.py: zero heterogeneity reproduces the FFT sheet (sheet2d)."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from sheet2d import Sheet, cd_criteria  # noqa: E402
from sheet_het import HetFields, HetSheet, cd_per_target  # noqa: E402


def test_isotropic_matches_fft():
    n, L = 30, 6.0
    for (wee, wx), rho in (((1.1, 2.89), (1, 1)), ((2.0, 6.5), (0.43, 1.88))):
        h = HetSheet(wee, wx, wx, 2.5, HetFields.isotropic(n), HetFields.isotropic(n),
                     rhoE=rho[0], rhoI=rho[1], L=L, n=n)
        s = Sheet(wee, wx, wx, 2.5, rhoE=rho[0], rhoI=rho[1], L=L, n=n)
        f = s.influence("E", "gain")
        g = h.influence([0], "E", "gain")
        assert np.allclose(g["E"][0], f["E"].ravel(), atol=1e-10)
        assert np.allclose(g["I"][0], f["I"].ravel(), atol=1e-10)
        assert np.isclose(h.max_eig(), s.max_eig(), atol=1e-6)


def test_isotropic_criteria_same_for_every_target():
    n, L = 40, 8.0
    h = HetSheet(0.6, 2.8, 2.8, 2.5, HetFields.isotropic(n), HetFields.isotropic(n), L=L, n=n)
    c = cd_per_target(h, [0, 37, 801])
    ref = cd_criteria(Sheet(0.6, 2.8, 2.8, 2.5, L=L, n=n))
    assert np.allclose(c["local"], ref["local"]) and np.allclose(c["avg"], ref["avg"])
    assert np.allclose(c["rmin"], ref["rmin"]) and np.allclose(c["ld"], ref["ld"])
