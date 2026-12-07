"""Checks for the closed forms in src/e7_fast_scan.py and src/e7_lr_scan.py."""
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from e7_lr_scan import psi_field  # noqa: E402
from feature_ring import FeatureRing  # noqa: E402


def test_closed_form_matches_feature_ring_with_long_range():
    L, N, nth = 40.0, 800, 4
    w = dict(wEE=0.3, wEI=3.0, wIE=3.0, wII=2.5)
    lr = dict(wEE_lr=1.5, wIE_lr=0.75, sigma_lr=4.0, kappa_lr=2.0)
    rho = (0.43, 1.88)
    f = FeatureRing(**w, **lr, L=L, nx=N, ntheta=nth, kappaE=1.0, kappaI=0.5, rhoE=rho[0], rhoI=rho[1])
    ref = f.influence("E")["E"].mean(1) * f.dx            # theta-mean density x dx = per-site mean-field
    k = np.fft.rfftfreq(N, d=L / N)
    pk, st = psi_field(np.array(0.3), np.array(3.0), 1.5, 0.5, 4.0, rho, k)
    mine = np.fft.irfft(pk, n=N)
    assert st and np.allclose(mine, ref, atol=2e-4)
