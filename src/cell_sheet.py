"""2D cell-level E/I rate network on a periodic sheet (two-layer plan, T0; 2D version of cell_ring.py).

- n x n sites on an L x L periodic sheet (sigma_E units), nE E cells and nI I cells per site.
- Each cell has a preferred orientation theta (orientation map at its site plus Gaussian jitter,
  or uniform random) and an output tuning kappa ~ Beta(3, 2) on [0, 1] (same for E and I; Ben,
  2026-12-05), or kappa = 0 (kappa_ab=None).
- Expected weight from cell j (pop L) onto cell i (pop K), w_EI = I -> E:
      W_ij = w_KL * g_{sigma_L}(r_ij) * dx^2 / n_L * (1 + kappa_j cos 2(theta_i - theta_j))
  g = unit-mass 2D Gaussian, sigma_E = 1, sigma_I = sigma_ratio (presynaptic width); periodic
  minimum-image distance. Same form as cell_ring.py (E5) and the S4c tuning. No autapses.
  With kappa = 0 and autapses restored, the cell average equals sheet2d.Sheet on the same grid.
- M = G W. Influence (column j = cell j stimulated):
      rate injection     R = (1 - M)^-1 M        (SI Eqs. 39, 67, 76)
      input inside gain  R = (1 - M)^-1 M G      (SI Eq. 34)
  Per-cell numbers (response of each cell to unit input at cell j).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.linalg as sl
from scipy.sparse.linalg import ArpackNoConvergence, eigs

from sheet_het import orientation_map

SETS = {
    "CD (Fig. 4c)": dict(wEE=1.1, wEI=2.89, wIE=2.89, wII=2.5),
    "ISN+CD (S4)": dict(wEE=2.0, wEI=6.5, wIE=6.5, wII=2.5),
}
GAINS = {"low": (0.23, 0.32), "high": (0.43, 1.88)}   # Fig. 4i


def gauss2(d2, sigma):
    return np.exp(-d2 / (2 * sigma ** 2)) / (2 * np.pi * sigma ** 2)


@dataclass
class Grid:
    """Shared site grid and orientation map (so two layers can sit on the same map)."""
    L: float = 12.0
    n: int = 30
    map_period: float = 3.5           # sigma_E (~0.875 mm at 250 um)
    seed: int = 0

    def __post_init__(self):
        self.dx = self.L / self.n
        x = np.arange(self.n) * self.dx
        X, Y = np.meshgrid(x, x, indexing="ij")
        self.X, self.Y = X.ravel(), Y.ravel()
        th, sel = orientation_map(self.n, self.L, self.map_period, rng=self.seed)
        self.theta_site, self.sel_site = th.ravel(), sel.ravel()
        wrap = lambda u: (u + self.L / 2) % self.L - self.L / 2
        self.d2 = wrap(self.X[:, None] - self.X[None, :]) ** 2 + wrap(self.Y[:, None] - self.Y[None, :]) ** 2

    @property
    def nsite(self):
        return self.n * self.n

    def site_dist(self, si, sj):
        return np.sqrt(self.d2[si, sj])


@dataclass
class CellSheet:
    wEE: float
    wEI: float
    wIE: float
    wII: float
    grid: Grid
    sigma_ratio: float = 1.5
    rhoE: float = 1.0
    rhoI: float = 1.0
    nE: int = 8
    nI: int = 2
    theta_mode: str = "map"           # 'map' or 'random'
    jitter_deg: float = 20.0
    kappa_ab: tuple | None = (3.0, 2.0)
    seed: int = 1
    _c: dict = field(default_factory=dict, repr=False, compare=False)

    def __post_init__(self):
        g, rng = self.grid, np.random.default_rng(self.seed)
        self.site = np.r_[np.repeat(np.arange(g.nsite), self.nE), np.repeat(np.arange(g.nsite), self.nI)]
        self.NE, self.NI = g.nsite * self.nE, g.nsite * self.nI
        self.N = self.NE + self.NI
        self.is_E = np.r_[np.ones(self.NE, bool), np.zeros(self.NI, bool)]
        if self.theta_mode == "map":
            th = g.theta_site[self.site] + np.radians(self.jitter_deg) * rng.standard_normal(self.N)
        elif self.theta_mode == "random":
            th = rng.uniform(0, np.pi, self.N)
        else:
            raise ValueError(self.theta_mode)
        self.theta = np.mod(th, np.pi)
        self.kappa = rng.beta(*self.kappa_ab, self.N) if self.kappa_ab is not None else np.zeros(self.N)
        self.rng = rng

    # ---- connectivity -------------------------------------------------------------
    def W(self) -> np.ndarray:
        if "W" in self._c:
            return self._c["W"]
        g, E, I = self.grid, self.is_E, ~self.is_E
        sE, sI = self.site[E], self.site[I]
        W = np.empty((self.N, self.N))
        c2, s2 = np.cos(2 * self.theta), np.sin(2 * self.theta)
        for post, spost in ((E, sE), (I, sI)):
            for pre, spre, sig, npre, w in ((E, sE, 1.0, self.nE, self.wEE if post is E else self.wIE),
                                            (I, sI, self.sigma_ratio, self.nI, -self.wEI if post is E else -self.wII)):
                blk = w * gauss2(g.d2[np.ix_(spost, spre)], sig) * g.dx ** 2 / npre
                tune = 1 + self.kappa[pre][None, :] * (np.outer(c2[post], c2[pre]) + np.outer(s2[post], s2[pre]))
                W[np.ix_(post, pre)] = blk * tune
        np.fill_diagonal(W, 0.0)
        self._c["W"] = W
        return W

    @property
    def gains(self) -> np.ndarray:
        return np.where(self.is_E, self.rhoE, self.rhoI)

    def M(self) -> np.ndarray:
        return self.gains[:, None] * self.W()

    def max_eig(self) -> float:
        """Largest real part of eig(M) (stable if < 1, tau_E = tau_I). ARPACK for large N."""
        if "lam" not in self._c:
            M = self.M()
            if self.N <= 2000:
                lam = np.linalg.eigvals(M).real.max()
            else:
                try:
                    lam = eigs(M, k=4, which="LR", ncv=60, maxiter=20000, tol=1e-5,
                               return_eigenvectors=False).real.max()
                except ArpackNoConvergence:
                    lam = np.linalg.eigvals(M).real.max()
            self._c["lam"] = float(lam)
        return self._c["lam"]

    def lu(self):
        if "lu" not in self._c:
            self._c["lu"] = sl.lu_factor(np.eye(self.N) - self.M())
        return self._c["lu"]

    def influence(self, cols, convention: str = "rate") -> np.ndarray:
        """R[:, cols]: response of every cell to unit input at each cell in cols."""
        cols = np.atleast_1d(cols)
        H = np.zeros((self.N, cols.size)); H[cols, np.arange(cols.size)] = 1.0
        R = sl.lu_solve(self.lu(), H) - H                   # (1-M)^-1 M = (1-M)^-1 - 1
        if convention == "gain":
            R = R * self.gains[cols][None, :]
        elif convention != "rate":
            raise ValueError(convention)
        return R

    # ---- helpers ----------------------------------------------------------------------
    def dist(self, i, j):
        return self.grid.site_dist(self.site[i], self.site[j])

    def dtheta(self, i, j):
        d = np.abs(self.theta[i] - self.theta[j]) % np.pi
        return np.minimum(d, np.pi - d)
