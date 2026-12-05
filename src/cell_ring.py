"""Cell-level version of the published ring (E5): individual E and I cells at each position.

Mean-field = the published ring (src/sheet2d.py dim=1, src/feature_ring.py). Additions:
- npos positions on a ring of length L (sigma_E units), nE E cells and nI I cells per position.
- Each cell has a preferred orientation theta (1D map theta = pi x / Lam plus Gaussian jitter,
  or uniform random = salt-and-pepper) and an output tuning kappa in [0, 1] drawn from
  Beta(3, 2) (median 0.61), same distribution for E and I (Ben, 2026-12-05).
- Expected weight from cell j (pop L) onto cell i (pop K), w_EI = I -> E:
      Wbar_ij = w_KL * g_{sigma_L}(x_i - x_j) * dx / n_L * (1 + kappa_j cos 2(theta_i - theta_j))
  (S4c form; presynaptic kappa = tuned outputs). With kappa = 0 the population average is
  exactly the sampled ring kernel, so cell-averaged influence equals the ring's.
- Optional sparse connectivity: connection with probability q_ij = min(1, c * Wbar_ij / max Wbar_KL),
  weight Wbar_ij / q_ij (unbiased). c = None keeps the expected (dense) weights.
- M = G W; influence (column j = cell j stimulated):
      rate injection     R = (1 - M)^-1 M          (SI Eqs. 39, 67, 76)
      input inside gain  R = (1 - M)^-1 M G        (SI Eq. 34): column j scaled by rho_j
  Units: response of each cell to unit rate input at cell j (per-cell numbers, not densities).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np


@dataclass
class CellRing:
    wEE: float
    wEI: float
    wIE: float
    wII: float
    sigma_ratio: float = 1.5
    rhoE: float = 1.0
    rhoI: float = 1.0
    L: float = 12.0
    npos: int = 120
    nE: int = 8
    nI: int = 2
    theta_mode: str = "map"            # 'map' or 'random'
    map_period: float = 3.5            # sigma_E (~0.875 mm at 250 um)
    jitter_deg: float = 20.0
    kappa_ab: tuple | None = (3.0, 2.0)  # Beta(a, b); None -> kappa = 0 (untuned)
    sparse_c: float | None = None
    n_assem: int = 0                   # specific E->E assemblies (random members, any x, theta)
    assem_size: int = 10
    w_assem: float = 0.0               # extra E->E input per member from its assembly (rate units)
    seed: int = 0
    _c: dict = field(default_factory=dict, repr=False, compare=False)

    def __post_init__(self):
        rng = np.random.default_rng(self.seed)
        dx = self.L / self.npos
        pos = np.arange(self.npos) * dx
        self.xE, self.xI = np.repeat(pos, self.nE), np.repeat(pos, self.nI)
        self.x = np.r_[self.xE, self.xI]
        self.NE, self.NI = self.xE.size, self.xI.size
        self.is_E = np.r_[np.ones(self.NE, bool), np.zeros(self.NI, bool)]
        if self.theta_mode == "map":
            th = np.pi * self.x / self.map_period + np.radians(self.jitter_deg) * rng.standard_normal(self.x.size)
        elif self.theta_mode == "random":
            th = rng.uniform(0, np.pi, self.x.size)
        else:
            raise ValueError(self.theta_mode)
        self.theta = np.mod(th, np.pi)
        self.kappa = (rng.beta(*self.kappa_ab, self.x.size) if self.kappa_ab is not None
                      else np.zeros(self.x.size))
        self.rng = rng
        self.dx = dx
        self.assem = np.full(self.x.size, -1)          # assembly label per cell (-1 none)
        if self.n_assem:
            members = rng.choice(self.NE, (self.n_assem, self.assem_size), replace=False)
            for a, m in enumerate(members):
                self.assem[m] = a

    # ---- connectivity ---------------------------------------------------------
    def W(self) -> np.ndarray:
        if "W" in self._c:
            return self._c["W"]
        d = np.abs(self.x[:, None] - self.x[None, :])
        d = np.minimum(d, self.L - d)
        sig = np.where(self.is_E, 1.0, self.sigma_ratio)[None, :]          # presynaptic width
        g = np.exp(-d ** 2 / (2 * sig ** 2)) / np.sqrt(2 * np.pi * sig ** 2)
        n_pre = np.where(self.is_E, self.nE, self.nI)[None, :]
        tune = 1 + self.kappa[None, :] * np.cos(2 * (self.theta[:, None] - self.theta[None, :]))
        w = np.empty_like(g)
        E, I = self.is_E, ~self.is_E
        w[np.ix_(E, E)], w[np.ix_(E, I)] = self.wEE, -self.wEI
        w[np.ix_(I, E)], w[np.ix_(I, I)] = self.wIE, -self.wII
        W = w * g * self.dx / n_pre * tune
        if self.sparse_c is not None:
            Wa = np.abs(W)
            q = np.zeros_like(W)
            for post in (E, I):
                for pre in (E, I):
                    blk = np.ix_(post, pre)
                    q[blk] = np.minimum(1.0, self.sparse_c * Wa[blk] / Wa[blk].max())
            conn = self.rng.random(W.shape) < q
            W = np.where(conn, W / np.where(q > 0, q, 1), 0.0)
        if self.n_assem and self.w_assem:
            same = (self.assem[:, None] == self.assem[None, :]) & (self.assem[:, None] >= 0)
            W = W + same * self.w_assem / (self.assem_size - 1)
        np.fill_diagonal(W, 0.0)                                           # no autapses
        self._c["W"] = W
        return W

    @property
    def gains(self) -> np.ndarray:
        return np.where(self.is_E, self.rhoE, self.rhoI)

    def M(self) -> np.ndarray:
        return self.gains[:, None] * self.W()

    def max_eig(self) -> float:
        return float(np.linalg.eigvals(self.M()).real.max())

    def influence(self, convention: str = "rate") -> np.ndarray:
        """R[i, j]: response of cell i to unit input at cell j (recurrent part)."""
        key = ("R", convention)
        if key not in self._c:
            M = self.M()
            R = np.linalg.solve(np.eye(M.shape[0]) - M, M)
            if convention == "gain":
                R = R * self.gains[None, :]
            elif convention != "rate":
                raise ValueError(convention)
            self._c[key] = R
        return self._c[key]

    def noise_cov(self, sig_private: float = 1.0, sig_shared: float = 0.0) -> np.ndarray:
        """Zero-frequency rate covariance for input noise xi entering inside the gain:
        dr = (1 - M)^-1 G xi, cov(xi) = sig_private^2 I + sig_shared^2 [same assembly].
        Shared input is given to assembly members (labels from n_assem)."""
        S = sig_private ** 2 * np.eye(self.x.size)
        if sig_shared and self.n_assem:
            same = (self.assem[:, None] == self.assem[None, :]) & (self.assem[:, None] >= 0)
            S = S + sig_shared ** 2 * same
        A = np.linalg.solve(np.eye(self.x.size) - self.M(), np.diag(self.gains))
        return A @ S @ A.T

    @staticmethod
    def corr(C: np.ndarray) -> np.ndarray:
        d = np.sqrt(np.diag(C))
        return C / d[:, None] / d[None, :]

    # ---- helpers ------------------------------------------------------------------
    def dist(self, i, j):
        d = np.abs(self.x[i] - self.x[j])
        return np.minimum(d, self.L - d)

    def dtheta(self, i, j):
        d = np.abs(self.theta[i] - self.theta[j]) % np.pi
        return np.minimum(d, np.pi - d)


SETS = {
    "LELI (Fig. 4b)": dict(wEE=2.49, wEI=2.39, wIE=2.39, wII=2.5),
    "CD (Fig. 4c)": dict(wEE=1.1, wEI=2.89, wIE=2.89, wII=2.5),
    "ISN+CD (S4)": dict(wEE=2.0, wEI=6.5, wIE=6.5, wII=2.5),
}
