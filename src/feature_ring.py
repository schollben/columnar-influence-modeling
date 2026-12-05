"""Published E/I ring extended with a feature (orientation) dimension and long-range terms.

Minimal extension of the paper's 1D ring (vendor Model/ring.py; src/sheet2d.py dim=1):
- Units live on a periodic grid (x, theta): nx positions (ring of length L, units of
  sigma_E) times ntheta preferred orientations in [0, pi). ntheta = 1 is the published ring.
- Each pathway KL (post K, pre L; w_EI = I -> E) has kernel
      W_KL(dx, dth) = w_KL * Gauss_{sigma_L}(dx) * vM_{kappa_L}(dth)
  with vM(dth) = exp(kappa cos 2 dth) / I0(kappa) normalised to mean 1 over theta, so the
  integral over x and the theta-average of W_KL is w_KL (paper normalisation). kappa = 0
  gives untuned weights and reproduces the ring exactly for every theta.
- Optional 1D columnar map (ntheta = 1, map_period = Lam): unit at x prefers theta = pi x / Lam,
  so the feature factor becomes vM(pi dx / Lam); the kernel is renormalised to integral w_KL.
- Optional long-range components (Q3: iso-orientation E->E and E->I only):
      W_EE += wEE_lr * Gauss_{sigma_lr}(dx) * vM_{kappa_lr}(dth), same for W_IE.
- Gains rho_E, rho_I; M = G W. Influence = recurrent part of the linear steady state:
      rate injection     psi = (1 - M)^-1 M h       (SI Eqs. 39, 67, 76)
      input inside gain  psi = (1 - M)^-1 M G h     (SI Eq. 34)
- Fields are densities per unit input mass, the site measure being mu = dx / ntheta
  (theta measured as a fraction of [0, pi)). mu * field = per-site number of the published code.

The (x, theta) torus is translation invariant in both coordinates, so everything is a 2x2
problem per Fourier mode (k, m), solved with 2D FFTs.

Nonlinear version (for departures from linear summation): r = f(W r + b + h_in) + h_rate,
f(u) = [u]_+^2 (power-law / SSN transfer). b is chosen so the uniform fixed point has the
requested gains: f'(u0) = rho -> u0 = rho/2, r0 = rho^2/4.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from scipy.special import i0e

POPS = ("E", "I")


def von_mises(dth: np.ndarray, kappa: float) -> np.ndarray:
    """exp(kappa cos 2dth)/I0(kappa); mean 1 over a period pi (continuum)."""
    if kappa == 0:
        return np.ones_like(dth)
    return np.exp(kappa * (np.cos(2 * dth) - 1)) / i0e(kappa)


@dataclass
class FeatureRing:
    wEE: float
    wEI: float
    wIE: float
    wII: float
    sigma_ratio: float = 1.5            # sigma_I / sigma_E
    rhoE: float = 1.0
    rhoI: float = 1.0
    L: float = 20.0                     # ring length, units of sigma_E
    nx: int = 400                       # dx = 0.05 sigma_E (12.5 um at 250 um)
    ntheta: int = 1
    kappaE: float = 0.0                 # tuning of E outputs (W_EE, W_IE)
    kappaI: float = 0.0                 # tuning of I outputs (W_EI, W_II)
    map_period: float | None = None     # 1D columnar map, needs ntheta == 1
    wEE_lr: float = 0.0                 # long-range E -> E
    wIE_lr: float = 0.0                 # long-range E -> I
    sigma_lr: float = 6.0
    kappa_lr: float = 2.0
    _cache: dict = field(default_factory=dict, repr=False, compare=False)

    def __post_init__(self):
        if self.map_period is not None and self.ntheta != 1:
            raise ValueError("map_period needs ntheta == 1")

    # ---- grid -----------------------------------------------------------------
    @property
    def dx(self) -> float:
        return self.L / self.nx

    @property
    def mu(self) -> float:
        """Site measure: dx times theta fraction."""
        return self.dx / self.ntheta

    @property
    def x(self) -> np.ndarray:
        return np.fft.fftfreq(self.nx, d=1.0 / self.L)       # 0, dx, ..., -dx (min image)

    @property
    def theta(self) -> np.ndarray:
        """Orientation offsets, minimum image in (-pi/2, pi/2]."""
        t = np.arange(self.ntheta) * np.pi / self.ntheta
        return np.where(t > np.pi / 2, t - np.pi, t)

    def _kernel(self, sigma: float, kappa: float) -> np.ndarray:
        """Sampled unit-mass kernel on the (x, theta) grid, shape (nx, ntheta)."""
        x = self.x
        g = np.exp(-x ** 2 / (2 * sigma ** 2)) / np.sqrt(2 * np.pi * sigma ** 2)
        if self.map_period is not None:
            g = g * von_mises(np.pi * x / self.map_period, kappa)
            g = g / (g.sum() * self.dx) * (np.exp(-x ** 2 / (2 * sigma ** 2)).sum()
                                           * self.dx / np.sqrt(2 * np.pi * sigma ** 2))
            return g[:, None]
        v = von_mises(self.theta, kappa)
        v = v / v.mean()                                  # exact mean 1 on the grid
        return g[:, None] * v[None, :]

    def _kft(self, sigma: float, kappa: float) -> np.ndarray:
        key = (sigma, kappa)
        if key not in self._cache:
            self._cache[key] = np.fft.fft2(self._kernel(sigma, kappa) * self.mu).real
        return self._cache[key]

    # ---- linear operator --------------------------------------------------------
    def W(self) -> np.ndarray:
        """W(k, m), shape (nx, ntheta, 2, 2); rows post, columns pre; includes measure."""
        gE, gI = self._kft(1.0, self.kappaE), self._kft(self.sigma_ratio, self.kappaI)
        W = np.empty(gE.shape + (2, 2))
        W[..., 0, 0] = self.wEE * gE
        W[..., 0, 1] = -self.wEI * gI
        W[..., 1, 0] = self.wIE * gE
        W[..., 1, 1] = -self.wII * gI
        if self.wEE_lr or self.wIE_lr:
            gL = self._kft(self.sigma_lr, self.kappa_lr)
            W[..., 0, 0] += self.wEE_lr * gL
            W[..., 1, 0] += self.wIE_lr * gL
        return W

    def M(self) -> np.ndarray:
        return self.W() * np.array([self.rhoE, self.rhoI])[:, None]

    def eig_max(self):
        """(max Re eig M over all (k, m), its k index, m index); stable if < 1."""
        M = self.M()
        tr = M[..., 0, 0] + M[..., 1, 1]
        det = M[..., 0, 0] * M[..., 1, 1] - M[..., 0, 1] * M[..., 1, 0]
        re = tr / 2 + np.sqrt(np.clip(tr ** 2 / 4 - det, 0, None))
        i = np.unravel_index(np.argmax(re), re.shape)
        return float(re[i]), int(i[0]), int(i[1])

    def max_eig(self) -> float:
        return self.eig_max()[0]

    def stable(self) -> bool:
        return self.max_eig() < 1

    def response_ft(self, target: str = "E", convention: str = "rate") -> np.ndarray:
        """FT of the influence of a unit-mass input on `target`; (nx, ntheta, 2) onto E, I."""
        t = POPS.index(target)
        A = np.eye(2) - self.M()
        det = A[..., 0, 0] * A[..., 1, 1] - A[..., 0, 1] * A[..., 1, 0]
        col = np.stack([A[..., 1, 1], -A[..., 1, 0]], -1) if t == 0 else \
            np.stack([-A[..., 0, 1], A[..., 0, 0]], -1)
        psi = col / det[..., None]
        psi[..., t] -= 1.0
        if convention == "gain":
            psi = psi * (self.rhoE, self.rhoI)[t]
        elif convention != "rate":
            raise ValueError("convention must be 'rate' or 'gain'")
        return psi

    def influence(self, target: str = "E", convention: str = "rate", pattern=None) -> dict:
        """Influence fields (densities) onto E and I, shape (nx, ntheta).

        pattern: None (one target at (0, 0)) or an (nx, ntheta) array of input masses per
        site (an ensemble). Linear model: the ensemble field is the superposition.
        """
        psi = self.response_ft(target, convention)
        if pattern is not None:
            psi = psi * np.fft.fft2(pattern)[..., None]
        return {p: np.fft.ifft2(psi[..., i]).real / self.mu for i, p in enumerate(POPS)}

    # ---- nonlinear (power-law) version -------------------------------------------
    def operating_point(self):
        """Uniform fixed point with f = [u]^2 and gains rho: returns r0, u0, b (per pop)."""
        rho = np.array([self.rhoE, self.rhoI])
        u0, r0 = rho / 2, rho ** 2 / 4
        W0 = self.W()[0, 0]                     # k = 0, m = 0 (integral of the kernels)
        b = u0 - W0 @ r0
        return r0, u0, b

    def _conv(self, r: np.ndarray) -> np.ndarray:
        """Recurrent input W * r for r of shape (2, nx, ntheta)."""
        if "Wt" not in self._cache:          # (2, 2, nx, ntheta); parameters fixed after use
            self._cache["Wt"] = np.moveaxis(self.W(), (-2, -1), (0, 1)).copy()
        W = self._cache["Wt"]
        R = np.fft.fft2(r, axes=(1, 2))
        U = np.stack([W[i, 0] * R[0] + W[i, 1] * R[1] for i in range(2)])
        return np.fft.ifft2(U, axes=(1, 2)).real

    def steady_state(self, h: np.ndarray, convention: str = "rate", tol: float = 1e-11,
                     max_iter: int = 10):
        """Nonlinear fixed point near the uniform state under opto input h (2, nx, ntheta).

        convention 'rate': r = f(W r + b) + h; 'gain': r = f(W r + b + h).
        Newton iterations; each linear step solved with GMRES using FFT mat-vecs.
        Returns delta r (2, nx, ntheta).
        """
        from scipy.sparse.linalg import LinearOperator, gmres

        r0, _, b = self.operating_point()
        shape = (2, self.nx, self.ntheta)
        bb = b[:, None, None]
        hin = h if convention == "gain" else 0.0
        hr = h if convention == "rate" else 0.0
        r = np.broadcast_to(r0[:, None, None], shape).copy()
        n = r.size
        for _ in range(max_iter):
            u = self._conv(r) + bb + hin
            F = r - np.maximum(u, 0) ** 2 - hr
            err = np.abs(F).max()
            if err < tol:
                return r - r0[:, None, None]
            if not np.isfinite(err) or err > 1e6:
                break
            g = 2 * np.maximum(u, 0)
            J = LinearOperator((n, n), dtype=float, matvec=lambda v: (
                v.reshape(shape) - g * self._conv(v.reshape(shape))).ravel())
            dr, info = gmres(J, -F.ravel(), rtol=1e-12, atol=0, restart=100, maxiter=3)
            r = r + dr.reshape(shape)
        raise RuntimeError("Newton did not converge (no fixed point near the operating point?)")

    def runaway(self, h: np.ndarray, convention: str = "rate", T: float = 100.0,
                dt: float = 0.02) -> bool:
        """Euler dynamics (tau = 1) from the operating point: True if rates blow up (> 1e3 r0)."""
        r0, _, b = self.operating_point()
        bb = b[:, None, None]
        hin = h if convention == "gain" else 0.0
        hr = h if convention == "rate" else 0.0
        r = np.broadcast_to(r0[:, None, None], h.shape).copy()
        for _ in range(int(T / dt)):
            rn = np.maximum(self._conv(r) + bb + hin, 0) ** 2 + hr
            if not np.isfinite(rn).all() or rn.max() > 1e3 * r0.max():
                return True
            if np.abs(rn - r).max() < 1e-10:
                return False
            r += dt * (rn - r)
        return False


# ---- reference parameter sets (decisions.md; src/s4_isn_cd.py) ---------------------
SETS = {
    "LELI (Fig. 4b)": dict(wEE=2.49, wEI=2.39, wIE=2.39, wII=2.5),
    "CD (Fig. 4c)": dict(wEE=1.1, wEI=2.89, wIE=2.89, wII=2.5),
    "ISN+CD (S4)": dict(wEE=2.0, wEI=6.5, wIE=6.5, wII=2.5),
}
