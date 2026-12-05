"""Linear E/I rate model on a periodic 2D sheet with heterogeneous Gaussian kernels (S4b).

Each presynaptic site j has its own anisotropic Gaussian onto all postsynaptic sites:
    W_KL[i, j] = w_KL * d_L[j] * N(x_i - x_j; 0, C_L[j]) * dx^2
    C_L[j] = s_L[j]^2 sigma_L^2 * R(phi_L[j]) diag(a_L[j]^2, 1 / a_L[j]^2) R(phi_L[j])^T
with sigma_E = 1, sigma_I = sigma_ratio (presynaptic width, as in sheet2d.py),
s = width factor, a >= 1 = aspect ratio (area preserved, det C = s^4 sigma^4),
phi = long-axis angle, d = density / strength factor. Distances are periodic minimum-image.
With s = a = d = 1 this is exactly the sampled isotropic kernel of sheet2d.Sheet, so the
results equal the FFT solution on the same grid (tests/test_sheet_het.py).

Influence uses a dense LU factorisation of (1 - G W) (7,200 units at 12 sigma_E, dx 0.2:
~0.4 GB, ~1.5 s); each target is one back-substitution. Conventions as in sheet2d.py:
rate injection (1 - M)^-1 M h; input inside the gain multiplies by rho_target.
Stability: rightmost eigenvalues of M = G W by ARPACK (eigs, which='LR'), dense fallback;
valid for tau_E = tau_I.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import scipy.linalg as sl
from scipy.sparse.linalg import ArpackNoConvergence, eigs


@dataclass
class HetFields:
    """Per-site kernel parameters for one presynaptic population (arrays of shape (n, n))."""
    s: np.ndarray
    a: np.ndarray
    phi: np.ndarray
    d: np.ndarray

    @classmethod
    def isotropic(cls, n):
        o = np.ones((n, n))
        return cls(o, o.copy(), np.zeros((n, n)), o.copy())


def smooth_field(n, L, ell, rng):
    """Periodic Gaussian random field, unit variance, Gaussian correlation length ell."""
    k = np.fft.fftfreq(n, d=L / n)
    K2 = k[:, None] ** 2 + k[None, :] ** 2
    z = np.fft.ifft2(np.fft.fft2(rng.standard_normal((n, n))) * np.exp(-np.pi ** 2 * ell ** 2 * K2)).real
    return (z - z.mean()) / z.std()


def random_fields(n, L, eta, ell=1.0, rng=None, aspect=True):
    """Random heterogeneity of strength eta: log s, log d ~ eta * field; a = exp(eta * |field|)
    (s clipped to [0.5, 2], a to [1, 3] to keep kernels well inside the periodic sheet);
    phi uniform-random but spatially smooth (angle of a smooth 2D vector field)."""
    rng = np.random.default_rng(rng)
    f = lambda: smooth_field(n, L, ell, rng)
    s = np.clip(np.exp(eta * f()), 0.5, 2.0)
    d = np.exp(eta * f()); d /= d.mean()
    a = np.clip(np.exp(eta * np.abs(f())), 1.0, 3.0) if aspect else np.ones((n, n))
    phi = np.angle(f() + 1j * f())
    return HetFields(s, a, phi, d)


def orientation_map(n, L, wavelength, rng=None):
    """Synthetic orientation map: complex band-pass Gaussian random field (annulus at 1/wavelength).
    Returns preferred orientation theta in [0, pi) and normalised selectivity |z| (0 at pinwheels)."""
    rng = np.random.default_rng(rng)
    k = np.fft.fftfreq(n, d=L / n)
    kk = np.sqrt(k[:, None] ** 2 + k[None, :] ** 2)
    k0 = 1 / wavelength
    filt = np.exp(-(kk - k0) ** 2 / (2 * (0.15 * k0) ** 2))
    z = np.fft.ifft2(np.fft.fft2(rng.standard_normal((n, n)) + 1j * rng.standard_normal((n, n))) * filt)
    mag = np.abs(z) / np.abs(z).mean()
    return (np.angle(z) / 2) % np.pi, mag


@dataclass
class HetSheet:
    wEE: float
    wEI: float
    wIE: float
    wII: float
    fE: HetFields
    fI: HetFields
    sigma_ratio: float = 1.5
    rhoE: float = 1.0
    rhoI: float = 1.0
    L: float = 12.0
    n: int = 60
    theta: np.ndarray | None = None   # preferred orientation per site (n, n), for tuning
    kappa: dict | None = None         # orientation specificity per pathway, keys 'EE','EI','IE','II'

    @property
    def dx(self):
        return self.L / self.n

    def coords(self):
        x = np.arange(self.n) * self.dx
        X, Y = np.meshgrid(x, x, indexing="ij")
        return X.ravel(), Y.ravel()

    def _delta(self):
        X, Y = self.coords()
        wrap = lambda u: (u + self.L / 2) % self.L - self.L / 2
        return wrap(X[:, None] - X[None, :]), wrap(Y[:, None] - Y[None, :])   # post - pre

    def kernel(self, f: HetFields, sigma: float) -> np.ndarray:
        """Unit-mass sampled kernels, columns = presynaptic sites, times dx^2 and d."""
        dX, dY = self._delta()
        s, a, phi, d = (v.ravel()[None, :] for v in (f.s, f.a, f.phi, f.d))
        c, sn = np.cos(phi), np.sin(phi)
        u = c * dX + sn * dY          # along long axis
        v = -sn * dX + c * dY
        var = (s * sigma) ** 2
        q = u ** 2 / (var * a ** 2) + v ** 2 * a ** 2 / var
        return d * np.exp(-q / 2) / (2 * np.pi * var) * self.dx ** 2

    def tuned(self, K: np.ndarray, kappa) -> np.ndarray:
        """Orientation-similarity weighting (S4c): K[i, j] * (1 + kappa_j cos 2(theta_i - theta_j)),
        each presynaptic column rescaled to keep its original sum (total outgoing weight
        stays w_KL * d_j). kappa: scalar, or one value per presynaptic site (array of n^2 or
        (n, n)). kappa = 0 leaves K unchanged."""
        if self.theta is None or np.all(np.asarray(kappa) == 0):
            return K
        th = self.theta.ravel()
        kap = np.asarray(kappa, float)
        if kap.ndim:
            kap = kap.ravel()[None, :]          # per presynaptic site (column)
        T = K * (1 + kap * np.cos(2 * (th[:, None] - th[None, :])))
        return T * (K.sum(0) / T.sum(0))[None, :]

    def M(self) -> np.ndarray:
        if not hasattr(self, "_M"):
            KE = self.kernel(self.fE, 1.0)
            KI = self.kernel(self.fI, self.sigma_ratio)
            k = {"EE": 0.0, "EI": 0.0, "IE": 0.0, "II": 0.0, **(self.kappa or {})}
            self._M = np.block([[self.rhoE * self.wEE * self.tuned(KE, k["EE"]),
                                 -self.rhoE * self.wEI * self.tuned(KI, k["EI"])],
                                [self.rhoI * self.wIE * self.tuned(KE, k["IE"]),
                                 -self.rhoI * self.wII * self.tuned(KI, k["II"])]])
        return self._M

    def max_eig(self, k=6) -> float:
        """Largest real part of eig(M). ARPACK (which='LR', tol 1e-4) first; dense eigvals
        (about 40 s at 7,200 units) if ARPACK does not converge. Checked against dense on
        a heterogeneous case (agreement to 1e-8)."""
        try:
            vals = eigs(self.M(), k=k, which="LR", return_eigenvectors=False, tol=1e-4,
                        ncv=60, maxiter=1000)
        except ArpackNoConvergence:
            vals = np.linalg.eigvals(self.M())
        return float(vals.real.max())

    def influence(self, targets, pop="E", convention="rate"):
        """Influence fields for unit point inputs at the given site indices (flat, 0..n^2-1).
        Returns dict 'E', 'I' of arrays (len(targets), n^2) as densities (divided by dx^2)."""
        N = self.n ** 2
        if not hasattr(self, "_lu"):
            self._lu = sl.lu_factor(np.eye(2 * N) - self.M())
        off = 0 if pop == "E" else N
        H = np.zeros((2 * N, len(targets)))
        H[off + np.asarray(targets), np.arange(len(targets))] = 1.0
        R = sl.lu_solve(self._lu, H) - H
        if convention == "gain":
            R *= self.rhoE if pop == "E" else self.rhoI
        R /= self.dx ** 2
        return {"E": R[:N].T, "I": R[N:].T}

    def distances_from(self, targets):
        X, Y = self.coords()
        wrap = lambda u: (u + self.L / 2) % self.L - self.L / 2
        t = np.asarray(targets)
        return np.hypot(wrap(X[None, :] - X[t, None]), wrap(Y[None, :] - Y[t, None]))


def cd_per_target(sheet: HetSheet, targets, convention="rate", stable=None):
    """Five CD criteria for each E target (same windows as sheet2d.cd_criteria)."""
    if stable is None:
        stable = sheet.max_eig() < 1
    T = len(targets)
    if not stable:
        z = np.zeros(T, bool)
        return dict(stable=False, local=np.full(T, np.nan), avg=np.full(T, np.nan),
                    rmin=np.full(T, np.nan), ld=np.full(T, np.nan),
                    c_avg=z, c_local=z, c_min_away=z, c_ld=z, all5=z)
    psi = sheet.influence(targets, "E", convention)["E"]
    D = sheet.distances_from(targets)
    mean_in = lambda R: np.where(D < R - 1e-9, psi, 0).sum(1) / (D < R - 1e-9).sum(1)
    ring = np.abs(D - 2.4) <= sheet.dx / 2 + 1e-9
    out = dict(stable=True, local=mean_in(0.6), avg=mean_in(2.4),
               rmin=D[np.arange(T), psi.argmin(1)],
               ld=np.where(ring, psi, 0).sum(1) / ring.sum(1))
    out.update(c_avg=out["avg"] < 0, c_local=out["local"] < 0,
               c_min_away=out["rmin"] > 0.1, c_ld=out["ld"] < 0)
    out["all5"] = out["c_avg"] & out["c_local"] & out["c_min_away"] & out["c_ld"]
    return out
