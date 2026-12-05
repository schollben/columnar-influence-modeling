"""Linear E/I rate model on a periodic 1D ring or 2D sheet, solved with FFTs.

Conventions (see CLAUDE.md):
- Distances in units of sigma_E. Kernels are Gaussian, width set by the presynaptic
  population (sigma_EE = sigma_IE = sigma_E = 1; sigma_EI = sigma_II = sigma_I),
  normalised so that the integral of W_KL is w_KL. w_EI is I -> E.
- Gains rho_E, rho_I. M = G W, W = [[W_EE, -W_EI], [W_IE, -W_II]].
- Influence = recurrent part of the linear steady state (SI Eq. 12):
    rate injection     psi = (1 - M)^-1 M h          (SI Eqs. 39, 67, 76)
    input inside gain  psi = (1 - M)^-1 M G h        (SI Eq. 34)
  For a single target in population T the two differ by the factor rho_T everywhere.
- tau_E = tau_I = 1, so stability is max_k Re eig M(k) < 1.

Translation invariance makes the system circulant, so each wavevector is an
independent 2x2 problem. Kernels are sampled on the grid (periodic minimum-image
distance) and multiplied by the cell area dx^d, exactly as the published ring code
does with unit spacing; results are therefore identical to a dense matrix inverse
on the same grid.

Influence fields are returned as densities: response per unit input mass, i.e. the
discrete response to input 1 at one site divided by dx^d. Multiply by dx^d to get
the per-site numbers of the published code (dx = 0.1 sigma_E there).
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

POPS = ("E", "I")


@dataclass
class Sheet:
    wEE: float
    wEI: float
    wIE: float
    wII: float
    sigma_ratio: float = 1.5          # sigma_I / sigma_E
    rhoE: float = 1.0
    rhoI: float = 1.0
    dim: int = 2
    L: float = 12.0                   # side length, units of sigma_E
    n: int = 120                      # grid points per side
    _cache: dict = field(default_factory=dict, repr=False, compare=False)

    # ---- grid -----------------------------------------------------------------
    @property
    def dx(self) -> float:
        return self.L / self.n

    def coords(self):
        """Minimum-image coordinates (one array per dimension), target at index 0."""
        x = np.fft.fftfreq(self.n, d=1.0 / self.L)          # 0, dx, ..., -dx
        return np.meshgrid(*([x] * self.dim), indexing="ij")

    def distance(self) -> np.ndarray:
        return np.sqrt(sum(c ** 2 for c in self.coords()))

    def _kernel_ft(self, sigma: float) -> np.ndarray:
        """FFT of the sampled, unit-mass Gaussian kernel (real, even)."""
        key = ("k", sigma)
        if key not in self._cache:
            r2 = self.distance() ** 2
            g = np.exp(-r2 / (2 * sigma ** 2)) / (2 * np.pi * sigma ** 2) ** (self.dim / 2)
            self._cache[key] = np.fft.fftn(g * self.dx ** self.dim).real
        return self._cache[key]

    # ---- linear operator --------------------------------------------------------
    def M(self) -> np.ndarray:
        """M(k) = G W(k), shape grid + (2, 2); rows post, columns pre."""
        gE, gI = self._kernel_ft(1.0), self._kernel_ft(self.sigma_ratio)
        W = np.empty(gE.shape + (2, 2))
        W[..., 0, 0] = self.wEE * gE
        W[..., 0, 1] = -self.wEI * gI
        W[..., 1, 0] = self.wIE * gE
        W[..., 1, 1] = -self.wII * gI
        G = np.array([self.rhoE, self.rhoI])
        return W * G[:, None]

    def max_eig(self) -> float:
        """Largest real part of eig M(k) over all grid wavevectors (stable if < 1)."""
        M = self.M()
        tr = M[..., 0, 0] + M[..., 1, 1]
        det = M[..., 0, 0] * M[..., 1, 1] - M[..., 0, 1] * M[..., 1, 0]
        disc = tr ** 2 / 4 - det
        re = tr / 2 + np.sqrt(np.clip(disc, 0, None))
        return float(re.max())

    def stable(self) -> bool:
        return self.max_eig() < 1

    def response_ft(self, target: str = "E", convention: str = "rate") -> np.ndarray:
        """Fourier transform of the influence of a unit point input on target pop.

        Returns array grid + (2,): [..., 0] onto E, [..., 1] onto I.
        """
        t = POPS.index(target)
        M = self.M()
        A = np.eye(2) - M
        det = A[..., 0, 0] * A[..., 1, 1] - A[..., 0, 1] * A[..., 1, 0]
        # (1 - M)^-1 M e_t = (1 - M)^-1 e_t - e_t
        inv_col = np.stack([A[..., 1, 1], -A[..., 1, 0]], -1) if t == 0 else \
            np.stack([-A[..., 0, 1], A[..., 0, 0]], -1)
        psi = inv_col / det[..., None]
        psi[..., t] -= 1.0
        if convention == "gain":
            psi = psi * (self.rhoE, self.rhoI)[t]
        elif convention != "rate":
            raise ValueError("convention must be 'rate' or 'gain'")
        return psi

    def influence(self, target: str = "E", convention: str = "rate") -> dict:
        """Influence fields (densities) onto E and I; target at grid index 0."""
        psi_k = self.response_ft(target, convention)
        axes = tuple(range(self.dim))
        out = {}
        for i, p in enumerate(POPS):
            out[p] = np.fft.ifftn(psi_k[..., i], axes=axes).real / self.dx ** self.dim
        return out

    def net_influence_k0(self, target: str = "E", onto: str = "E",
                         convention: str = "rate") -> float:
        """Integral over all space of the influence (continuum k = 0, SI Eq. 18)."""
        Mk = np.array([[self.rhoE * self.wEE, -self.rhoE * self.wEI],
                       [self.rhoI * self.wIE, -self.rhoI * self.wII]])
        t, o = POPS.index(target), POPS.index(onto)
        R = np.linalg.solve(np.eye(2) - Mk, Mk)
        val = R[o, t]
        if convention == "gain":
            val *= (self.rhoE, self.rhoI)[t]
        return float(val)


# ---- analysis windows (published: 2.4 sigma_E average, 0.6 sigma_E local) -------
X_AVG, X_LOCAL, X_LD = 2.4, 0.6, 2.4


def cd_criteria(sheet: Sheet, convention: str = "rate") -> dict:
    """Five Cross-Dominant-Suppressive criteria (SI Supp. Fig. 8, SI section 3).

    (a) stable: max_k Re eig M(k) < 1 (all k; SI checks k = 0 only)
    (b) net suppressive: mean E-E influence over sites within X_AVG < 0 (published code);
        the SI's whole-space version (k = 0, Eq. 19) is returned as 'net_k0'
    (c) local suppressive: mean within X_LOCAL < 0
    (d) maximum suppression away from the target: argmin distance > 0.1 sigma_E
    (e) suppressive at long distance: influence at X_LD < 0 (mean over sites within
        dx/2 of that distance)
    Means are over grid sites, i.e. area-weighted discs in 2D and intervals in 1D,
    which is what pooling uniformly spaced cell pairs measures. The target site is
    included (its value is the recurrent part only), as in the published code.
    Signs do not depend on the opto convention (they differ by rho_E > 0).
    """
    d = sheet.distance()
    stable = sheet.stable()
    out = dict(max_eig=sheet.max_eig(), stable=stable)
    if not stable:
        out.update(avg=np.nan, local=np.nan, rmin=np.nan, ld=np.nan, net_k0=np.nan)
    else:
        psi = sheet.influence("E", convention)["E"]
        ring = np.abs(d - X_LD) <= sheet.dx / 2 + 1e-9
        out.update(avg=psi[d < X_AVG - 1e-9].mean(), local=psi[d < X_LOCAL - 1e-9].mean(),
                   rmin=d.flat[np.argmin(psi)], ld=psi[ring].mean(),
                   net_k0=sheet.net_influence_k0("E", "E", convention))
    out["c_avg"] = bool(stable and out["avg"] < 0)
    out["c_local"] = bool(stable and out["local"] < 0)
    out["c_min_away"] = bool(stable and out["rmin"] > 0.1)
    out["c_ld"] = bool(stable and out["ld"] < 0)
    out["c_net_k0"] = bool(stable and out["net_k0"] < 0)
    out["published4"] = out["c_avg"] and out["c_local"] and out["c_min_away"]   # Fig. 4e
    out["all5"] = out["published4"] and out["c_ld"]
    return out


def radial_profile(field_: np.ndarray, sheet: Sheet, rmax: float | None = None):
    """Mean of a field in annuli of width dx (bin centres at 0, dx, 2dx, ...)."""
    d = sheet.distance().ravel()
    b = np.rint(d / sheet.dx).astype(int)
    nb = b.max() + 1
    s = np.bincount(b, weights=field_.ravel(), minlength=nb)
    c = np.bincount(b, minlength=nb)
    r = np.arange(nb) * sheet.dx
    prof = s / np.maximum(c, 1)
    keep = c > 0
    if rmax is not None:
        keep &= r <= rmax
    return r[keep], prof[keep]
