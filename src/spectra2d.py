"""S5: stability at all k and modularity metrics for the 2D isotropic linear E/I sheet.

Continuum version of `sheet2d.Sheet` (infinite plane, exact Gaussian transforms), vectorised
over many parameter points. Same conventions as CLAUDE.md / sheet2d.py: distances in sigma_E,
k in cycles per sigma_E, f(k) = ∫ exp(-i2πk·x) f(x) dx, so g_E(k) = exp(-2π²k²) and
g_I(k) = exp(-2π²(σI/σE)²k²) for unit-mass kernels.

Effective parameters. With M(k) = G W(k):
    M_EE = a g_E,  M_II = -b g_I,  M_EI M_IE = -c g_E g_I,
    a = ρE wEE,  b = ρI wII,  c = ρE ρI wEI wIE.
det(1 - M), the E->E influence (either convention, up to the factor ρE), the five CD
criteria and the static spectrum with E-only noise depend on (a, b, c, σI/σE) only.
ISN (k = 0): a > 1. Paper Eq. 1 (CD at k = 0): a(b + 1) < c.
The I-row/column split of c matters only for the covariance with noise into I; we split it
symmetrically (|M_EI| = sqrt(c) g_I, |M_IE| = sqrt(c) g_E), i.e. ρE wEI = ρI wIE.

Dynamics: T dr/dt = -r + M r + ξ, T = diag(1, τ), τ = τI/τE. J(k) = T^-1 (M(k) - 1).
    static (Turing / k=0 saddle) instability: det(1 - M(k)) <= 0   (τ-independent)
    oscillatory (Hopf / Turing-Hopf) instability: tr J(k) >= 0 with det > 0 (τ-dependent)
Spontaneous activity: ξ white in time and space, ⟨ξ_E ξ_E⟩ = 1, ⟨ξ_I ξ_I⟩ = d_I (per unit
time and area). The equal-time covariance per k solves J C + C J^T + Q = 0, Q = T^-1 D T^-1;
with no recurrence C_EE = 1/2. This includes non-normal (balanced) amplification.

Spatial correlation: noise smoothed by a Gaussian of width σn (imaging blur / input
correlation; needed in 2D because white noise has infinite variance). C(r) is the inverse
Hankel transform of C_EE(k) exp(-4π²σn²k²), split into the flat part (analytic Gaussian)
and the recurrent part (numeric, decays with g_E).
"""
from __future__ import annotations

import numpy as np
from scipy.special import j0, j1

KMAX, NK = 1.6, 1601                 # g_E(1.6) = exp(-50); recurrent parts vanish beyond
K = np.linspace(0.0, KMAX, NK)
WK = np.full(NK, K[1] - K[0]); WK[[0, -1]] /= 2          # trapezoid weights
X_AVG, X_LOCAL, X_LD = 2.4, 0.6, 2.4                    # published windows (sigma_E)


def kernels(ratio, k=K):
    return np.exp(-2 * np.pi ** 2 * k ** 2), np.exp(-2 * np.pi ** 2 * (ratio * k) ** 2)


def _col(x):
    return np.asarray(x, float).reshape(-1, 1)


def det1m(a, b, c, ratio, k=K):
    gE, gI = kernels(ratio, k)
    a, b, c = _col(a), _col(b), _col(c)
    return (1 - a * gE) * (1 + b * gI) + c * gE * gI


def psi_EE(a, b, c, ratio, k=K):
    """E->E influence of an E target, rate injection: (1+b g_I)/det - 1.
    Input inside the gain multiplies this by ρE (signs unchanged)."""
    gE, gI = kernels(ratio, k)
    return (1 + _col(b) * gI) / det1m(a, b, c, ratio, k) - 1


def jacobian(a, b, c, ratio, tau, k=K):
    gE, gI = kernels(ratio, k)
    a, b, c, tau = _col(a), _col(b), _col(c), _col(tau)
    s = np.sqrt(c)
    J11 = a * gE - 1
    J12 = -s * gI * np.ones_like(tau)
    J21 = s * gE / tau
    J22 = (-b * gI - 1) / tau
    return J11, J12, J21, J22


def stability(a, b, c, ratio, tau, k=K):
    """Margins and leading eigenvalue over k (continuum, all k >= 0).

    m_static = min_k det(1 - M(k))       (> 0 needed; τ-independent; = det J · τ)
    m_osc    = min_k -tr J(k)            (> 0 needed; units 1/τE)
    abscissa = max_k Re λ(J(k)); k_lead its k; osc = Im λ != 0 there.
    """
    J11, J12, J21, J22 = jacobian(a, b, c, ratio, tau, k)
    tr = J11 + J22
    dt = J11 * J22 - J12 * J21
    disc = tr ** 2 / 4 - dt
    re = tr / 2 + np.sqrt(np.clip(disc, 0, None))
    i = re.argmax(1)
    rows = np.arange(len(i))
    D = det1m(a, b, c, ratio, k)
    return dict(m_static=D.min(1), k_static=k[D.argmin(1)],
                m_osc=(-tr).min(1), k_osc=k[(-tr).argmin(1)],
                abscissa=re[rows, i], k_lead=k[i], osc=disc[rows, i] < 0,
                stable=(D.min(1) > 0) & ((-tr).min(1) > 0))


def lyapunov(a, b, c, ratio, tau, dI=1.0, k=K):
    """Equal-time covariance per k: returns C_EE, C_II (arrays n_points x n_k).

    2x2 closed form for A X + X A^T + Q = 0 (A Hurwitz):
        X = [det(A) Q + (A - tr A) Q (A - tr A)^T] / (-2 tr(A) det(A)).
    """
    A11, A12, A21, A22 = jacobian(a, b, c, ratio, tau, k)
    tau = _col(tau)
    q11, q22 = 1.0, dI / tau ** 2
    tr = A11 + A22
    dt = A11 * A22 - A12 * A21
    B11, B22 = A11 - tr, A22 - tr                     # = -A22, -A11
    # (B Q B^T) with Q diagonal
    bqb11 = B11 ** 2 * q11 + A12 ** 2 * q22
    bqb22 = A21 ** 2 * q11 + B22 ** 2 * q22
    den = -2 * tr * dt
    return (dt * q11 + bqb11) / den, (dt * q22 + bqb22) / den


def spectrum_static(a, b, c, ratio, dI=1.0, k=K):
    """Zero-frequency response power of E, [(1-M)^-1 D (1-M)^-T]_EE (symmetric split)."""
    gE, gI = kernels(ratio, k)
    b_, c_ = _col(b), _col(c)
    D = det1m(a, b, c, ratio, k)
    inv11 = (1 + b_ * gI) / D
    inv12 = -np.sqrt(c_) * gI / D
    return inv11 ** 2 + dI * inv12 ** 2


def peak(S, k=K):
    """k* (0 if low-pass), peak value, value at k = 0, and value at k_max (flat part)."""
    i = S.argmax(1)
    rows = np.arange(len(i))
    return k[i], S[rows, i], S[:, 0], S[:, -1]


def hankel_matrix(r, k=K):
    """f(r) = ∫ F(k) J0(2πkr) 2πk dk  ->  H @ F."""
    return j0(2 * np.pi * np.outer(r, k)) * (2 * np.pi * k * WK)[None, :]


def disc_mean_matrix(R, k=K):
    """Mean of f over a disc of radius R: ∫ F(k) 2 J1(2πkR)/(2πkR) 2πk dk."""
    x = 2 * np.pi * k * R
    w = np.where(x > 0, 2 * j1(x) / np.where(x > 0, x, 1), 1.0)
    return w * 2 * np.pi * k * WK


def cd_criteria(a, b, c, ratio, r=np.arange(0.0, 8.0, 0.01)):
    """Five CD criteria (S4 definitions) in the continuum, vectorised over points.
    Assumes static stability was checked by the caller (values meaningless otherwise)."""
    P = psi_EE(a, b, c, ratio)
    prof = P @ hankel_matrix(r).T
    ld = P @ hankel_matrix(np.array([X_LD]))[0]
    avg = P @ disc_mean_matrix(X_AVG)
    loc = P @ disc_mean_matrix(X_LOCAL)
    rmin = r[prof.argmin(1)]
    out = dict(avg=avg, local=loc, rmin=rmin, ld=ld,
               net_k0=P[:, 0])
    out["all5"] = (avg < 0) & (loc < 0) & (rmin > 0.1) & (ld < 0)
    return out


def correlation(CEE, r, sigma_n, k=K):
    """Normalised spatial correlation C(r)/C(0) of E, noise smoothed with width sigma_n.

    CEE: (n_points, n_k) covariance spectrum with flat part 1/2 at large k.
    """
    F = np.exp(-4 * np.pi ** 2 * sigma_n ** 2 * k ** 2)
    rec = (CEE - 0.5) * F
    flat = lambda rr: 0.5 * np.exp(-rr ** 2 / (4 * sigma_n ** 2)) / (4 * np.pi * sigma_n ** 2)
    rr = np.r_[0.0, r]
    C = rec @ hankel_matrix(rr).T + flat(rr)[None, :]
    return C[:, 1:] / C[:, :1]
