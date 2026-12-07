"""Two-layer (L4 -> L2/3) cell-level linear rate network on a 2D sheet (plan: notes/two-layer-plan-2026-12-05.md).

Settled: cell-level (D2), 2D from T0 (D1), recurrent E-I L4 (D3), fixed gains until T5 (D10),
optogenetic input in L2/3 only. No feedback until T8 (D4, Ben 2026-12-07: wB = 0). L4 projects to L2/3 E only (D5, Ben 2026-12-07; wFI = 0).
L4 recurrent weights and gains = the L2/3 set in use (D15, Ben 2026-12-07); L4 untuned at T0.
T1 (D6, D7, Ben 2026-12-07): L4 tuned (theta = map + jitter, kappa ~ Beta(3, 2), thalamic drive tuned with the
same kappa); F purely spatial (kappaF = 0, width sigmaF scanned); L2/3 E cells inherit the preferred
orientation of their L4 input (inherit_theta), which their recurrence then uses.

Both layers are CellSheets on the same Grid (same orientation map). Full linear system, states
(r23, r4), gains G = diag(G23, G4):
    M = [[G23 W23, G23 F],
         [G4 B,    G4 W4]]
F[i, j] (L4 E cell j -> L2/3 cell i) = wF_K * g_{sigmaF}(r_ij) dx^2 / nE4 * (1 + kappaF_j cos 2 dtheta).
B[i, j] (L2/3 E cell j -> L4 cell i): same form, strength wB (0 by default).

Influence (opto into L2/3 cells only), recurrent part, restricted to L2/3:
    rate injection  R = [(1 - M)^-1 M]_{23,23};   input inside gain: columns times rho_target.
With B = 0 the system is block triangular and R equals the one-layer L2/3 influence exactly.

Zero-frequency rate covariance with private white noise entering inside the gains
(sig23 per L2/3 cell, sig4 per L4 cell): C = (1 - M)^-1 G S G (1 - M)^-T. With B = 0:
    C4  = A4 G4 S4 G4 A4^T,  A4 = (1 - G4 W4)^-1
    C23 = A23 G23 (F C4 F^T + S23) G23 A23^T,  A23 = (1 - G23 W23)^-1
so L4 contributes the shared-input term F C4 F^T.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.linalg as sl

from cell_sheet import CellSheet, Grid, gauss2

L4_WEAK = dict(wEE=0.5, wEI=1.0, wIE=1.0, wII=1.0)    # weak non-ISN comparison (D15 option b, not chosen)


@dataclass
class TwoLayer:
    l23: CellSheet
    l4: CellSheet
    wFE: float = 1.0          # L4 E -> L2/3 E
    wFI: float = 0.0          # L4 E -> L2/3 I (D5, Ben: E only, so 0; > 0 = feedforward inhibition)
    sigmaF: float = 1.0       # sigma_E units
    kappaF: float | np.ndarray = 0.0   # FF orientation specificity (D7), per presynaptic L4 cell
    wB: float = 0.0           # feedback L2/3 E -> L4 E and I (D4)
    _c: dict = field(default_factory=dict, repr=False, compare=False)

    def __post_init__(self):
        assert self.l23.grid is self.l4.grid, "layers must share a Grid"

    # ---- connectivity ------------------------------------------------------------------
    def _proj(self, post: CellSheet, pre: CellSheet, w_onto_E: float, w_onto_I: float, kappa) -> np.ndarray:
        """Excitatory projection from pre's E cells onto all cells of post."""
        g = post.grid
        Epre = pre.is_E
        D = np.zeros((post.N, pre.N))
        blk = gauss2(g.d2[np.ix_(post.site, pre.site[Epre])], self.sigmaF) * g.dx ** 2 / pre.nE
        dth = post.theta[:, None] - pre.theta[Epre][None, :]
        blk = blk * (1 + np.broadcast_to(kappa, (pre.NE,))[None, :] * np.cos(2 * dth))
        w = np.where(post.is_E, w_onto_E, w_onto_I)[:, None]
        D[:, Epre] = w * blk
        return D

    def F(self) -> np.ndarray:
        if "F" not in self._c:
            k = self.kappaF if np.ndim(self.kappaF) == 0 else np.asarray(self.kappaF)[self.l4.is_E]
            self._c["F"] = self._proj(self.l23, self.l4, self.wFE, self.wFI, k)
        return self._c["F"]

    def B(self) -> np.ndarray:
        if "B" not in self._c:
            self._c["B"] = self._proj(self.l4, self.l23, self.wB, self.wB, 0.0)
        return self._c["B"]

    def M_full(self) -> np.ndarray:
        a, b = self.l23, self.l4
        return np.block([[a.M(), a.gains[:, None] * self.F()],
                         [b.gains[:, None] * self.B(), b.M()]])

    def max_eig(self) -> dict:
        """Stability per layer; with feedback the full system."""
        out = {"L23": self.l23.max_eig(), "L4": self.l4.max_eig()}
        if self.wB:
            out["full"] = float(np.linalg.eigvals(self.M_full()).real.max())
        return out

    # ---- influence (opto in L2/3 only) -----------------------------------------------
    def influence(self, cols, convention: str = "rate") -> dict:
        """Response of L2/3 and L4 cells to unit input at L2/3 cells cols."""
        if not self.wB:
            R23 = self.l23.influence(cols, convention)
            return {"L23": R23, "L4": np.zeros((self.l4.N, np.size(cols)))}
        cols = np.atleast_1d(cols)
        N = self.l23.N + self.l4.N
        H = np.zeros((N, cols.size)); H[cols, np.arange(cols.size)] = 1.0
        if "lu_full" not in self._c:
            self._c["lu_full"] = sl.lu_factor(np.eye(N) - self.M_full())
        R = sl.lu_solve(self._c["lu_full"], H) - H
        if convention == "gain":
            R = R * self.l23.gains[cols][None, :]
        elif convention != "rate":
            raise ValueError(convention)
        return {"L23": R[: self.l23.N], "L4": R[self.l23.N:]}

    # ---- noise covariance ----------------------------------------------------------------
    def noise_cov(self, sig23: float = 1.0, sig4: float = 1.0, recurrent23: bool = True) -> dict:
        """Zero-frequency covariance of L2/3 rates and its parts.
        Returns C (total), C_shared (L4 part, A23 G23 F C4 F^T G23 A23^T), C_private (L2/3 part), C4.
        recurrent23=False sets W23 = 0 (feedforward only), for comparison."""
        if self.wB:
            raise NotImplementedError("feedback covariance: use the full system (T8)")
        a, b = self.l23, self.l4
        A4G = sl.lu_solve(b.lu(), np.diag(b.gains))                      # (1 - M4)^-1 G4
        C4 = sig4 ** 2 * A4G @ A4G.T
        if recurrent23:
            A23G = sl.lu_solve(a.lu(), np.diag(a.gains))
        else:
            A23G = np.diag(a.gains)
        P = A23G @ self.F()
        C_shared = P @ C4 @ P.T
        C_private = sig23 ** 2 * A23G @ A23G.T
        return {"C": C_shared + C_private, "C_shared": C_shared, "C_private": C_private, "C4": C4}

    def noise_cov_sub(self, cells, sig23: float = 1.0, sig4: float = 1.0, recurrent23: bool = True) -> dict:
        """Same as noise_cov, restricted to L2/3 cells `cells` (rows of A23 G23 by transposed solves;
        cost ~ len(cells) back-substitutions instead of full N^3 products)."""
        if self.wB:
            raise NotImplementedError
        a, b = self.l23, self.l4
        cells = np.asarray(cells)
        if recurrent23:
            E = np.zeros((a.N, cells.size)); E[cells, np.arange(cells.size)] = 1.0
            Arows = (a.gains[:, None] * sl.lu_solve(a.lu(), E, trans=1)).T       # rows of (1-M)^-1 G
        else:
            Arows = np.zeros((cells.size, a.N)); Arows[np.arange(cells.size), cells] = a.gains[cells]
        X = Arows @ self.F()                                                       # (n, N4)
        Y = (b.gains[:, None] * sl.lu_solve(b.lu(), X.T, trans=1)).T              # X (1-M4)^-1 G4
        C_shared = sig4 ** 2 * Y @ Y.T
        C_private = sig23 ** 2 * Arows @ Arows.T
        return {"C": C_shared + C_private, "C_shared": C_shared, "C_private": C_private}

    # ---- tuning (T1) ---------------------------------------------------------------------
    def tuning(self, kin=None) -> dict:
        """Linear mean responses to a grating at orientation s (T1).
        Thalamic drive to L4 cell j (E and I): h_j(s) = 1 + kin_j cos 2(theta4_j - s), kin default = L4 kappa.
        Every response is m + Re(z exp(-2is)) (linear model: harmonics 0 and 2 only).
        Returns (m, z) for L4 rates, L2/3 FF input F u, and L2/3 rates A23 G23 F u; preferred
        orientation = angle(z)/2 mod pi, modulation depth = |z|/m."""
        b, a = self.l4, self.l23
        kin = b.kappa if kin is None else np.broadcast_to(kin, (b.N,))
        H = np.stack([np.ones(b.N), kin * np.exp(2j * b.theta)], 1)
        u = sl.lu_solve(b.lu(), b.gains[:, None] * H)                    # (1 - M4)^-1 G4 h
        ff = self.F() @ u
        r = sl.lu_solve(a.lu(), a.gains[:, None] * ff)
        return {k: (v[:, 0].real, v[:, 1]) for k, v in (("L4", u), ("ff", ff), ("L23", r))}

    def inherit_theta(self, kin=None):
        """D6 (Ben, 2026-12-07): L2/3 E cells take the preferred orientation of their L4 input;
        L2/3 recurrence then uses it. L2/3 I cells get no FF (D5) and keep map + jitter."""
        z = self.tuning(kin)["ff"][1]
        E = self.l23.is_E
        th = self.l23.theta.copy()
        th[E] = (np.angle(z[E]) / 2) % np.pi
        self.l23.theta = th
        self.l23._c.clear()
        return th

    def home_column_fraction(self, half_width_deg: float = 22.5) -> dict:
        """Per L2/3 E cell, share of its FF weight (untuned F) from L4 E cells whose map orientation
        is within +-half_width of the home site's map orientation ('same column'; chance = 2 hw/180
        for a uniform map), and the orientation coherence |sum_j F_ij exp(2i theta_map_j)| / sum_j F_ij."""
        a, b, g = self.l23, self.l4, self.l23.grid
        E4 = b.is_E
        F = self.F()[np.ix_(a.is_E, E4)]
        th_i = g.theta_site[a.site[a.is_E]]
        th_j = g.theta_site[b.site[E4]]
        d = np.abs(th_i[:, None] - th_j[None, :]) % np.pi
        d = np.minimum(d, np.pi - d)
        tot = F.sum(1)
        same = (F * (d <= np.radians(half_width_deg))).sum(1) / tot
        coh = np.abs(F @ np.exp(2j * th_j)) / tot
        return {"same": same, "coherence": coh}

    @staticmethod
    def corr(C: np.ndarray) -> np.ndarray:
        d = np.sqrt(np.diag(C))
        return C / d[:, None] / d[None, :]


def build(set_name="CD (Fig. 4c)", gains="high", n=30, L=12.0, nE=8, nI=2, nE4=6, nI4=2,
          l4="same", rho4="same", kappa4=None, seed=0, **kw) -> TwoLayer:
    """Convenience constructor with the plan's defaults (T0)."""
    from cell_sheet import GAINS, SETS
    grid = Grid(L=L, n=n, seed=seed)
    rE, rI = GAINS[gains] if isinstance(gains, str) else gains
    if isinstance(l4, str) and l4 == "same":           # D15: L4 weights = L2/3 set
        l4 = SETS[set_name]
    if isinstance(rho4, str) and rho4 == "same":       # and L4 gains = L2/3 gains
        rho4 = (rE, rI)
    a = CellSheet(**SETS[set_name], grid=grid, rhoE=rE, rhoI=rI, nE=nE, nI=nI, seed=seed + 1)
    b = CellSheet(**l4, grid=grid, rhoE=rho4[0], rhoI=rho4[1], nE=nE4, nI=nI4,
                  kappa_ab=kappa4, seed=seed + 2)
    return TwoLayer(a, b, **kw)
