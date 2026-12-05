"""E2b: dispersed ensembles, similar (all iso) vs mixed orientations, local connections only.

8 E targets on a line at spacing 2 or 4 sigma_E (500 um, 1 mm at 250 um). 'similar': all theta = 0;
'mixed': orientations spread over 180 deg (seed 0). Ring L = 80 sigma_E, 16 orientations, kappaE 1,
kappaI 0.5; local (hypercolumn) connections only, no long-range term. Rate injection
(input inside gain = rho_E x these). Panels: E influence maps (x, theta relative to the nearest
target's orientation), and profiles vs distance to the nearest target for non-targets with the
same orientation as that target (iso, |dtheta| <= 11.25 deg) and orthogonal (>= 78.75 deg).

Usage: python src/e2b_dispersed_ensembles.py -> figures/e2b_dispersed_ensembles.png
"""
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import TwoSlopeNorm

sys.path.insert(0, str(Path(__file__).resolve().parent))
from feature_ring import FeatureRing, SETS  # noqa: E402
from e2_ensemble_linear import layout  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures" / "e2b_dispersed_ensembles.png"
G = dict(L=80.0, nx=1600, ntheta=16, kappaE=1.0, kappaI=0.5, sigma_lr=6.0, kappa_lr=2.0)
CASES = [("ISN+CD (S4)", "high", (0.43, 1.88)), ("ISN+CD (S4)", "low", (0.23, 0.32)),
         ("CD (Fig. 4c)", "high", (0.43, 1.88)), ("CD (Fig. 4c)", "low", (0.23, 0.32))]
N = 8


def relative_field(f, field, ix, ith):
    """Field re-indexed by theta relative to the nearest target's theta; distance to nearest."""
    d = np.abs(f.x[:, None] - f.x[ix][None, :]); d = np.minimum(d, f.L - d)
    near = np.argmin(d, 1)
    rel = np.empty_like(field)
    for i in range(f.nx):
        rel[i] = np.roll(field[i], -ith[near[i]])
    signed = f.x - f.x[ix][near]
    signed = (signed + f.L / 2) % f.L - f.L / 2
    return rel, signed


def profile(f, rel, signed, P_rel, j, ix):
    """Mean over sites at |signed distance| bins (dx), theta offset index j, non-targets only,
    interior of the ensemble only (between the outermost targets)."""
    b = np.rint(np.abs(signed) / f.dx).astype(int)
    lo, hi = f.x[ix].min(), f.x[ix].max()
    inside = (f.x >= lo) & (f.x <= hi)
    v = np.where(P_rel[:, j] | ~inside, np.nan, rel[:, j])
    nb = b.max() + 1
    out = np.array([np.nanmean(v[b == k]) if np.any(b == k) else np.nan for k in range(nb)])
    return np.arange(nb) * f.dx, out


def main():
    fig, axs = plt.subplots(len(CASES), 4, figsize=(17, 3.4 * len(CASES)),
                            gridspec_kw=dict(wspace=0.3, hspace=0.6))
    for r, (name, gname, rho) in enumerate(CASES):
        for c, s in enumerate((2.0, 4.0)):
            a_map, a_prof = axs[r, 2 * c], axs[r, 2 * c + 1]
            for wlr, lw in ((0.0, 1.4),):          # local hypercolumn connections only (Ben)
                f = FeatureRing(**SETS[name], **G, rhoE=rho[0], rhoI=rho[1], wEE_lr=wlr, wIE_lr=wlr)
                for lab, spread, col in (("similar", 0, "#c0392b"), ("mixed", 180, "#2c6fbb")):
                    ix, ith = layout(f, N, s, spread, 0)
                    P = np.zeros((f.nx, f.ntheta)); P[ix, ith] = 1
                    e = f.influence("E", pattern=P)["E"]
                    rel, signed = relative_field(f, e, ix, ith)
                    Prel, _ = relative_field(f, P, ix, ith)
                    for j, ls in ((0, "-"), (f.ntheta // 2, ":")):
                        x, y = profile(f, rel, signed, Prel > 0, j, ix)
                        a_prof.plot(x, y, ls, color=col, lw=lw,
                                    label=f"{lab} ensemble, {'iso' if j == 0 else 'ortho'} non-targets" if r == 0 else None)
                    if wlr == 0.0 and lab == "similar":
                        img = np.where(P > 0, np.nan, e)
                        o = np.argsort(f.x); ot = np.argsort(f.theta)
                        ext = (N - 1) * s / 2 + 3
                        k = np.abs(f.x[o]) <= ext
                        m = np.nanmax(np.abs(img[o][k]))
                        im = a_map.pcolormesh(f.x[o][k], np.degrees(f.theta[ot]),
                                              img[o][k][:, ot].T, cmap="RdBu_r",
                                              norm=TwoSlopeNorm(0, -m, m), shading="nearest")
                        a_map.plot(f.x[ix], np.zeros(N), "k^", ms=4)
                        fig.colorbar(im, ax=a_map, fraction=0.04).ax.tick_params(labelsize=6)
                        a_map.set_title(f"{name}, {gname} gain: similar ensemble, s = {s:g}σE "
                                        f"({s * 250:.0f} µm)\nE influence; ▲ targets at θ = 0",
                                        fontsize=7.5)
                        a_map.set_xlabel("x (σE)", fontsize=7); a_map.set_ylabel("θ (deg)", fontsize=7)
            a_prof.axhline(0, color="0.6", lw=0.5)
            a_prof.set_xlim(0, s / 2)
            a_prof.set_xlabel("distance to nearest target (σE), inside the ensemble", fontsize=7)
            a_prof.set_ylabel("E influence density", fontsize=7)
            a_prof.set_title(f"{name}, {gname} gain, s = {s:g}σE: profiles\n"
                             "red similar, blue mixed ensemble; solid iso, dotted ortho non-targets",
                             fontsize=7.5)
        for a in axs[r]:
            a.tick_params(labelsize=6)
    axs[0, 1].legend(fontsize=5, frameon=False)
    fig.suptitle(f"E2b: dispersed ensembles of {N} E targets, similar vs mixed orientations "
                 "(local connections only, no long-range; rate injection; iso/ortho relative to nearest target)", fontsize=9)
    fig.savefig(OUT, dpi=170, bbox_inches="tight")


if __name__ == "__main__":
    main()
