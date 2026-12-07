"""Illustration of the cell-level ring (E5, src/cell_ring.py), drawn from the model itself.

Usage: python src/e5_illustration.py -> figures/e5_illustration.png
"""
from pathlib import Path
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyArrowPatch
from scipy.stats import beta

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cell_ring import CellRing, SETS  # noqa: E402

OUT = Path(__file__).resolve().parents[1] / "figures" / "e5_illustration.png"


def main():
    c = CellRing(**SETS["ISN+CD (S4)"], rhoE=0.43, rhoI=1.88, n_assem=40, w_assem=0.5)
    W = c.W()
    cmap = plt.cm.hsv
    fig = plt.figure(figsize=(15, 9.5))
    gs = fig.add_gridspec(3, 4, height_ratios=[1.25, 1, 1], hspace=0.55, wspace=0.35)

    # (a) cells along a 4 sigma_E stretch of the ring
    a = fig.add_subplot(gs[0, :])
    seg = (c.x >= 2.0) & (c.x < 6.0)
    E, I = seg & c.is_E, seg & ~c.is_E
    pos = np.round(c.x / c.dx).astype(int)
    slot = np.zeros(c.x.size)
    for p in np.unique(pos[seg]):
        e = np.where((pos == p) & c.is_E)[0]; i = np.where((pos == p) & ~c.is_E)[0]
        slot[e] = np.arange(e.size); slot[i] = c.nE + 0.6 + np.arange(i.size)
    a.scatter(c.x[E], slot[E], c=c.theta[E] / np.pi, cmap=cmap, vmin=0, vmax=1, marker="^",
              s=18 + 40 * c.kappa[E], edgecolors="k", linewidths=0.2)
    a.scatter(c.x[I], slot[I], c=c.theta[I] / np.pi, cmap=cmap, vmin=0, vmax=1, marker="o",
              s=18 + 40 * c.kappa[I], edgecolors="k", linewidths=0.6)
    # one assembly: members in the segment and arrows between some of them
    lab = c.assem[seg & c.is_E]
    lab = lab[lab >= 0]
    if lab.size:
        A = np.bincount(lab).argmax()
        mem = np.where(seg & (c.assem == A))[0]
        a.scatter(c.x[mem], slot[mem], s=160, facecolors="none", edgecolors="k", linewidths=1.2)
        for u, v in zip(mem[:-1], mem[1:]):
            a.add_patch(FancyArrowPatch((c.x[u], slot[u]), (c.x[v], slot[v]),
                                        connectionstyle="arc3,rad=-0.35", arrowstyle="<->",
                                        lw=0.8, color="k", mutation_scale=7))
    j = np.where(seg & c.is_E & (np.abs(c.x - 4.0) < 1e-9))[0][3]
    a.scatter(c.x[j], slot[j], marker="*", s=260, c="gold", edgecolors="k", zorder=5)
    a.set_xlim(2, 6); a.set_ylim(-1, c.nE + c.nI + 1.5)
    a.set_yticks([3.5, c.nE + 1.1]); a.set_yticklabels([f"{c.nE} E cells\nper position",
                                                       f"{c.nI} I cells"], fontsize=8)
    a.set_xlabel("position x (σE; 1σE ≈ 250 µm). Ring is 12σE (3 mm), periodic; 120 positions, "
                 "Δx = 0.1σE (25 µm)", fontsize=8)
    a.set_title("(a) Cells on a 4σE stretch of the ring. ▲ E, ● I; colour = preferred orientation θ "
                "(1D map, period 3.5σE ≈ 0.9 mm, ±20° jitter); size = output tuning κ. "
                "Ringed cells: one E→E assembly (random members, any position/θ). ★ example target",
                fontsize=8.5, loc="left")
    sm = plt.cm.ScalarMappable(cmap=cmap, norm=plt.Normalize(0, 180))
    cb = fig.colorbar(sm, ax=a, fraction=0.015, pad=0.01); cb.set_label("θ (deg)", fontsize=7)
    cb.ax.tick_params(labelsize=6)

    # (b) outgoing weights from the example E cell
    b = fig.add_subplot(gs[1, 0:2])
    d = (c.x - c.x[j] + c.L / 2) % c.L - c.L / 2
    for post, mk, lab_ in ((c.is_E, "^", "onto E (wEE)"), (~c.is_E, "o", "onto I (wIE)")):
        m = post & (np.abs(d) < 3) & (np.arange(c.x.size) != j)
        b.scatter(d[m], W[m, j], c=c.theta[m] / np.pi, cmap=cmap, vmin=0, vmax=1, marker=mk, s=8,
                  label=lab_)
    part = (c.assem == c.assem[j]) & (c.assem >= 0) & (np.arange(c.x.size) != j)
    b.scatter(d[part], W[part, j], s=50, facecolors="none", edgecolors="k", label="assembly partners")
    b.set_xlim(-3, 3); b.set_xlabel("x − x★ (σE)", fontsize=8); b.set_ylabel("weight from ★", fontsize=8)
    b.set_title(f"(b) Outgoing weights of ★ (θ = {np.degrees(c.theta[j]):.0f}°, κ = {c.kappa[j]:.2f}): "
                "Gaussian in distance × (1 + κ cos 2Δθ);\npartners get +w_assem/9 regardless of distance",
                fontsize=8, loc="left")
    b.legend(fontsize=6.5, frameon=False, loc="upper right")
    b.tick_params(labelsize=7)

    # (c) incoming inhibition to the example cell
    c2 = fig.add_subplot(gs[1, 2])
    m = ~c.is_E & (np.abs(d) < 4)
    c2.scatter(d[m], -W[j, m], c=c.theta[m] / np.pi, cmap=cmap, vmin=0, vmax=1, s=10)
    c2.set_xlabel("x_I − x★ (σE)", fontsize=8); c2.set_ylabel("inhibitory weight onto ★", fontsize=8)
    c2.set_title("(c) I→E onto ★: wider (σI = 1.5σE),\ntuned by each I cell's κ", fontsize=8, loc="left")
    c2.tick_params(labelsize=7)

    # (d) kappa distribution
    d2 = fig.add_subplot(gs[1, 3])
    k = np.linspace(0, 1, 200)
    d2.hist(c.kappa[c.is_E], bins=20, range=(0, 1), density=True, alpha=0.5, color="#c0392b", label="E cells")
    d2.hist(c.kappa[~c.is_E], bins=20, range=(0, 1), density=True, alpha=0.5, color="#2c6fbb", label="I cells")
    d2.plot(k, beta.pdf(k, 3, 2), "k", lw=1, label="Beta(3, 2), median 0.61")
    d2.set_xlabel("output tuning κ", fontsize=8); d2.legend(fontsize=6.5, frameon=False)
    d2.set_title("(d) κ per cell, same for E and I", fontsize=8, loc="left"); d2.tick_params(labelsize=7)

    # (e) weight matrix excerpt
    e = fig.add_subplot(gs[2, 0])
    idxE = np.where(c.is_E & (c.x < 3))[0]; idxI = np.where(~c.is_E & (c.x < 3))[0]
    idx = np.r_[idxE, idxI]
    Wm = W[np.ix_(idx, idx)]
    v = np.percentile(np.abs(Wm), 99)
    e.imshow(Wm, cmap="RdBu_r", vmin=-v, vmax=v, interpolation="nearest")
    e.axhline(idxE.size - 0.5, color="k", lw=0.5); e.axvline(idxE.size - 0.5, color="k", lw=0.5)
    e.set_xticks([idxE.size / 2, idxE.size + idxI.size / 2]); e.set_xticklabels(["E pre", "I pre"], fontsize=7)
    e.set_yticks([idxE.size / 2, idxE.size + idxI.size / 2]); e.set_yticklabels(["E post", "I post"], fontsize=7)
    e.set_title("(e) W, cells in 0–3σE\n(red exc., blue inh.; dots = assembly links)", fontsize=8, loc="left")

    # (f) equations / settings
    f = fig.add_subplot(gs[2, 1:])
    f.axis("off")
    txt = (
        "Connectivity (post i ← pre j; wEI = I→E):\n"
        "    W_ij = w_KL · g_σL(x_i − x_j) · Δx / n_L · (1 + κ_j cos 2(θ_i − θ_j))  [+ w_assem/9 if i, j in the same E assembly]\n"
        "    σE = 1, σI = 1.5σE;  ISN+CD set: wEE 2.0, wEI = wIE 6.5, wII 2.5 (also Fig. 4b LELI, Fig. 4c CD)\n"
        "Linear rate dynamics at gains G = diag(ρ):  τ dr/dt = −r + G(W r + h),  M = G W\n"
        "    gains: low (ρE, ρI) = (0.23, 0.32), high (0.43, 1.88)  [Fig. 4i]\n"
        "Influence of cell j on cell i (recurrent part):\n"
        "    rate injection   R = (1 − M)⁻¹ M          input inside gain   R = (1 − M)⁻¹ M G\n"
        "Functional coupling = noise correlation of C = (1 − M)⁻¹ G Σ G (1 − M)⁻ᵀ\n"
        "    Σ = private noise  [+ shared noise to assembly members, scenario C]\n"
        "Scenarios: A tuning only;  B + specific E→E assemblies (w_assem 0.5);  C + shared input to assemblies\n"
        "Check: with κ = 0 the cell-averaged influence equals the published 1D ring exactly (tests/test_cell_ring.py)"
    )
    f.text(0, 1, txt, va="top", family="monospace", fontsize=7.6)
    f.set_title("(f) Model", fontsize=8, loc="left")
    fig.suptitle("Cell-level ring (E5): published 1D ring resolved into individual E and I cells with "
                 "per-cell orientation and output tuning", fontsize=10)
    fig.savefig(OUT, dpi=170, bbox_inches="tight")


if __name__ == "__main__":
    main()
