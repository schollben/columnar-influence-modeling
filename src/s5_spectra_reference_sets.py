"""S5: stability at all k and modularity metrics for reference parameter sets (2D isotropic).

Sets are given in effective parameters a = ρE wEE, b = ρI wII, c = ρE ρI wEI wIE (spectra2d.py).
Influence is shown under rate injection; input inside the gain multiplies E-target influence by
ρE (signs and shapes unchanged), so both conventions are the same curve up to that factor.

Usage: python src/s5_spectra_reference_sets.py
  -> figures/s5_spectra_reference_sets.png
  -> figures/s5_spectra_reference_sets.csv  (metrics table, τI/τE = 1 and 2)
"""
from pathlib import Path
import csv
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(Path(__file__).resolve().parent))
import spectra2d as sp  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
NAME = "s5_spectra_reference_sets"
UM, SN_UM = 250, 50
SETS = {   # label: (a, b, c, σI/σE)
    "LELI, Fig. 4b": (2.49, 2.5, 2.39 ** 2, 1.5),
    "CD, Fig. 4c": (1.1, 2.5, 2.89 ** 2, 1.5),
    "CD + ISN, S4 example": (2.0, 2.5, 6.5 ** 2, 1.5),
    "modular, S6 (σI/σE 2.5)": (3.1, 2.5, 275.12, 2.5),
    "CD, same weights, ρE × 0.34": (1.05, 2.5, 92.16, 2.5),
}
COLORS = ["#555555", "#d95f02", "#e7298a", "#1b9e77", "#7570b3"]
TAUS = np.linspace(0.25, 6, 116)


def metrics(a, b, c, ratio, tau):
    st = sp.stability(a, b, c, ratio, tau)
    row = dict(tau=tau, stable=bool(st["stable"][0]), m_static=st["m_static"][0],
               k_static=st["k_static"][0], m_osc=st["m_osc"][0], k_osc=st["k_osc"][0],
               abscissa=st["abscissa"][0], k_lead=st["k_lead"][0], lead_oscillatory=bool(st["osc"][0]),
               isn=a > 1, eq1_cd=a * (b + 1) < c)
    cd = sp.cd_criteria(a, b, c, ratio)
    row.update(cd_all5=bool(cd["all5"][0] and st["m_static"][0] > 0), local=cd["local"][0])
    if row["stable"]:
        CEE, CII = sp.lyapunov(a, b, c, ratio, tau)
        ks, pk, p0, pinf = sp.peak(CEE)
        S = sp.spectrum_static(a, b, c, ratio)
        ks0, pk0, _, pinf0 = sp.peak(S)
        r = np.linspace(1.6, 2.4, 17) * 1000 / UM
        row.update(kstar=ks[0], lam_sigmaE=1 / ks[0] if ks[0] > 0 else np.inf,
                   lam_mm=UM / 1000 / ks[0] if ks[0] > 0 else np.inf,
                   kstarI_over_kstarE=sp.peak(CII)[0][0] / ks[0] if ks[0] > 0 else np.nan,
                   amp=pk[0] / pinf[0], bandpass=pk[0] / p0[0],
                   kstar_static=ks0[0], amp_static=pk0[0] / pinf0[0],
                   corr_2mm=sp.correlation(CEE, r, SN_UM / UM).max())
    return row


def main():
    (ROOT / "figures").mkdir(exist_ok=True)
    rows = []
    for lab, p in SETS.items():
        for tau in (1.0, 2.0):
            rows.append(dict(set=lab, a=p[0], b=p[1], c=p[2], ratio=p[3], **metrics(*p, tau)))
    with open(ROOT / "figures" / f"{NAME}.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    for r_ in rows:
        print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r_.items()})

    fig, axs = plt.subplots(1, 4, figsize=(16, 3.8))
    r_mm = np.linspace(0.02, 3.0, 300)
    r_inf = np.linspace(0, 4, 200)
    for (lab, (a, b, c, ratio)), col in zip(SETS.items(), COLORS):
        CEE, _ = sp.lyapunov(a, b, c, ratio, 1.0)
        S = sp.spectrum_static(a, b, c, ratio)
        axs[0].plot(sp.K, CEE[0] / 0.5, color=col, label=lab)
        axs[0].plot(sp.K, S[0] / S[0, -1], color=col, ls=":", lw=0.8)
        ab = [sp.stability(a, b, c, ratio, t)["abscissa"][0] for t in TAUS]
        axs[1].plot(TAUS, ab, color=col)
        C = sp.correlation(CEE, r_mm * 1000 / UM, SN_UM / UM)[0]
        axs[2].plot(r_mm, C, color=col)
        psi = sp.psi_EE(a, b, c, ratio) @ sp.hankel_matrix(r_inf).T
        axs[3].plot(r_inf, psi[0], color=col)
    axs[0].set_xlim(0, 0.6); axs[0].set_yscale("log")
    axs[0].set_xlabel(r"$k$ (cycles/$\sigma_E$)")
    axs[0].set_ylabel("E power / no-recurrence power")
    axs[0].set_title(r"spectra, $\tau_I/\tau_E$ = 1 (solid: equal-time; dotted: zero-frequency)", fontsize=8)
    for u, ls in ((250, "-"), (130, "--")):
        axs[0].axvspan(u / 980, u / 700, color="#1b9e77", alpha=0.12 if u == 250 else 0.06)
    axs[0].legend(fontsize=6, frameon=False)
    axs[1].axhline(0, color="k", lw=0.5)
    axs[1].set_xlabel(r"$\tau_I/\tau_E$"); axs[1].set_ylabel(r"max$_k$ Re $\lambda(J)$ ($1/\tau_E$)")
    axs[1].set_title("leading eigenvalue vs inhibitory time constant", fontsize=8)
    axs[2].axhline(0, color="k", lw=0.5); axs[2].axvspan(1.6, 2.4, color="0.9")
    axs[2].set_xlabel(f"distance (mm, σE = {UM} µm)"); axs[2].set_ylabel("C(r)/C(0), E")
    axs[2].set_title(f"spontaneous correlation, σn = {SN_UM} µm, τ = 1", fontsize=8)
    axs[3].axhline(0, color="k", lw=0.5)
    for x in (0.6, 2.4):
        axs[3].axvline(x, color="0.85", lw=0.5)
    axs[3].set_xlabel(r"distance ($\sigma_E$)"); axs[3].set_ylabel(r"E→E influence density")
    axs[3].set_title("E-target influence (rate injection; input-in-gain = ×ρE)", fontsize=8)
    axs[3].set_ylim(-0.08, 0.12)
    fig.tight_layout()
    fig.savefig(ROOT / "figures" / f"{NAME}.png", dpi=150)


if __name__ == "__main__":
    main()
