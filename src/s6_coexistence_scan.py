"""S6: coexistence scan. Classify the 2D isotropic linear E/I sheet as CD only, modular only,
both, neither, or unstable.

Effective parameters (src/spectra2d.py): a = ρE wEE, b = ρI wII, c = ρE ρI wEI wIE; gains are
absorbed, ISN = a > 1. Opto convention: CD signs are identical under rate injection and input
inside the gain (they differ by ρE > 0), so classes hold for both.

Two samplings, pooled:
  plane   a 0.05-4 (0.05), sqrt(c) 0.1-10 (0.1), for each b, σI/σE, τI/τE
  margin  for each a, b, σI/σE: c set so min_k det(1-M) = ε, ε in EPS (the thin band next to
          the static (Turing) boundary, where strong band-pass amplification lives; the plane
          grid is too coarse to resolve it); stored as eps = +ε
  osc     for each b, σI/σE, τ: a set so min_k -tr J = ε (the band next to the oscillatory
          boundary; -tr J does not depend on c), sqrt(c) as in the plane; stored as eps = -ε

Classes (per σE mapping, noise smoothing σn, correlation threshold):
  unstable  min_k det(1-M) <= 0 or min_k -tr J <= 0 (τ-dependent)
  CD        all five S4 criteria (continuum)
  modular   Λ* = 1/k* (E equal-time covariance peak) in LAM_BAND mm and
            max C(r)/C(0) over r in 1.6-2.4 mm >= threshold (data ~0.30, Powell 2024; an isotropic
            sheet cannot exceed ~0.2 there, the J0 envelope at ~2.4 wavelengths)
  modular_A (σn-free variant) Λ* in band, amplification C(k*)/C(∞) >= 5, band-pass C(k*)/C(0) >= 2

Usage: python src/s6_coexistence_scan.py
  -> outputs/s6_coexistence_scan.npz (all points; gitignored)
  -> figures/s6_coexistence_scan_summary.csv
  -> figures/s6_coexistence_scan_classes_{corr,amp}_{200,250}um.png, figures/s6_coexistence_scan_best.png
  --figures: re-make summary and figures from outputs/ without re-running the scan
"""
from pathlib import Path
import csv
import itertools
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.ticker
from matplotlib.colors import ListedColormap

sys.path.insert(0, str(Path(__file__).resolve().parent))
import spectra2d as sp  # noqa: E402

ROOT = Path(__file__).resolve().parents[1]
NAME = "s6_coexistence_scan"
A = np.round(np.arange(0.05, 4.001, 0.05), 3)
SQC = np.round(np.arange(0.1, 10.001, 0.1), 3)
B = [0.5, 1.0, 2.5, 5.0, 8.0]
RATIO = [1.25, 1.5, 2.0, 2.5]
TAU = [0.5, 1.0, 2.0, 4.0]
EPS = [0.002, 0.005, 0.01, 0.02, 0.05]
UM = [130, 150, 200, 250, 300]          # σE in µm
SN_UM = [25, 50, 100]                   # noise smoothing σn in µm
LAM_BAND = (0.70, 0.98)                 # mm: 0.81-0.86 measured, ±15%
R_MM = np.linspace(1.6, 2.4, 17)        # correlation window around 2 mm
THR = [0.05, 0.1, 0.15]                 # isotropic ceiling ~0.2 (J0 envelope at ~2.4 Λ)
DEFAULT = dict(um=250, sn=50, thr=0.1)
CHUNK = 4000


def c_for_margin(a, b, ratio, eps):
    gE, gI = sp.kernels(ratio)
    D0 = (1 - a[:, None] * gE) * (1 + b[:, None] * gI)
    P = gE * gI
    lo, hi = np.zeros(len(a)), np.full(len(a), 400.0)
    for _ in range(60):
        mid = (lo + hi) / 2
        m = (D0 + mid[:, None] * P).min(1)
        lo, hi = np.where(m < eps, mid, lo), np.where(m >= eps, mid, hi)
    return hi


def a_for_osc_margin(b, ratio, tau, eps):
    """a such that min_k -tr J = eps (independent of c)."""
    gE, gI = sp.kernels(ratio)
    lo, hi = 0.0, 50.0
    for _ in range(60):
        mid = (lo + hi) / 2
        m = (1 - mid * gE + (1 + b * gI) / tau).min()
        lo, hi = (mid, hi) if m > eps else (lo, mid)
    return lo


def points():
    rows = []
    for b, ratio, tau, eps in itertools.product(B, RATIO, TAU, EPS):
        a = a_for_osc_margin(b, ratio, tau, eps)
        rows.append(np.c_[np.full(len(SQC), a), np.full(len(SQC), b), SQC ** 2,
                          np.full(len(SQC), ratio), np.full(len(SQC), -eps)])
    for b, ratio in itertools.product(B, RATIO):
        aa, ss = np.meshgrid(A, SQC)
        rows.append(np.c_[aa.ravel(), np.full(aa.size, b), ss.ravel() ** 2,
                          np.full(aa.size, ratio), np.zeros(aa.size)])
        for eps in EPS:
            c = c_for_margin(A, np.full_like(A, b), ratio, eps)
            keep = c < 399
            rows.append(np.c_[A[keep], np.full(keep.sum(), b), c[keep],
                              np.full(keep.sum(), ratio), np.full(keep.sum(), eps)])
    return np.vstack(rows)          # columns: a, b, c, ratio, eps (0 = plane grid)


def evaluate(P):
    """τ-independent part (CD) once per point, then stability/covariance per τ."""
    n = len(P)
    out = dict(a=P[:, 0], b=P[:, 1], c=P[:, 2], ratio=P[:, 3], eps=P[:, 4])
    cd = dict(all5=np.zeros(n, bool), avg=np.full(n, np.nan), local=np.full(n, np.nan),
              rmin=np.full(n, np.nan), ld=np.full(n, np.nan), m_static=np.zeros(n))
    nt, nu, ns = len(TAU), len(UM), len(SN_UM)
    res = dict(stable=np.zeros((nt, n), bool), m_osc=np.zeros((nt, n)), k_osc=np.zeros((nt, n)),
               osc_lead=np.zeros((nt, n), bool), kstar=np.zeros((nt, n)), kstarI=np.zeros((nt, n)),
               amp=np.full((nt, n), np.nan), bandpass=np.full((nt, n), np.nan),
               corr2mm=np.full((nt, nu, ns, n), np.nan))
    rgrid = {(u, s): (R_MM * 1000 / u, s / u) for u in UM for s in SN_UM}
    for ratio in RATIO:
        idx_r = np.where(P[:, 3] == ratio)[0]
        for i0 in range(0, len(idx_r), CHUNK):
            idx = idx_r[i0:i0 + CHUNK]
            a, b, c = P[idx, 0], P[idx, 1], P[idx, 2]
            st0 = sp.stability(a, b, c, ratio, 1.0)
            cd["m_static"][idx] = st0["m_static"]
            okS = st0["m_static"] > 0
            if okS.any():
                cr = sp.cd_criteria(a[okS], b[okS], c[okS], ratio, r=np.arange(0, 6.0, 0.02))
                for k in ("all5", "avg", "local", "rmin", "ld"):
                    cd[k][idx[okS]] = cr[k]
            for t, tau in enumerate(TAU):
                st = sp.stability(a, b, c, ratio, tau)
                res["stable"][t, idx] = st["stable"]
                res["m_osc"][t, idx] = st["m_osc"]
                res["k_osc"][t, idx] = st["k_osc"]
                res["osc_lead"][t, idx] = st["osc"]
                ok = st["stable"]
                if not ok.any():
                    continue
                j = idx[ok]
                CEE, CII = sp.lyapunov(a[ok], b[ok], c[ok], ratio, tau)
                ks, pk, p0, pinf = sp.peak(CEE)
                res["kstar"][t, j] = ks
                res["kstarI"][t, j] = sp.peak(CII)[0]
                res["amp"][t, j] = pk / pinf
                res["bandpass"][t, j] = pk / p0
                for u_i, u in enumerate(UM):
                    for s_i, s in enumerate(SN_UM):
                        r, sn = rgrid[(u, s)]
                        res["corr2mm"][t, u_i, s_i, j] = sp.correlation(CEE, r, sn).max(1)
    cd["all5"] &= cd["m_static"] > 0
    out.update(cd); out.update(res)
    return out


def classify(R, t, u_i, s_i, thr, variant="corr"):
    """Integer class per point: 0 unstable, 1 neither, 2 CD only, 3 modular only, 4 both."""
    um = UM[u_i]
    lam = np.where(R["kstar"][t] > 0, um / 1000 / np.maximum(R["kstar"][t], 1e-12), np.inf)
    band = (lam >= LAM_BAND[0]) & (lam <= LAM_BAND[1])
    if variant == "corr":
        mod = band & (R["corr2mm"][t, u_i, s_i] >= thr)
    else:
        mod = band & (R["amp"][t] >= 5) & (R["bandpass"][t] >= 2)
    st = R["stable"][t]
    cd = R["all5"] & st
    cls = np.select([~st, cd & mod, mod, cd], [0, 4, 3, 2], default=1)
    return cls, lam


def summary(R):
    rows = []
    for t, u_i, s_i, thr, var in itertools.product(range(len(TAU)), range(len(UM)),
                                                    range(len(SN_UM)), THR, ("corr", "amp")):
        if var == "amp" and (s_i, thr) != (SN_UM.index(DEFAULT["sn"]), DEFAULT["thr"]):
            continue
        cls, lam = classify(R, t, u_i, s_i, thr, var)
        for b, ratio in itertools.product(B, RATIO):
            m = (R["b"] == b) & (R["ratio"] == ratio)
            cnt = np.bincount(cls[m], minlength=5)
            both = m & (cls == 4)
            rows.append(dict(tau=TAU[t], sigmaE_um=UM[u_i], sigma_n_um=SN_UM[s_i] if var == "corr" else "",
                             corr_thr=thr if var == "corr" else "", modular_def=var, b=b, ratio=ratio,
                             n=int(m.sum()), unstable=cnt[0], neither=cnt[1], cd_only=cnt[2],
                             modular_only=cnt[3], both=cnt[4],
                             both_isn=int((both & (R["a"] > 1)).sum()),
                             max_corr_cd=np.nanmax(np.where(m & (cls == 2) | both,
                                                            R["corr2mm"][t, u_i, s_i], np.nan), initial=np.nan)
                             if var == "corr" else ""))
    return rows


def main():
    (ROOT / "outputs").mkdir(exist_ok=True)
    (ROOT / "figures").mkdir(exist_ok=True)
    t0 = time.time()
    P = points()
    P = np.unique(P, axis=0)
    print(f"{len(P)} points")
    R = evaluate(P)
    print(f"evaluated in {time.time() - t0:.0f} s")
    np.savez_compressed(ROOT / "outputs" / f"{NAME}.npz", **R,
                        TAU=TAU, UM=UM, SN_UM=SN_UM, B=B, RATIO=RATIO)
    rows = summary(R)
    with open(ROOT / "figures" / f"{NAME}_summary.csv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader(); w.writerows(rows)
    figures(R)


def figures(R):
    cmap = ListedColormap(["#ffffff", "#e6e6e6", "#d95f02", "#1b9e77", "#7570b3"])
    labels = ["unstable", "neither", "CD only", "modular only", "both"]
    s_i = SN_UM.index(DEFAULT["sn"])
    # Fig A: rows = τ, cols = σI/σE, b = 2.5; one figure per modular definition and σE mapping
    for var, um in itertools.product(("corr", "amp"), (200, 250)):
        u_i = UM.index(um)
        fig, axs = plt.subplots(len(TAU), len(RATIO), figsize=(11, 10), sharex=True, sharey=True)
        for t, tau in enumerate(TAU):
            cls, _ = classify(R, t, u_i, s_i, DEFAULT["thr"], var)
            for j, ratio in enumerate(RATIO):
                m = (R["eps"] == 0) & (R["b"] == 2.5) & (R["ratio"] == ratio)
                ia = np.searchsorted(A, np.round(R["a"][m], 3))
                ic = np.searchsorted(SQC, np.round(np.sqrt(R["c"][m]), 3))
                img = np.full((len(SQC), len(A)), np.nan)
                img[ic, ia] = cls[m]
                ax = axs[t, j]
                ax.pcolormesh(A, SQC, img, cmap=cmap, vmin=-0.5, vmax=4.5, shading="nearest")
                a_osc = a_for_osc_margin(2.5, ratio, tau, 0.005)
                mm = (R["b"] == 2.5) & (R["ratio"] == ratio) & (
                    (R["eps"] == 0.005) | ((R["eps"] == -0.005) & np.isclose(R["a"], a_osc)))
                ax.scatter(R["a"][mm], np.sqrt(R["c"][mm]), c=cmap(cls[mm] / 4.0),
                           s=3, edgecolors="none")
                ax.axvline(1, color="k", lw=0.5, ls=":")
                ax.set_xlim(0, 4.2); ax.set_ylim(0, 17)
                ax.plot(A, np.sqrt(A * 3.5), "k--", lw=0.5)   # Eq. 1 at b = 2.5: c = a(b+1)
                if t == 0:
                    ax.set_title(rf"$\sigma_I/\sigma_E$ = {ratio}", fontsize=9)
                if j == 0:
                    ax.set_ylabel(rf"$\tau_I/\tau_E$ = {tau}" + "\n" + r"$\sqrt{c}=\sqrt{\rho_E\rho_I w_{EI}w_{IE}}$",
                                  fontsize=8)
            for ax in axs[-1]:
                ax.set_xlabel(r"$a = \rho_E w_{EE}$")
        handles = [plt.Rectangle((0, 0), 1, 1, color=cmap(i / 4)) for i in range(5)]
        fig.legend(handles, labels, loc="lower center", ncol=5, fontsize=8)
        mdef = (f"corr(2 mm) ≥ {DEFAULT['thr']}, σn = {DEFAULT['sn']} µm" if var == "corr"
                else "amplification ≥ 5, band-pass ≥ 2")
        fig.suptitle(f"S6 classes, b = ρI wII = 2.5, σE = {um} µm, Λ* in {LAM_BAND} mm, {mdef}.\n"
                     "Dots: margin 0.005 to the static (Turing) and oscillatory boundaries. Dotted: ISN a = 1; "
                     "dashed: Eq. 1 boundary c = a(b+1)", fontsize=9)
        fig.tight_layout(rect=(0, 0.04, 1, 0.95))
        fig.savefig(ROOT / "figures" / f"{NAME}_classes_{var}_{um}um.png", dpi=150)
        plt.close(fig)

    # Fig B: what CD points can reach: Λ* (at σE = 250 µm) vs amplification, all b, ratio, τ
    fig, axs = plt.subplots(1, len(TAU), figsize=(13, 3.6), sharey=True)
    for t, tau in enumerate(TAU):
        st = R["stable"][t]
        lam = np.where(R["kstar"][t] > 0, 1 / np.maximum(R["kstar"][t], 1e-12), np.nan)
        ax = axs[t]
        for sel, col, lab in ((st & ~R["all5"], "0.75", "not CD"), (st & R["all5"], "#d95f02", "CD")):
            ax.scatter(lam[sel], R["amp"][t][sel], s=1, c=col, label=lab, rasterized=True)
        for u, ls in ((130, ":"), (250, "-")):
            ax.axvspan(LAM_BAND[0] * 1000 / u, LAM_BAND[1] * 1000 / u, color="#1b9e77",
                       alpha=0.15 if u == 250 else 0.08)
        ax.set_xscale("log"); ax.set_yscale("log")
        ax.set_xlim(2, 30)
        ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
        ax.set_xticks([2, 3, 4, 6, 10, 20, 30], ["2", "3", "4", "6", "10", "20", "30"])
        ax.set_title(rf"$\tau_I/\tau_E$ = {tau}", fontsize=9)
        ax.set_xlabel(r"$\Lambda^*$ ($\sigma_E$)")
    axs[0].set_ylabel(r"amplification $C_{EE}(k^*)/C_{EE}(\infty)$")
    axs[0].legend(markerscale=6, fontsize=7)
    fig.suptitle("All stable points (both samplings). Green bands: measured wavelength band at "
                 "σE = 250 µm (dark) and 130 µm (light)", fontsize=9)
    fig.tight_layout()
    fig.savefig(ROOT / "figures" / f"{NAME}_best.png", dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    if "--figures" in sys.argv:          # re-plot / re-summarise from saved outputs
        R = dict(np.load(ROOT / "outputs" / f"{NAME}.npz"))
        rows = summary(R)
        with open(ROOT / "figures" / f"{NAME}_summary.csv", "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(rows[0]))
            w.writeheader(); w.writerows(rows)
        figures(R)
    else:
        main()
