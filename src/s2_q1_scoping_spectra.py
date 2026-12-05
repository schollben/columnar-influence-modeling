"""S2 scoping check for Q1: where does the E-response spectrum of the published
parameter sets peak, in mm?

Linear 2D isotropic E-I sheet (spectra depend only on |k|, so identical to 1D).
Gaussian kernels, width set by presynaptic population, integral w_KL.
Fourier convention f(k) = ∫ exp(-i2πkx) f(x) dx, so W_KL(k) = w_KL exp(-2π²σ_L²k²).
R_EE(k) = ρE (1 + ρI W_II) / det,  det = (1 - ρE W_EE)(1 + ρI W_II) + ρE ρI W_EI W_IE.
For white-noise input to E, the E power spectrum is |R_EE|²; a peak at k* > 0 is
band-pass (modular) amplification with wavelength 1/k*.
σE = 250 µm is the published mapping (CLAUDE.md). Numbers only, no figure.
"""
import numpy as np

SIGMA_E_MM = 0.25
k = np.linspace(0, 1, 20001)  # cycles per σE

SETS = {  # wEE, wEI (I->E), wIE (E->I), wII; decisions.md, published code
    "Fig4b LELI": (2.49, 2.39, 2.39, 2.5),
    "Fig4c CD": (1.1, 2.89, 2.89, 2.5),
}


def spectrum(wEE, wEI, wIE, wII, ratio, rhoE=1.0, rhoI=1.0):
    gE = np.exp(-2 * np.pi**2 * k**2)
    gI = np.exp(-2 * np.pi**2 * (ratio * k) ** 2)
    det = (1 - rhoE * wEE * gE) * (1 + rhoI * wII * gI) + rhoE * rhoI * wEI * gI * wIE * gE
    return rhoE * (1 + rhoI * wII * gI) / det, det


if __name__ == "__main__":
    print("set | sI/sE | k* (1/sE) | Lambda (sE) | Lambda (mm) | R(0) | R(k*) | R(k*)/R(inf) | min det")
    for name, p in SETS.items():
        for ratio in (1.5, 1.8, 2.0):
            R, det = spectrum(*p, ratio)
            i = int(np.argmax(R))
            lam = 1 / k[i] if k[i] > 0 else np.inf
            print(f"{name} | {ratio} | {k[i]:.3f} | {lam:.2f} | {lam * SIGMA_E_MM:.2f} | "
                  f"{R[0]:.3f} | {R[i]:.3f} | {R[i] / R[-1]:.2f} | {det.min():.3f}")
