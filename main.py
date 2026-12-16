
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib.pyplot as plt


def angular_eigenvalue(l, m, c, size=30):
    """Eigenvalue A of the s=0 spheroidal equation (c = a*w) via Legendre basis."""
    ls = np.arange(abs(m), abs(m) + size)
    X = np.zeros((size, size))
    for i, ll in enumerate(ls[:-1]):
        X[i, i + 1] = X[i + 1, i] = np.sqrt(((ll + 1) ** 2 - m**2) / ((2 * ll + 1) * (2 * ll + 3)))
    M = np.diag(ls * (ls + 1.0)) - c**2 * (X @ X)
    return np.sort(np.linalg.eigvalsh(M))[l - abs(m)]


def amplification(a, w, l=1, m=1):
    rp, rm = 1 + np.sqrt(1 - a**2), 1 - np.sqrt(1 - a**2)
    A = angular_eigenvalue(l, m, a * w)
    lam = A + a**2 * w**2 - 2 * a * m * w
    k = w - m * a / (2 * rp)

    def rstar(r):
        return (r + 2 * rp / (rp - rm) * np.log((r - rp) / 2)
                - 2 * rm / (rp - rm) * np.log((r - rm) / 2))

    rs0 = max(-80.0, rstar(rp + 1e-13) + 1.0)
    r0 = brentq(lambda r: rstar(r) - rs0, rp + 1e-13, rp + 5)

    def rhs(rs, y):
        r, psi, chi = y[0], y[1] + 1j * y[2], y[3] + 1j * y[4]
        D, S = r**2 - 2 * r + a**2, r**2 + a**2
        f, G = D / S, r * D / S**2
        dG = (((2 * r - 2) * r + D) * S**2 - r * D * 4 * r * S) / S**4
        K = S * w - a * m
        V = (K * K - lam * D) / S**2 - G * G - dG * f
        dchi = -V * psi
        return [f, chi.real, chi.imag, dchi.real, dchi.imag]

    chi0 = -1j * k                      # ingoing at the horizon, psi = 1
    sol = solve_ivp(rhs, (rs0, 2500.0 / max(w, 0.05)),
                    [r0, 1.0, 0.0, chi0.real, chi0.imag],
                    rtol=1e-10, atol=1e-13, method="DOP853")
    psi = sol.y[1, -1] + 1j * sol.y[2, -1]
    chi = sol.y[3, -1] + 1j * sol.y[4, -1]
    A_in = abs(psi + 1j * chi / w) / 2
    return -k / (w * A_in**2)


def run_checks():
    for a in (0.9, 0.99, 0.9999):
        rp = 1 + np.sqrt(1 - a**2)
        OmH = a / (2 * rp)
        ws = np.linspace(0.05, 0.98 * OmH, 9)
        Z = [amplification(a, w) for w in ws]
        print(f"a={a}: m*Omega_H = {OmH:.4f}, peak Z = {100*max(Z):.3f}% at w = {ws[int(np.argmax(Z))]:.3f}")
        print(f"        Z just above threshold (w={1.05*OmH:.4f}): {amplification(a, 1.05*OmH):+.2e} (negative)")


def make_plot():
    fig, ax = plt.subplots(figsize=(7.5, 5))
    for a in (0.9, 0.99, 0.9999):
        OmH = a / (2 * (1 + np.sqrt(1 - a**2)))
        ws = np.linspace(0.05, 0.995 * OmH, 24)
        Z = [amplification(a, w) for w in ws]
        line, = ax.plot(ws, 100 * np.array(Z), label=f"a = {a}")
        ax.axvline(OmH, color=line.get_color(), ls=":", lw=0.8)
    ax.axhline(0, color="k", lw=0.8)
    ax.set(xlabel=r"$M\omega$", ylabel="amplification Z (%)",
           title=r"Scalar superradiance, $\ell=m=1$ (dotted: $\omega=m\Omega_H$; Z<0 above it)")
    ax.legend()
    ax.grid(alpha=0.3)
    plt.tight_layout()
    plt.savefig("superradiance.png", dpi=150)
    print("Saved superradiance.png")


if __name__ == "__main__":
    run_checks()
    make_plot()
