"""Test-field BCL quasinormal modes using Arbey et al. (2025), Eqs. (25)-(42).

The paper sets r_+ = 1 in its explicit recurrence coefficients.  The solver
therefore works with r_plus=1 and the dimensionless deformation r_minus/r_plus.
"""

from __future__ import annotations

import numpy as np
from scipy.optimize import root


def five_term_coefficients(n: int, omega: complex, ell: int = 2,
                           r_minus: float = 0.5, spin: int = 2):
    """Return (alpha_n, beta_n, gamma_n, delta_n, epsilon_n).

    Coefficients are transcribed from Arbey et al. (2025), Eq. (26), with
    r_plus=1.  The paper gives the displayed expressions for spin s=0 or 2.
    """
    if n < 0:
        raise ValueError("n must be non-negative")
    if ell < 0:
        raise ValueError("ell must be non-negative")
    if spin not in (0, 2):
        raise ValueError("The paper's Eq. (26) is given for spin 0 or 2")
    if r_minus < 0:
        raise ValueError("r_minus must be non-negative")

    rm = float(r_minus)
    w = complex(omega)
    lam = ell * (ell + 1)
    i = 1j

    alpha = (rm + 1) * (n + 1)**2 - 2*i*w*(n + 1)

    beta = (
        2*(rm - 1)*(rm + 1)*n**2
        + (-2*i*w*rm**3 - 2*rm**2 + 2*i*(2*i + w)*rm + 8*i*w - 2)*n
        - i*w*rm**3
        + (-2*w**2 + spin - 1)*rm**2
        + (2*w**2 + 5*i*w - lam + 3*spin - 2)*rm
        + 8*w**2 + 4*i*w - lam + spin**2 - 1
    )

    gamma = (
        (rm - 2 - np.sqrt(3))*(rm - 2 + np.sqrt(3))*(rm + 1)*n**2
        - 2*i*(w*rm**4 - 2*(w + i)*rm**3
               + (-5*w + 2*i)*rm**2 + (-6*w + 4*i)*rm + 2*w)*n
        - w**2*rm**5
        + w*(w + 4*i)*rm**4
        + (3*w**2 - 2*spin + 4)*rm**3
        + (5*w**2 - 8*i*w - 2*lam - 4*spin + 2)*rm**2
        - 2*(-6*w**2 + 8*i*w + lam + spin**2 + 1)*rm
        - 4*w**2 - spin**2
    )

    delta = (
        -2*rm*(rm - 1)*(rm + 1)*n**2
        + 2*rm*(2*i*w*rm**3 + (3*i*w + 5)*rm**2
                + (2*i*w + 2)*rm - 3*i*w - 3)*n
        + rm*(
            2*w**2*rm**4
            + 2*w*(2*w - 5*i)*rm**3
            - (15*i*w + lam - 2*spin + 13)*rm**2
            - (-6*w**2 + 10*i*w + lam - 3*spin + 10)*rm
            - 4*w**2 + 11*i*w + spin + 3
        )
    )

    epsilon = (
        rm**2*(rm + 1)*n**2
        - 2*(3*rm + i*w + 3)*rm**2*n
        + rm**2*(w**2*(rm**3 - rm**2 + rm - 1)
                 + 9*(rm + 1) + 6*i*w)
    )
    return alpha, beta, gamma, delta, epsilon


def reduce_five_to_four(N: int, omega: complex, ell: int = 2,
                        r_minus: float = 0.5, spin: int = 2):
    """First Gaussian reduction, Arbey et al. Eq. (38).

    Arrays are indexed from n=0 through N.  The n=0 boundary row is retained;
    reduction is applied for n>=1, where the preceding coefficients exist.
    """
    if N < 3:
        raise ValueError("N must be at least 3")
    if r_minus == 0:
        raise ValueError("At r_minus=0 the recurrence is already three-term; use reduce_four_to_three directly.")
    raw = [five_term_coefficients(n, omega, ell, r_minus, spin)
           for n in range(N + 1)]
    a, b, c, d, e = [np.array([row[k] for row in raw], dtype=complex)
                     for k in range(5)]
    ar, br, cr, dr = a.copy(), b.copy(), c.copy(), d.copy()
    for n in range(1, N + 1):
        if abs(dr[n - 1]) < 1e-30:
            raise ZeroDivisionError(f"First reduction: delta_bar[{n-1}] is near zero")
        factor = e[n] / dr[n - 1]
        br[n] -= ar[n - 1] * factor
        cr[n] -= br[n - 1] * factor
        dr[n] -= cr[n - 1] * factor
    return ar, br, cr, dr


def reduce_four_to_three(N: int, omega: complex, ell: int = 2,
                         r_minus: float = 0.5, spin: int = 2):
    """Second Gaussian reduction, Arbey et al. Eq. (40)."""
    if r_minus == 0:
        raw = [five_term_coefficients(n, omega, ell, r_minus, spin)
               for n in range(N + 1)]
        return tuple(np.array([row[k] for row in raw], dtype=complex) for k in range(3))
    a, b, c, d = reduce_five_to_four(N, omega, ell, r_minus, spin)
    aa, bb, cc = a.copy(), b.copy(), c.copy()
    for n in range(1, N + 1):
        if abs(cc[n - 1]) < 1e-30:
            raise ZeroDivisionError(f"Second reduction: gamma_barbar[{n-1}] is near zero")
        factor = d[n] / cc[n - 1]
        bb[n] -= aa[n - 1] * factor
        cc[n] -= bb[n - 1] * factor
    return aa, bb, cc


def continued_fraction_residual(omega: complex, N: int = 200, ell: int = 2,
                                r_minus: float = 0.5, spin: int = 2,
                                inversion: int = 0) -> complex:
    """Finite continued-fraction residual for the reduced three-term series.

    `inversion` moves the matching equation from n=0 to that index (Eq. 34).
    The tail is terminated by the standard finite backward recurrence; this
    is a numerical truncation, not an analytic tail approximation.
    """
    if not 0 <= inversion < N:
        raise ValueError("inversion must satisfy 0 <= inversion < N")
    a, b, c = reduce_four_to_three(N, omega, ell, r_minus, spin)
    # Backward evaluation of R_n = -gamma_n/(beta_n + alpha_n R_{n+1}).
    R = 0j
    for n in range(N, inversion, -1):
        denom = b[n] + a[n]*R
        if abs(denom) < 1e-30:
            raise ZeroDivisionError(f"Continued-fraction denominator near zero at n={n}")
        R = -c[n] / denom
    return b[inversion] + a[inversion]*R


def solve_testfield_qnm(N: int = 200, initial_guess: complex = 0.75-0.18j,
                        ell: int = 2, r_minus: float = 0.5, spin: int = 2,
                        inversion: int = 0, tol: float = 1e-11):
    """Solve for a test-field BCL QNM using a complex root search."""
    def objective(z):
        w = complex(z[0], z[1])
        try:
            value = continued_fraction_residual(w, N, ell, r_minus, spin, inversion)
        except (ZeroDivisionError, FloatingPointError, OverflowError):
            return np.array([1e100, 1e100])
        if not np.isfinite(value.real) or not np.isfinite(value.imag):
            return np.array([1e100, 1e100])
        return np.array([value.real, value.imag])

    result = root(objective, [complex(initial_guess).real,
                              complex(initial_guess).imag], tol=tol)
    omega = complex(result.x[0], result.x[1])
    residual = abs(continued_fraction_residual(
        omega, N, ell, r_minus, spin, inversion))
    return {
        "omega": omega,
        "success": bool(result.success and np.isfinite(residual)),
        "residual": float(residual),
        "message": str(result.message),
        "N": N,
        "ell": ell,
        "r_minus": r_minus,
        "spin": spin,
        "inversion": inversion,
    }


if __name__ == "__main__":
    # Schwarzschild-limit coefficient check against Arbey et al. Eq. (28).
    w = 0.7473433688360837 - 0.1779246313778714j
    rho = -1j*w
    ell = 2
    n = 3
    alpha, beta, gamma, delta, epsilon = five_term_coefficients(
        n, w, ell=ell, r_minus=0.0, spin=2)
    lam = ell*(ell+1)
    expected = (
        n**2 + (2*rho + 2)*n + 2*rho + 1,
        -(2*n**2 + (8*rho + 2)*n + 8*rho**2 + 4*rho + lam - 2**2 + 1),
        n**2 + 4*rho*n + 4*rho**2 - 2**2,
    )
    print("Schwarzschild coefficient differences:")
    print("alpha:", abs(alpha-expected[0]))
    print("beta: ", abs(beta-expected[1]))
    print("gamma:", abs(gamma-expected[2]))
    print("delta:", abs(delta), "epsilon:", abs(epsilon))
