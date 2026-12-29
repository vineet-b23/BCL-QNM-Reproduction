
import numpy as np
from scipy.optimize import root


def recurrence_coefficients(n, omega, ell=2, epsilon=3):
    """
    Leaver's three-term recurrence coefficients for Schwarzschild.

    Conventions:
        2M = r_plus = 1
        Time dependence: exp(-i * omega * t)
        rho = -i * omega

    epsilon = 3 for gravitational perturbations.
    """

    if not isinstance(n, (int, np.integer)) or n < 0:
        raise ValueError("n must be a non-negative integer.")

    if ell < 2:
        raise ValueError("Gravitational perturbations require ell >= 2.")

    omega = complex(omega)

    if not np.isfinite(omega.real) or not np.isfinite(omega.imag):
        raise ValueError("omega must be finite.")

    rho = -1j * omega

    alpha = (
        n**2
        + (2.0 * rho + 2.0) * n
        + 2.0 * rho
        + 1.0
    )

    beta = -(
        2.0 * n**2
        + (8.0 * rho + 2.0) * n
        + 8.0 * rho**2
        + 4.0 * rho
        + ell * (ell + 1)
        - epsilon
    )

    gamma = (
        n**2
        + 4.0 * rho * n
        + 4.0 * rho**2
        - epsilon
        - 1.0
    )

    return alpha, beta, gamma


def continued_fraction_residual(omega, N=200, ell=2, epsilon=3):
    """
    Evaluate the truncated Leaver continued-fraction residual.

    The continued fraction is evaluated backwards:

        D_N = beta_N

        D_n = beta_n - alpha_n * gamma_(n+1) / D_(n+1)

    The final residual is:

        F_N = beta_0 - alpha_0 * gamma_1 / D_1
    """

    if not isinstance(N, (int, np.integer)) or N < 1:
        raise ValueError("N must be a positive integer.")

    alpha_0, beta_0, _ = recurrence_coefficients(
        0, omega, ell, epsilon
    )

    # Initial finite-tail approximation.
    _, D, _ = recurrence_coefficients(
        N, omega, ell, epsilon
    )

    # Backward evaluation of the continued fraction.
    for n in range(N - 1, 0, -1):

        alpha_n, beta_n, _ = recurrence_coefficients(
            n, omega, ell, epsilon
        )

        _, _, gamma_next = recurrence_coefficients(
            n + 1, omega, ell, epsilon
        )

        if abs(D) < 1e-30:
            raise ZeroDivisionError(
                f"Continued-fraction denominator became too small at n={n}."
            )

        D = beta_n - (alpha_n * gamma_next / D)

    _, _, gamma_1 = recurrence_coefficients(
        1, omega, ell, epsilon
    )

    if abs(D) < 1e-30:
        raise ZeroDivisionError(
            "Final continued-fraction denominator became too small."
        )

    return beta_0 - (alpha_0 * gamma_1 / D)


def solve_schwarzschild_qnm(
    N=200,
    initial_guess=0.75 - 0.18j,
    ell=2
):
    """
    Find a Schwarzschild gravitational QNM using Leaver's method.

    Returns:
        omega: complex frequency
        solution: SciPy root solver result
    """

    def equations(x):
        omega = complex(x[0], x[1])

        residual = continued_fraction_residual(
            omega,
            N=N,
            ell=ell,
            epsilon=3
        )

        return [residual.real, residual.imag]

    guess = [
        complex(initial_guess).real,
        complex(initial_guess).imag
    ]

    solution = root(
        equations,
        guess,
        method="hybr",
        options={"xtol": 1e-11}
    )

    omega = complex(solution.x[0], solution.x[1])

    return omega, solution
