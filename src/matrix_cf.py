"""
Matrix continued-fraction solver for physical axial BCL quasinormal modes.

Implementation follows Roussille, Langlois & Noui (2024):
- Five-term recurrence: Eq. (4.7), Appendix A.
- Five-to-three-term Gaussian reduction: Appendix B, Eqs. (B6)-(B8).
- Matrix continued fraction: Eqs. (2.27)-(2.34).

Conventions:
    time dependence exp(-i omega t)
    lambda = ell*(ell+1)/2 - 1
    r_plus = 1 sets the frequency scale when using the paper's tabulated value.
"""

import numpy as np
from scipy.optimize import root


def horizon_scale(r_plus=1.0, r_minus=0.5):
    """Return r_0 defined in Eq. (4.3)."""
    rp = float(r_plus)
    rm = float(r_minus)
    if rp <= 0.0 or rm < 0.0:
        raise ValueError("Require r_plus > 0 and r_minus >= 0.")
    return rp * np.sqrt(rp * (rp + 2.0 * rm)) / (rp + rm)


def five_term_coefficients(
    n,
    omega,
    ell=2,
    r_plus=1.0,
    r_minus=0.5,
):
    """
    Return (alpha_n, beta_n, gamma_n, delta_n, epsilon_n).

    These are the 2x2 matrices printed in Appendix A, page 19,
    of Roussille et al. (2024). The scalar auxiliary quantities
    beta_22, gamma_22 and delta_22 are included explicitly below.
    """
    if not isinstance(n, (int, np.integer)) or n < 0:
        raise ValueError("n must be a non-negative integer.")
    if not isinstance(ell, (int, np.integer)) or ell < 2:
        raise ValueError("ell must be an integer >= 2.")

    rp = float(r_plus)
    rm = float(r_minus)
    w = complex(omega)

    if rp <= 0.0 or rm < 0.0:
        raise ValueError("Require r_plus > 0 and r_minus >= 0.")
    if not np.isfinite(w.real) or not np.isfinite(w.imag):
        raise ValueError("omega must be finite.")
    if abs(w) == 0.0:
        raise ValueError("omega must be nonzero; coefficients contain 1/omega.")

    lam = ell * (ell + 1) / 2.0 - 1.0
    r0 = horizon_scale(rp, rm)

    alpha = np.array(
        [
            [
                (n + 1.0 - 1j * r0 * w) / rp,
                1j * w,
            ],
            [
                1j * rp * (2.0 * rm + rp) * w,
                (rp + rm) ** 2 * (n + 1.0 - 1j * r0 * w) / rp,
            ],
        ],
        dtype=complex,
    )

    beta_22 = ((rp + rm) / rp) * (
        -2.0 * n * (2.0 * rm + rp)
        + rp
        + 1j
        * w
        * (
            2.0 * rp**2
            + rp * (2.0 * r0 + rm)
            + rm * (4.0 * r0 - rm)
        )
    )

    beta = np.array(
        [
            [
                (-2.0 * n - 1.0 + 1j * w * (2.0 * rp + 2.0 * r0 - rm))
                / rp,
                -2j * lam * (rp + rm) / (rp**3 * w),
            ],
            [
                -4j * rp * rm * w,
                beta_22,
            ],
        ],
        dtype=complex,
    )

    gamma_22 = (
        3j * rm**3 * w / rp
        + (rm**2 / rp)
        * (6.0 * (n - 1.0) - 1j * w * (rp + 6.0 * r0))
        + rm * (6.0 * n - 8.0 - 1j * w * (5.0 * rp + 6.0 * r0))
        + rp * (n - 2.0 - 1j * w * (rp + r0))
    )

    gamma = np.array(
        [
            [
                (n - 1j * w * (rp + r0 - rm)) / rp,
                2j * lam * (2.0 * rp + 3.0 * rm) / (rp**3 * w),
            ],
            [
                2j * rp * rm * w,
                gamma_22,
            ],
        ],
        dtype=complex,
    )

    delta_22 = (rm / rp) * (
        -2.0 * n * (rp + 2.0 * rm)
        + 5.0 * rp
        + 8.0 * rm
        + 1j
        * w
        * (
            -3.0 * rm**2
            + 2.0 * rp * (r0 + rp)
            + 2.0 * rm * (2.0 * r0 + rp)
        )
    )

    delta = np.array(
        [
            [
                0.0,
                -2j * lam * (rp + 3.0 * rm) / (rp**3 * w),
            ],
            [
                0.0,
                delta_22,
            ],
        ],
        dtype=complex,
    )

    epsilon = np.array(
        [
            [
                0.0,
                2j * lam * rm / (rp**3 * w),
            ],
            [
                0.0,
                (rm**2 / rp)
                * (n - 3.0 - 1j * w * (rp + r0 - rm)),
            ],
        ],
        dtype=complex,
    )

    return alpha, beta, gamma, delta, epsilon


def reduce_five_to_three(
    N,
    omega,
    ell=2,
    r_plus=1.0,
    r_minus=0.5,
):
    """
    Reduce the five-term recurrence to a three-term recurrence.

    The returned lists contain the reduced matrices at indices 0..N:
        alpha_tilde[n], beta_tilde[n], gamma_tilde[n].

    Initial conditions:
        alpha~_0 = alpha_0, beta~_0 = beta_0, gamma~_0 = 0
        alpha~_1 = alpha_1, beta~_1 = beta_1, gamma~_1 = gamma_1

    The n=2 step is handled separately. For n >= 3, the recursion
    is Appendix B, Eqs. (B6)-(B8).
    """
    if not isinstance(N, (int, np.integer)) or N < 2:
        raise ValueError("N must be an integer >= 2.")

    coeffs = [
        five_term_coefficients(
            n, omega, ell=ell, r_plus=r_plus, r_minus=r_minus
        )
        for n in range(N + 1)
    ]
    alpha, beta, gamma, delta, epsilon = zip(*coeffs)

    alpha_tilde = [None] * (N + 1)
    beta_tilde = [None] * (N + 1)
    gamma_tilde = [None] * (N + 1)

    alpha_tilde[0] = alpha[0]
    beta_tilde[0] = beta[0]
    gamma_tilde[0] = np.zeros((2, 2), dtype=complex)

    alpha_tilde[1] = alpha[1]
    beta_tilde[1] = beta[1]
    gamma_tilde[1] = gamma[1]

    # n = 2: eliminate Y_0 using the n = 1 three-term relation.
    try:
        gamma1_inv_alpha1 = np.linalg.solve(gamma_tilde[1], alpha_tilde[1])
        gamma1_inv_beta1 = np.linalg.solve(gamma_tilde[1], beta_tilde[1])
    except np.linalg.LinAlgError as exc:
        raise np.linalg.LinAlgError(
            "gamma_tilde[1] is singular during the n=2 reduction."
        ) from exc

    alpha_tilde[2] = alpha[2]
    beta_tilde[2] = beta[2] - delta[2] @ gamma1_inv_alpha1
    gamma_tilde[2] = gamma[2] - delta[2] @ gamma1_inv_beta1

    # n >= 3: Appendix B, Eqs. (B6)-(B8).
    for n in range(3, N + 1):
        try:
            g_nm2_inv_b_nm2 = np.linalg.solve(
                gamma_tilde[n - 2], beta_tilde[n - 2]
            )
            g_nm2_inv_a_nm2 = np.linalg.solve(
                gamma_tilde[n - 2], alpha_tilde[n - 2]
            )
            g_nm1_inv_a_nm1 = np.linalg.solve(
                gamma_tilde[n - 1], alpha_tilde[n - 1]
            )
            g_nm1_inv_b_nm1 = np.linalg.solve(
                gamma_tilde[n - 1], beta_tilde[n - 1]
            )
        except np.linalg.LinAlgError as exc:
            raise np.linalg.LinAlgError(
                f"Singular reduced gamma matrix during reduction at n={n}."
            ) from exc

        correction = delta[n] - epsilon[n] @ g_nm2_inv_b_nm2

        alpha_tilde[n] = alpha[n]
        beta_tilde[n] = beta[n] - correction @ g_nm1_inv_a_nm1
        gamma_tilde[n] = (
            gamma[n]
            - epsilon[n] @ g_nm2_inv_a_nm2
            - correction @ g_nm1_inv_b_nm1
        )

    return alpha_tilde, beta_tilde, gamma_tilde


def matrix_cf_residual(
    omega,
    N=100,
    ell=2,
    r_plus=1.0,
    r_minus=0.5,
):
    """
    Return the complex determinant residual for the matrix CF equation.

    Backward recurrence (paper Eq. 2.29):
        R_(n-1) = -(beta~_n + alpha~_n R_n)^(-1) gamma~_n

    The finite truncation is R_N = 0 (paper Eq. 2.34).
    The root condition is det(alpha~_0 R_0 + beta~_0) = 0,
    corresponding to Eq. (2.33).
    """
    alpha_tilde, beta_tilde, gamma_tilde = reduce_five_to_three(
        N,
        omega,
        ell=ell,
        r_plus=r_plus,
        r_minus=r_minus,
    )

    R = np.zeros((2, 2), dtype=complex)

    for n in range(N, 0, -1):
        matrix = beta_tilde[n] + alpha_tilde[n] @ R
        try:
            R = -np.linalg.solve(matrix, gamma_tilde[n])
        except np.linalg.LinAlgError as exc:
            raise np.linalg.LinAlgError(
                f"Singular matrix in continued-fraction backward step n={n}."
            ) from exc

    root_matrix = alpha_tilde[0] @ R + beta_tilde[0]
    return np.linalg.det(root_matrix)


def solve_bcl_qnm(
    N=100,
    initial_guess=0.84 - 0.20j,
    ell=2,
    r_plus=1.0,
    r_minus=0.5,
):
    """
    Solve for a BCL axial QNM using the matrix continued-fraction method.

    Returns:
        omega: complex root
        solution: scipy.optimize OptimizeResult
    """
    def equations(x):
        omega = complex(x[0], x[1])
        residual = matrix_cf_residual(
            omega,
            N=N,
            ell=ell,
            r_plus=r_plus,
            r_minus=r_minus,
        )
        return [residual.real, residual.imag]

    guess = complex(initial_guess)
    solution = root(
        equations,
        [guess.real, guess.imag],
        method="hybr",
        options={"xtol": 1e-10},
    )
    omega = complex(solution.x[0], solution.x[1])
    return omega, solution
