
import pytest

from src.leaver import (
    recurrence_coefficients,
    continued_fraction_residual,
    solve_schwarzschild_qnm
)


def test_recurrence_coefficients_are_finite():
    alpha, beta, gamma = recurrence_coefficients(
        5,
        0.7473 - 0.1779j
    )

    assert abs(alpha) < float("inf")
    assert abs(beta) < float("inf")
    assert abs(gamma) < float("inf")


def test_continued_fraction_residual_is_finite():
    residual = continued_fraction_residual(
        0.7473 - 0.1779j,
        N=100
    )

    assert abs(residual) < float("inf")


def test_schwarzschild_fundamental_qnm():
    omega, solution = solve_schwarzschild_qnm(
        N=200,
        initial_guess=0.75 - 0.18j,
        ell=2
    )

    reference = 0.747344 - 0.177924j

    assert solution.success
    assert abs(omega - reference) < 1e-5
    assert omega.imag < 0
