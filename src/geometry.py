
import numpy as np


def schwarzschild_f(r, r_plus=1.0):
    """
    Schwarzschild metric function.

    f(r) = 1 - r_plus/r
    """
    r = np.asarray(r, dtype=float)

    if np.any(r <= 0):
        raise ValueError("Radius must be positive.")

    if r_plus <= 0:
        raise ValueError("r_plus must be positive.")

    return 1.0 - r_plus / r


def bcl_f(r, r_plus=1.0, r_minus=0.0):
    """
    Bronnikov-Chernicoff-Lagos (BCL) metric function.

    f(r) = (1 - r_plus/r)(1 + r_minus/r)
    """
    r = np.asarray(r, dtype=float)

    if np.any(r <= 0):
        raise ValueError("Radius must be positive.")

    if r_plus <= 0 or r_minus < 0:
        raise ValueError("Require r_plus > 0 and r_minus >= 0.")

    return (
        (1.0 - r_plus / r)
        * (1.0 + r_minus / r)
    )


def physical_speed(r, r_plus=1.0, r_minus=0.5):
    """
    Physical propagation speed for axial BCL perturbations.

    c(r) = r / sqrt(r^2 + 2*r_plus*r_minus)
    """
    r = np.asarray(r, dtype=float)

    if np.any(r <= 0):
        raise ValueError("Radius must be positive.")

    if r_plus <= 0 or r_minus < 0:
        raise ValueError("Require r_plus > 0 and r_minus >= 0.")

    return r / np.sqrt(
        r**2 + 2.0 * r_plus * r_minus
    )


def physical_tortoise_derivative(
    r,
    r_plus=1.0,
    r_minus=0.5
):
    """
    Derivative of the physical BCL tortoise coordinate.

    d(x_tilde)/dr = 1 / (f(r)*c(r))
    """
    f = bcl_f(r, r_plus, r_minus)

    c = physical_speed(r, r_plus, r_minus)

    return 1.0 / (f * c)


def schwarzschild_tortoise_derivative(r, r_plus=1.0):
    """
    Ordinary Schwarzschild tortoise-coordinate derivative.

    dr_star/dr = 1/f(r)
    """
    f = schwarzschild_f(r, r_plus)

    return 1.0 / f
