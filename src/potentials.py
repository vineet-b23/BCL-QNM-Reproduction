
import numpy as np

from src.geometry import bcl_f


def regge_wheeler_potential(
    r,
    ell=2,
    r_plus=1.0
):
    """
    Schwarzschild axial gravitational Regge-Wheeler potential.

    V_RW = (1 - r_plus/r) *
           [ell(ell+1)/r^2 - 3*r_plus/r^3]
    """
    r = np.asarray(r, dtype=float)

    if np.any(r <= 0):
        raise ValueError("Radius must be positive.")

    if ell < 2:
        raise ValueError("Gravitational modes require ell >= 2.")

    f = 1.0 - r_plus / r

    return f * (
        ell * (ell + 1) / r**2
        - 3.0 * r_plus / r**3
    )


def physical_bcl_potential(
    r,
    r_plus=1.0,
    r_minus=0.5,
    ell=2
):
    """
    Physical axial BCL gravitational potential.

    Uses the polynomial coefficients given in the
    reproduction workflow (Appendix C formulation).
    """
    r = np.asarray(r, dtype=float)

    if np.any(r <= 0):
        raise ValueError("Radius must be positive.")

    if r_plus <= 0 or r_minus < 0:
        raise ValueError("Require r_plus > 0 and r_minus >= 0.")

    if ell < 2:
        raise ValueError("Gravitational modes require ell >= 2.")

    lam = ell * (ell + 1) / 2.0 - 1.0

    rp = r_plus
    rm = r_minus

    # Polynomial coefficients
    p0 = rp**3 * rm**3 * (16.0 * lam - 5.0)

    p1 = 3.0 * rp**2 * rm**2 * (rm - rp)

    p2 = 6.0 * rp**2 * rm**2 * (4.0 * lam - 1.0)

    p3 = 4.0 * rp * rm * (rm - rp)

    p4 = 3.0 * rp * rm * (4.0 * lam - 1.0)

    p5 = 3.0 * (rm - rp)

    p6 = 2.0 * (lam + 1.0)

    # Evaluate polynomial using Horner's method
    polynomial = (
        ((((((p6 * r + p5) * r + p4) * r + p3)
            * r + p2) * r + p1) * r + p0)
    )

    denominator = (
        r**4 * (r**2 + 2.0 * rp * rm)**3
    )

    return (
        (r - rp) * (r + rm)
        * polynomial / denominator
    )


def testfield_bcl_potential(
    r,
    r_plus=1.0,
    r_minus=0.5,
    ell=2
):
    """
    Spin-2 test-field BCL effective potential.

    This is the approximation described in the
    reproduction workflow.
    """
    r = np.asarray(r, dtype=float)

    if np.any(r <= 0):
        raise ValueError("Radius must be positive.")

    if r_plus <= 0 or r_minus < 0:
        raise ValueError("Require r_plus > 0 and r_minus >= 0.")

    if ell < 2:
        raise ValueError("Spin-2 gravitational modes require ell >= 2.")

    f = bcl_f(r, r_plus, r_minus)

    return f * (
        ell * (ell + 1) / r**2
        - 3.0 * (r_plus - r_minus) / r**3
        - 4.0 * r_plus * r_minus / r**4
    )
