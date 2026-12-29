
import numpy as np
import pytest

from src.potentials import (
    regge_wheeler_potential,
    physical_bcl_potential,
    testfield_bcl_potential as bcl_testfield_potential
)


def test_regge_wheeler_known_value():
    value = regge_wheeler_potential(
        2.0, ell=2, r_plus=1.0
    )

    assert value == pytest.approx(0.5625, abs=1e-12)


def test_physical_bcl_known_schwarzschild_limit():
    value = physical_bcl_potential(
        2.0,
        r_plus=1.0,
        r_minus=0.0,
        ell=2
    )

    assert value == pytest.approx(0.5625, abs=1e-12)


def test_physical_bcl_schwarzschild_limit():
    radii = np.linspace(1.1, 20.0, 500)

    reference = regge_wheeler_potential(radii)

    physical = physical_bcl_potential(
        radii,
        r_plus=1.0,
        r_minus=0.0,
        ell=2
    )

    assert np.allclose(reference, physical, atol=1e-12)


def test_testfield_bcl_known_schwarzschild_limit():
    value = bcl_testfield_potential(
        2.0,
        r_plus=1.0,
        r_minus=0.0,
        ell=2
    )

    assert value == pytest.approx(0.5625, abs=1e-12)


def test_testfield_bcl_schwarzschild_limit():
    radii = np.linspace(1.1, 20.0, 500)

    reference = regge_wheeler_potential(radii)

    testfield = bcl_testfield_potential(
        radii,
        r_plus=1.0,
        r_minus=0.0,
        ell=2
    )

    assert np.allclose(reference, testfield, atol=1e-12)


def test_potential_array_output():
    radii = np.linspace(1.1, 20.0, 100)

    values = physical_bcl_potential(radii)

    assert values.shape == radii.shape
    assert np.all(np.isfinite(values))


def test_invalid_radius():
    with pytest.raises(ValueError):
        regge_wheeler_potential(0.0)

    with pytest.raises(ValueError):
        physical_bcl_potential(-1.0)

    with pytest.raises(ValueError):
        bcl_testfield_potential(0.0)
