
import numpy as np
import pytest

from src.geometry import (
    schwarzschild_f,
    bcl_f,
    physical_speed,
    physical_tortoise_derivative,
    schwarzschild_tortoise_derivative
)


def test_schwarzschild_metric():
    assert schwarzschild_f(2.0) == pytest.approx(0.5)


def test_bcl_metric():
    expected = (1.0 - 1.0 / 2.0) * (1.0 + 0.5 / 2.0)

    assert bcl_f(2.0, 1.0, 0.5) == pytest.approx(expected)


def test_bcl_schwarzschild_limit():
    radii = np.linspace(1.1, 20.0, 100)

    schwarzschild = schwarzschild_f(radii)

    bcl = bcl_f(radii, 1.0, 0.0)

    assert np.allclose(schwarzschild, bcl, atol=1e-12)


def test_physical_speed_schwarzschild_limit():
    radii = np.linspace(1.1, 20.0, 100)

    speed = physical_speed(radii, 1.0, 0.0)

    assert np.allclose(speed, 1.0, atol=1e-12)


def test_physical_tortoise_schwarzschild_limit():
    radii = np.linspace(1.1, 20.0, 100)

    physical = physical_tortoise_derivative(
        radii, 1.0, 0.0
    )

    ordinary = schwarzschild_tortoise_derivative(
        radii, 1.0
    )

    assert np.allclose(physical, ordinary, atol=1e-12)


def test_invalid_radius():
    with pytest.raises(ValueError):
        schwarzschild_f(0.0)

    with pytest.raises(ValueError):
        bcl_f(-1.0)
