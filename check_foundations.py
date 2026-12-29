
import numpy as np

from src.geometry import (
    schwarzschild_f,
    bcl_f,
    physical_speed
)

from src.potentials import (
    regge_wheeler_potential,
    physical_bcl_potential,
    testfield_bcl_potential as bcl_testfield_potential
)


print("\n========== GEOMETRY CHECKS ==========")

print("Schwarzschild f(2):",
      schwarzschild_f(2.0))

print("BCL f(2):",
      bcl_f(2.0, 1.0, 0.5))

print("Physical speed at r=2:",
      physical_speed(2.0, 1.0, 0.5))


print("\n========== POTENTIAL CHECKS ==========")

print("Regge-Wheeler V(2):",
      regge_wheeler_potential(2.0))

print("Physical BCL V(2), Schwarzschild limit:",
      physical_bcl_potential(2.0, 1.0, 0.0))

print("Test-field BCL V(2), Schwarzschild limit:",
      bcl_testfield_potential(2.0, 1.0, 0.0))


print("\n========== SCHWARZSCHILD LIMIT ==========")

radii = np.linspace(1.1, 20.0, 1000)

rw = regge_wheeler_potential(radii)

physical = physical_bcl_potential(
    radii, 1.0, 0.0
)

testfield = bcl_testfield_potential(
    radii, 1.0, 0.0
)

print("Physical maximum difference:",
      np.max(np.abs(rw - physical)))

print("Test-field maximum difference:",
      np.max(np.abs(rw - testfield)))

print("\nAll numerical checks completed.")
