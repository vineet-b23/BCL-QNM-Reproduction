
import csv
from pathlib import Path

from src.matrix_cf import solve_bcl_qnm, matrix_cf_residual
from src.testfield_cf import solve_testfield_qnm


def relative_error(numerator, denominator):
    if abs(denominator) < 1e-14:
        return float("nan")
    return abs(numerator) / abs(denominator)


def run_comparison():

    r_minus_values = [0.1, 0.2, 0.3, 0.4, 0.5]

    ell = 2
    r_plus = 1.0

    N_physical = 200
    N_testfield = 200

    physical_guess = 0.78 - 0.18j
    testfield_guess = 0.78 - 0.19j

    results = []

    print("\nPHYSICAL vs TEST-FIELD BCL QNM COMPARISON")
    print("=" * 105)
    print(
        f"{'r_minus':>8} | {'Physical frequency':>29} | "
        f"{'Test-field frequency':>29} | {'Magnitude error':>15}"
    )
    print("-" * 105)

    for r_minus in r_minus_values:

        # Physical solver returns (frequency, solver_status).
        omega_phys, physical_status = solve_bcl_qnm(
            N=N_physical,
            initial_guess=physical_guess,
            ell=ell,
            r_plus=r_plus,
            r_minus=r_minus,
        )

        # Test-field solver returns a dictionary.
        testfield = solve_testfield_qnm(
            N=N_testfield,
            initial_guess=testfield_guess,
            ell=ell,
            r_minus=r_minus,
        )

        if not physical_status.success:
            raise RuntimeError(
                f"Physical solver failed at r_minus={r_minus}: "
                f"{physical_status.message}"
            )

        if not testfield["success"]:
            raise RuntimeError(
                f"Test-field solver failed at r_minus={r_minus}: "
                f"{testfield['message']}"
            )

        omega_phys = complex(omega_phys)
        omega_test = complex(testfield["omega"])

        # Calculate physical solver residual separately.
        physical_residual = abs(
            matrix_cf_residual(
                omega_phys,
                N=N_physical,
                ell=ell,
                r_plus=r_plus,
                r_minus=r_minus,
            )
        )

        testfield_residual = testfield["residual"]

        difference = omega_test - omega_phys

        eps_R = relative_error(
            omega_test.real - omega_phys.real,
            omega_phys.real,
        )

        eps_I = relative_error(
            omega_test.imag - omega_phys.imag,
            omega_phys.imag,
        )

        eps_complex = relative_error(
            difference,
            omega_phys,
        )

        eps_magnitude = relative_error(
            abs(omega_test) - abs(omega_phys),
            abs(omega_phys),
        )

        row = {
            "r_minus": r_minus,
            "omega_phys_real": omega_phys.real,
            "omega_phys_imag": omega_phys.imag,
            "omega_test_real": omega_test.real,
            "omega_test_imag": omega_test.imag,
            "delta_omega_real": difference.real,
            "delta_omega_imag": difference.imag,
            "epsilon_R": eps_R,
            "epsilon_I": eps_I,
            "epsilon_complex": eps_complex,
            "epsilon_magnitude": eps_magnitude,
            "physical_residual": physical_residual,
            "testfield_residual": testfield_residual,
        }

        results.append(row)

        # Continue tracking the fundamental mode.
        physical_guess = omega_phys
        testfield_guess = omega_test

        print(
            f"{r_minus:8.2f} | "
            f"{omega_phys.real:+.9f}{omega_phys.imag:+.9f}j | "
            f"{omega_test.real:+.9f}{omega_test.imag:+.9f}j | "
            f"{100 * eps_magnitude:14.6f}%"
        )

    output_dir = Path("results/frequencies")
    output_dir.mkdir(parents=True, exist_ok=True)

    output_file = output_dir / "physical_vs_testfield.csv"

    with output_file.open("w", newline="") as file:
        writer = csv.DictWriter(
            file,
            fieldnames=results[0].keys(),
        )
        writer.writeheader()
        writer.writerows(results)

    print("\n" + "=" * 105)
    print("RELATIVE ERROR SUMMARY")
    print("-" * 105)

    for row in results:
        print(
            f"r_minus={row['r_minus']:.1f} | "
            f"epsilon_R={100 * row['epsilon_R']:.4f}% | "
            f"epsilon_I={100 * row['epsilon_I']:.4f}% | "
            f"epsilon_complex={100 * row['epsilon_complex']:.4f}% | "
            f"epsilon_magnitude={100 * row['epsilon_magnitude']:.4f}%"
        )

    print("\nCSV saved to:", output_file)


if __name__ == "__main__":
    run_comparison()
