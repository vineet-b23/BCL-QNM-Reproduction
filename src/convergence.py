
import csv
import time
from pathlib import Path

from src.leaver import (
    solve_schwarzschild_qnm,
    continued_fraction_residual
)


TRUNCATION_DEPTHS = [50, 100, 200, 400, 800]

INITIAL_GUESS = 0.75 - 0.18j

REFERENCE_FREQUENCY = 0.747344 - 0.177924j


def run_schwarzschild_convergence():

    results = []
    previous_frequency = INITIAL_GUESS

    print("\nSCHWARZSCHILD QNM CONVERGENCE")
    print("=" * 85)

    for N in TRUNCATION_DEPTHS:

        start_time = time.perf_counter()

        omega, solution = solve_schwarzschild_qnm(
            N=N,
            initial_guess=previous_frequency,
            ell=2
        )

        runtime = time.perf_counter() - start_time

        residual = continued_fraction_residual(
            omega,
            N=N,
            ell=2,
            epsilon=3
        )

        residual_norm = abs(residual)

        if results:
            delta = abs(omega - results[-1]["frequency"])
        else:
            delta = None

        reference_error = abs(omega - REFERENCE_FREQUENCY)

        result = {
            "N": N,
            "frequency": omega,
            "real": omega.real,
            "imag": omega.imag,
            "residual": residual_norm,
            "delta": delta,
            "reference_error": reference_error,
            "success": solution.success,
            "runtime": runtime
        }

        results.append(result)

        print(f"\nTruncation depth: N = {N}")
        print(f"Frequency:        {omega}")
        print(f"Residual:         {residual_norm:.6e}")
        print(f"Reference error:  {reference_error:.6e}")

        if delta is not None:
            print(f"Successive delta: {delta:.6e}")
        else:
            print("Successive delta: Not available")

        print(f"Solver success:   {solution.success}")
        print(f"Runtime:          {runtime:.4f} seconds")

        if not solution.success:
            print("WARNING: Root solver did not report convergence.")

        previous_frequency = omega

    # Save results to CSV.
    output_directory = Path("results/convergence")
    output_directory.mkdir(parents=True, exist_ok=True)

    output_file = output_directory / "schwarzschild_convergence.csv"

    with output_file.open("w", newline="") as file:

        writer = csv.writer(file)

        writer.writerow([
            "N",
            "omega_real",
            "omega_imag",
            "residual",
            "successive_delta",
            "reference_error",
            "solver_success",
            "runtime_seconds"
        ])

        for result in results:

            writer.writerow([
                result["N"],
                result["real"],
                result["imag"],
                result["residual"],
                result["delta"],
                result["reference_error"],
                result["success"],
                result["runtime"]
            ])

    print("\n" + "=" * 85)
    print(f"Results saved to: {output_file}")

    # Final convergence assessment.
    final_delta = results[-1]["delta"]

    print("\nFINAL ASSESSMENT")

    if final_delta is not None and final_delta < 1e-6:
        print("PASS: Final successive frequency difference is below 1e-6.")
    else:
        print("NOT YET PASSED: Final successive difference is >= 1e-6.")

    if results[-1]["reference_error"] < 1e-5:
        print("PASS: Final frequency is within 1e-5 of the reference.")
    else:
        print("NOT YET PASSED: Final frequency differs from the reference by >= 1e-5.")

    if all(result["success"] for result in results):
        print("PASS: All root solver runs reported convergence.")
    else:
        print("WARNING: At least one root solver run did not converge.")

    return results


if __name__ == "__main__":
    run_schwarzschild_convergence()
