
import csv
from pathlib import Path

from src.testfield_cf import solve_testfield_qnm


def run_convergence():

    truncation_values = [50, 100, 200, 400, 800]

    ell = 2
    r_minus = 0.5
    spin = 2

    initial_guess = 0.85 - 0.25j

    results = []
    previous_frequency = None

    print("\nTEST-FIELD BCL QNM CONVERGENCE")
    print("=" * 95)
    print(f"Parameters: ell={ell}, spin={spin}, r_minus={r_minus}")
    print("-" * 95)

    for N in truncation_values:

        result = solve_testfield_qnm(
            N=N,
            initial_guess=initial_guess,
            ell=ell,
            r_minus=r_minus,
            spin=spin,
        )

        if not result["success"]:
            raise RuntimeError(
                f"Solver failed at N={N}: {result['message']}"
            )

        omega = complex(result["omega"])

        if previous_frequency is None:
            delta = None
        else:
            delta = abs(omega - previous_frequency)

        row = {
            "N": N,
            "omega_real": omega.real,
            "omega_imag": omega.imag,
            "residual": result["residual"],
            "successive_delta": delta,
            "success": result["success"],
            "ell": ell,
            "spin": spin,
            "r_minus": r_minus,
        }

        results.append(row)

        print(f"\nTruncation depth: {N}")
        print(f"Frequency:        {omega}")
        print(f"Residual:         {result['residual']:.6e}")

        if delta is not None:
            print(f"Successive delta: {delta:.6e}")
        else:
            print("Successive delta: Not available")

        previous_frequency = omega

    output_dir = Path("results/convergence")
    output_dir.mkdir(parents=True, exist_ok=True)

    output_file = output_dir / "testfield_convergence.csv"

    with output_file.open("w", newline="") as file:
        writer = csv.DictWriter(
            file,
            fieldnames=results[0].keys(),
        )
        writer.writeheader()
        writer.writerows(results)

    print("\n" + "=" * 95)
    print("CONVERGENCE VALIDATION COMPLETE")
    print("Results saved to:", output_file)


if __name__ == "__main__":
    run_convergence()
