"""
Physical axial BCL QNM convergence study.

Run from the project root:
    python -m src.bcl_convergence

Writes results/convergence/bcl_physical_convergence.csv
"""

import csv
import time
from pathlib import Path

from src.matrix_cf import solve_bcl_qnm, matrix_cf_residual

REFERENCE_FREQUENCY = 0.84371827443 - 0.19722719264j
TRUNCATIONS = [50, 100, 200, 400, 800]


def run_convergence(
    truncations=TRUNCATIONS,
    initial_guess=0.84 - 0.20j,
    ell=2,
    r_plus=1.0,
    r_minus=0.5,
):
    rows = []
    previous_frequency = None

    for N in truncations:
        guess = previous_frequency if previous_frequency is not None else initial_guess
        start = time.perf_counter()

        try:
            omega, solution = solve_bcl_qnm(
                N=N,
                initial_guess=guess,
                ell=ell,
                r_plus=r_plus,
                r_minus=r_minus,
            )
            elapsed = time.perf_counter() - start

            try:
                residual = abs(matrix_cf_residual(
                    omega, N=N, ell=ell, r_plus=r_plus, r_minus=r_minus
                ))
            except Exception:
                residual = float("nan")

            reference_error = abs(omega - REFERENCE_FREQUENCY)
            successive_delta = (
                abs(omega - previous_frequency)
                if previous_frequency is not None else float("nan")
            )

            row = {
                "N": N,
                "omega_real": omega.real,
                "omega_imag": omega.imag,
                "residual": residual,
                "reference_error": reference_error,
                "successive_delta": successive_delta,
                "solver_success": bool(solution.success),
                "solver_message": str(solution.message),
                "runtime_seconds": elapsed,
            }
            rows.append(row)

            print(f"\nN = {N}")
            print(f"  omega            = {omega.real:.14f}{omega.imag:+.14f}j")
            print(f"  residual         = {residual:.6e}")
            print(f"  reference error  = {reference_error:.6e}")
            if previous_frequency is None:
                print("  successive delta = not available")
            else:
                print(f"  successive delta = {successive_delta:.6e}")
            print(f"  solver success   = {solution.success}")
            print(f"  runtime          = {elapsed:.3f} s")

            if solution.success and abs(omega) < float("inf"):
                previous_frequency = omega

        except Exception as exc:
            elapsed = time.perf_counter() - start
            print(f"\nN = {N}: FAILED ({type(exc).__name__}: {exc})")
            rows.append({
                "N": N,
                "omega_real": float("nan"),
                "omega_imag": float("nan"),
                "residual": float("nan"),
                "reference_error": float("nan"),
                "successive_delta": float("nan"),
                "solver_success": False,
                "solver_message": f"{type(exc).__name__}: {exc}",
                "runtime_seconds": elapsed,
            })

    return rows


def save_results(rows, output_path):
    output_path = Path(output_path)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    fields = [
        "N", "omega_real", "omega_imag", "residual",
        "reference_error", "successive_delta", "solver_success",
        "solver_message", "runtime_seconds",
    ]

    with output_path.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nSaved convergence results to: {output_path}")


def main():
    print("PHYSICAL BCL QNM CONVERGENCE")
    print("=" * 78)
    print(f"Reference frequency: {REFERENCE_FREQUENCY}")
    print("Parameters: ell=2, r_plus=1.0, r_minus=0.5")
    print(f"Truncations: {TRUNCATIONS}")

    rows = run_convergence()
    output_path = Path("results") / "convergence" / "bcl_physical_convergence.csv"
    save_results(rows, output_path)

    successful = [row for row in rows if row["solver_success"]]
    print("\nSUMMARY")
    print("-" * 78)
    print(f"Successful truncations: {len(successful)}/{len(rows)}")

    if successful:
        last = successful[-1]
        print(
            "Last successful frequency: "
            f"{last['omega_real']:.14f}{last['omega_imag']:+.14f}j"
        )
        print(f"Reference error: {last['reference_error']:.6e}")

    if len(successful) >= 2:
        delta = successful[-1]["successive_delta"]
        print(f"Last successive delta: {delta:.6e}")
        print("Convergence check (< 1e-6): "
              + ("PASSED" if delta < 1e-6 else "NOT YET PASSED"))


if __name__ == "__main__":
    main()
