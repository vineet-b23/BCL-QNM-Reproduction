"""
Higher-overtone validation for the physical BCL matrix-CF solver.

Run from the project root:
    python -m src.bcl_overtone_validation

Checks n=1 and n=2 against Roussille et al., Table IV.
"""

import csv
import time
from pathlib import Path

from src.matrix_cf import solve_bcl_qnm, matrix_cf_residual

REFERENCES = {
    1: 0.79426238123 - 0.60753311430j,
    2: 0.72085805503 - 1.05986135470j,
}
SEEDS = {
    1: [0.80 - 0.58j, 0.78 - 0.64j],
    2: [0.73 - 1.02j, 0.70 - 1.10j],
}
TRUNCATIONS = [100, 200, 400, 800]


def run():
    rows = []
    print("PHYSICAL BCL HIGHER-OVERTONE VALIDATION")
    print("=" * 82)
    print("Parameters: ell=2, r_plus=1.0, r_minus=0.5")

    for overtone, reference in REFERENCES.items():
        print(f"\nOVERTONE n={overtone}")
        print(f"Reference: {reference.real:.11f}{reference.imag:+.11f}j")

        for seed_number, seed in enumerate(SEEDS[overtone], start=1):
            print(f"\nSeed {seed_number}: {seed}")

            for N in TRUNCATIONS:
                start = time.perf_counter()
                try:
                    omega, solution = solve_bcl_qnm(
                        N=N,
                        initial_guess=seed,
                        ell=2,
                        r_plus=1.0,
                        r_minus=0.5,
                    )
                    runtime = time.perf_counter() - start
                    residual = abs(matrix_cf_residual(
                        omega, N=N, ell=2, r_plus=1.0, r_minus=0.5
                    ))
                    error = abs(omega - reference)

                    row = {
                        "overtone": overtone,
                        "seed_number": seed_number,
                        "N": N,
                        "seed_real": complex(seed).real,
                        "seed_imag": complex(seed).imag,
                        "omega_real": omega.real,
                        "omega_imag": omega.imag,
                        "residual": residual,
                        "reference_error": error,
                        "solver_success": bool(solution.success),
                        "solver_message": str(solution.message),
                        "runtime_seconds": runtime,
                    }
                    rows.append(row)

                    print(
                        f"  N={N:>3}: {omega.real:.12f}"
                        f"{omega.imag:+.12f}j | residual={residual:.2e}"
                        f" | error={error:.2e} | success={solution.success}"
                        f" | {runtime:.3f}s"
                    )
                except Exception as exc:
                    runtime = time.perf_counter() - start
                    print(f"  N={N:>3}: FAILED: {type(exc).__name__}: {exc}")
                    rows.append({
                        "overtone": overtone,
                        "seed_number": seed_number,
                        "N": N,
                        "seed_real": complex(seed).real,
                        "seed_imag": complex(seed).imag,
                        "omega_real": float("nan"),
                        "omega_imag": float("nan"),
                        "residual": float("nan"),
                        "reference_error": float("nan"),
                        "solver_success": False,
                        "solver_message": f"{type(exc).__name__}: {exc}",
                        "runtime_seconds": runtime,
                    })

    return rows


def main():
    rows = run()
    output = Path("results") / "convergence" / "bcl_overtone_validation.csv"
    output.parent.mkdir(parents=True, exist_ok=True)

    fields = [
        "overtone", "seed_number", "N", "seed_real", "seed_imag",
        "omega_real", "omega_imag", "residual", "reference_error",
        "solver_success", "solver_message", "runtime_seconds",
    ]
    with output.open("w", newline="", encoding="utf-8") as file:
        writer = csv.DictWriter(file, fieldnames=fields)
        writer.writeheader()
        writer.writerows(rows)

    print(f"\nSaved results to: {output}")
    print("\nSUMMARY")
    for overtone in REFERENCES:
        successful = [
            row for row in rows
            if row["overtone"] == overtone and row["solver_success"]
        ]
        print(
            f"n={overtone}: {len(successful)}/"
            f"{len(SEEDS[overtone]) * len(TRUNCATIONS)} successful solves"
        )
        if successful:
            best = min(successful, key=lambda row: row["reference_error"])
            print(
                f"  closest: {best['omega_real']:.12f}"
                f"{best['omega_imag']:+.12f}j at N={best['N']}, "
                f"error={best['reference_error']:.3e}"
            )


if __name__ == "__main__":
    main()
