
from pathlib import Path
import pandas as pd


ROOT = Path(__file__).resolve().parent.parent
CONV = ROOT / "results" / "convergence"
FREQ = ROOT / "results" / "frequencies"
OUT = ROOT / "results" / "final_tables"

OUT.mkdir(parents=True, exist_ok=True)


def load(name, folder=CONV):
    path = folder / name

    if not path.exists():
        raise FileNotFoundError(path)

    return pd.read_csv(path)


def save_table(df, filename):
    path = OUT / filename
    df.to_csv(path, index=False)

    print(f"\nSaved: {path}")
    print(df.to_string(index=False))


def main():
    print("\nGENERATING FINAL RESEARCH TABLES")
    print("=" * 75)

    # Table 1: Schwarzschild convergence
    schwarzschild = load("schwarzschild_convergence.csv")

    table1 = schwarzschild[
        [
            "N",
            "omega_real",
            "omega_imag",
            "residual",
            "successive_delta",
            "reference_error",
            "solver_success",
        ]
    ].copy()

    save_table(table1, "table_1_schwarzschild.csv")

    # Table 2A: Physical BCL fundamental convergence
    physical = load("bcl_physical_convergence.csv")

    table2a = physical[
        [
            "N",
            "omega_real",
            "omega_imag",
            "residual",
            "successive_delta",
            "reference_error",
            "solver_success",
        ]
    ].copy()

    save_table(table2a, "table_2a_physical_bcl_convergence.csv")

    # Table 2B: Physical BCL overtones at maximum N
    overtones = load("bcl_overtone_validation.csv")

    table2b = (
        overtones[overtones["N"] == overtones["N"].max()]
        .groupby("overtone", as_index=False)
        .agg(
            omega_real=("omega_real", "mean"),
            omega_imag=("omega_imag", "mean"),
            maximum_residual=("residual", "max"),
            maximum_reference_error=("reference_error", "max"),
            successful_solves=("solver_success", "sum"),
            total_solves=("solver_success", "count"),
        )
    )

    save_table(table2b, "table_2b_physical_bcl_overtones.csv")

    # Table 3: Test-field convergence
    testfield = load("testfield_convergence.csv")

    table3 = testfield[
        [
            "N",
            "omega_real",
            "omega_imag",
            "residual",
            "successive_delta",
            "success",
        ]
    ].copy()

    save_table(table3, "table_3_testfield_bcl.csv")

    # Table 4: Physical vs test-field
    comparison = load(
        "physical_vs_testfield.csv",
        folder=FREQ,
    )

    table4 = comparison[
        [
            "r_minus",
            "omega_phys_real",
            "omega_phys_imag",
            "omega_test_real",
            "omega_test_imag",
            "epsilon_R",
            "epsilon_I",
            "epsilon_complex",
            "epsilon_magnitude",
            "physical_residual",
            "testfield_residual",
        ]
    ].copy()

    save_table(table4, "table_4_physical_vs_testfield.csv")

    print("\n" + "=" * 75)
    print("FINAL TABLE GENERATION COMPLETE")
    print(f"Output directory: {OUT}")


if __name__ == "__main__":
    main()
