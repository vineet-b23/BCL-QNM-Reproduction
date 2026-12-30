
from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt


# ------------------------------------------------------------
# Paths and plotting configuration
# ------------------------------------------------------------

ROOT = Path(__file__).resolve().parent.parent
CONVERGENCE_DIR = ROOT / "results" / "convergence"
FREQUENCY_DIR = ROOT / "results" / "frequencies"
FIGURE_DIR = ROOT / "results" / "figures"

FIGURE_DIR.mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "figure.figsize": (8, 5),
    "figure.dpi": 120,
    "savefig.dpi": 300,
    "font.size": 11,
    "axes.grid": True,
    "grid.alpha": 0.3,
    "lines.linewidth": 2,
})


def load_csv(path):
    """Load a CSV file and report its columns."""
    if not path.exists():
        raise FileNotFoundError(f"Missing results file: {path}")

    df = pd.read_csv(path)

    if df.empty:
        raise ValueError(f"Results file is empty: {path}")

    print(f"\nLoaded: {path.name}")
    print("Columns:", list(df.columns))

    return df


def find_column(df, candidates, description):
    """Find a column using a list of possible column names."""
    lookup = {str(col).lower().strip(): col for col in df.columns}

    for candidate in candidates:
        key = candidate.lower().strip()
        if key in lookup:
            return lookup[key]

    raise ValueError(
        f"Could not identify {description}.\n"
        f"Available columns: {list(df.columns)}"
    )


def save_figure(fig, filename):
    """Save and close a figure."""
    path = FIGURE_DIR / filename
    fig.tight_layout()
    fig.savefig(path, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {path}")


def plot_convergence(csv_name, title, output_name):
    """Plot real and imaginary frequencies against truncation depth."""
    df = load_csv(CONVERGENCE_DIR / csv_name)

    n_col = find_column(
        df, ["N", "truncation_depth", "depth"], "truncation depth"
    )
    real_col = find_column(
        df, ["omega_real", "real", "frequency_real"], "real frequency"
    )
    imag_col = find_column(
        df, ["omega_imag", "imag", "frequency_imag"], "imaginary frequency"
    )

    df = df.sort_values(n_col)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))

    axes[0].plot(df[n_col], df[real_col], "o-")
    axes[0].set_title("Real frequency")
    axes[0].set_xlabel("Truncation depth N")
    axes[0].set_ylabel(r"$\mathrm{Re}(\omega)$")

    axes[1].plot(df[n_col], df[imag_col], "s-")
    axes[1].set_title("Imaginary frequency")
    axes[1].set_xlabel("Truncation depth N")
    axes[1].set_ylabel(r"$\mathrm{Im}(\omega)$")

    fig.suptitle(title)
    save_figure(fig, output_name)



def plot_physical_vs_testfield():
    """Compare physical and test-field QNM frequencies over r_minus."""
    df = load_csv(FREQUENCY_DIR / "physical_vs_testfield.csv")

    r_col = "r_minus"
    pr_col = "omega_phys_real"
    pi_col = "omega_phys_imag"
    tr_col = "omega_test_real"
    ti_col = "omega_test_imag"

    required = [r_col, pr_col, pi_col, tr_col, ti_col]

    for col in required:
        if col not in df.columns:
            raise ValueError(f"Missing required column: {col}")

    df = df.sort_values(r_col)

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))

    axes[0].plot(df[r_col], df[pr_col], "o-", label="Physical")
    axes[0].plot(df[r_col], df[tr_col], "s--", label="Test-field")
    axes[0].set_xlabel(r"$r_-$")
    axes[0].set_ylabel(r"$\mathrm{Re}(\omega)$")
    axes[0].set_title("Real frequency")
    axes[0].legend()

    axes[1].plot(df[r_col], df[pi_col], "o-", label="Physical")
    axes[1].plot(df[r_col], df[ti_col], "s--", label="Test-field")
    axes[1].set_xlabel(r"$r_-$")
    axes[1].set_ylabel(r"$\mathrm{Im}(\omega)$")
    axes[1].set_title("Imaginary frequency")
    axes[1].legend()

    fig.suptitle("Physical vs Test-Field BCL QNMs")
    save_figure(fig, "physical_vs_testfield.png")

    # epsilon_magnitude is the relative complex-frequency discrepancy.
    if "epsilon_magnitude" in df.columns:
        fig, ax = plt.subplots()

        ax.plot(
            df[r_col],
            df["epsilon_magnitude"] * 100.0,
            "o-",
        )

        ax.set_xlabel(r"$r_-$")
        ax.set_ylabel("Relative discrepancy (%)")
        ax.set_title("Physical vs Test-Field Frequency Discrepancy")

        save_figure(fig, "physical_testfield_discrepancy.png")



def plot_overtone_convergence():
    """Plot convergence of the physical BCL overtones."""
    path = CONVERGENCE_DIR / "bcl_overtone_validation.csv"
    df = load_csv(path)

    n_col = find_column(
        df, ["N", "truncation_depth", "depth"], "truncation depth"
    )
    real_col = find_column(
        df, ["omega_real", "real", "frequency_real"], "real frequency"
    )
    imag_col = find_column(
        df, ["omega_imag", "imag", "frequency_imag"], "imaginary frequency"
    )

    mode_col = find_column(
        df,
        ["overtone", "mode", "overtone_number", "n"],
        "overtone number",
    )

    df = df.copy()
    df[n_col] = pd.to_numeric(df[n_col], errors="coerce")
    df[real_col] = pd.to_numeric(df[real_col], errors="coerce")
    df[imag_col] = pd.to_numeric(df[imag_col], errors="coerce")
    df = df.dropna(subset=[n_col, real_col, imag_col])

    # Multiple initial guesses may be recorded for each overtone.
    # Average frequencies at each N to avoid duplicate plotted points.
    grouped = (
        df.groupby([mode_col, n_col], as_index=False)
        [[real_col, imag_col]]
        .mean()
    )

    fig, axes = plt.subplots(1, 2, figsize=(12, 4.8))

    for mode in sorted(grouped[mode_col].unique()):
        subset = grouped[grouped[mode_col] == mode].sort_values(n_col)

        axes[0].plot(
            subset[n_col], subset[real_col],
            "o-", label=f"Overtone {mode}"
        )
        axes[1].plot(
            subset[n_col], subset[imag_col],
            "s-", label=f"Overtone {mode}"
        )

    axes[0].set_xlabel("Truncation depth N")
    axes[0].set_ylabel(r"$\mathrm{Re}(\omega)$")
    axes[0].set_title("Real frequency convergence")
    axes[0].legend()

    axes[1].set_xlabel("Truncation depth N")
    axes[1].set_ylabel(r"$\mathrm{Im}(\omega)$")
    axes[1].set_title("Imaginary frequency convergence")
    axes[1].legend()

    fig.suptitle("Physical BCL Overtone Convergence")
    save_figure(fig, "bcl_overtone_convergence.png")


def main():
    print("\nGENERATING FINAL RESEARCH FIGURES")
    print("=" * 70)

    plot_convergence(
        "schwarzschild_convergence.csv",
        "Schwarzschild QNM Numerical Convergence",
        "schwarzschild_convergence.png",
    )

    plot_convergence(
        "bcl_physical_convergence.csv",
        "Physical BCL QNM Numerical Convergence",
        "bcl_physical_convergence.png",
    )

    plot_convergence(
        "testfield_convergence.csv",
        "Test-Field BCL QNM Numerical Convergence",
        "testfield_convergence.png",
    )

    plot_physical_vs_testfield()
    plot_overtone_convergence()

    print("\n" + "=" * 70)
    print("FIGURE GENERATION COMPLETE")
    print(f"Output directory: {FIGURE_DIR}")


if __name__ == "__main__":
    main()
