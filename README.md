

# BCL-QNM-Reproduction

**Numerical Reproduction of Schwarzschild and BCL Black-Hole Quasinormal Modes**

This repository contains a numerical implementation and reproduction of selected black-hole quasinormal mode (QNM) calculations using continued-fraction methods.

The project reproduces Schwarzschild gravitational QNMs, physical perturbation QNMs in the Bronnikov–Clément–Dymnikova–Gal'tsov (BCL) black-hole geometry, and test-field BCL QNMs. It also examines the numerical convergence of the computed frequencies and compares physical and test-field predictions.

The implementation is based primarily on the following research papers:

1. Hugo Roussille, David Langlois, and Karim Noui (2024), *Numerical computation of quasinormal modes in the first-order approach to black hole perturbations in modified gravity*.
2. Alexandre Arbey, Etera R. Livine, and Clara Montagnon (2025), *Test-Field vs Physical Quasi-Normal Modes in Scalar-Tensor Theories*.

---

## 1. Project Objectives

The project has five main objectives:

- Reproduce the fundamental axial gravitational QNM of a Schwarzschild black hole.
- Implement the physical BCL gravitational perturbation formulation and reproduce its fundamental QNM.
- Validate the physical BCL solver against two selected higher overtones.
- Implement the test-field BCL spin-2 QNM calculation.
- Compare physical and test-field QNM predictions over a selected range of BCL parameters.

The numerical results are evaluated using published reference frequencies, continued-fraction residuals, truncation convergence, and initial-guess robustness.

## 2. Mathematical Background

### 2.1 Schwarzschild geometry

The Schwarzschild metric function is

\[
f(r)=1-\frac{r_+}{r}.
\]

For axial gravitational perturbations, the Regge–Wheeler potential is

\[
V_{\mathrm{RW}}(r)=
f(r)\left[
\frac{\ell(\ell+1)}{r^2}
-\frac{3r_+}{r^3}
\right].
\]

The fundamental mode is calculated using Leaver's continued-fraction method.

### 2.2 BCL geometry

The BCL metric function is

\[
f(r)=
\left(1-\frac{r_+}{r}\right)
\left(1+\frac{r_-}{r}\right).
\]

Here, \(r_+\) and \(r_-\) are the outer and inner geometric parameters used in the implementation.

### 2.3 Physical BCL perturbations

The physical gravitational perturbation calculation follows the first-order formulation developed by Roussille et al.

The physical effective potential is implemented as

\[
V_{\mathrm{phys}}(r)=
\frac{(r-r_+)(r+r_-)}
{r^4(r^2+2r_+r_-)^3}
\sum_{k=0}^{6}p_kr^k,
\]

where the coefficients \(p_k\) are defined by the perturbation equations in the reference paper.

The physical propagation speed is

\[
c(r)=\frac{r}{\sqrt{r^2+2r_+r_-}},
\]

and the corresponding tortoise-coordinate derivative is

\[
\frac{d\tilde{x}}{dr}=\frac{1}{f(r)c(r)}.
\]

The numerical implementation constructs a five-term matrix recurrence, reduces it to a three-term matrix recurrence through Gaussian elimination, and evaluates the resulting matrix continued fraction.

### 2.4 Test-field BCL perturbations

The test-field calculation follows the formulation of Arbey et al.

The spin-2 effective potential is

\[
V_{\mathrm{field}}(r)=
f(r)\left[
\frac{\ell(\ell+1)}{r^2}
-\frac{3(r_+-r_-)}{r^3}
-\frac{4r_+r_-}{r^4}
\right].
\]

The five-term scalar recurrence is reduced to a three-term recurrence through two Gaussian-elimination steps before evaluating the continued-fraction condition.

Both BCL formulations recover the Regge–Wheeler potential in the Schwarzschild limit \(r_-\rightarrow0\).

## 3. Numerical Methods

The repository implements three continued-fraction calculations:

| Calculation | Numerical method |
|---|---|
| Schwarzschild gravitational QNM | Leaver scalar continued fraction |
| Physical BCL gravitational QNM | First-order matrix recurrence and matrix continued fraction |
| Test-field BCL spin-2 QNM | Scalar recurrence and continued fraction |

The numerical calculations use complex frequencies of the form

\[
\omega=\omega_R+i\omega_I,
\]

with the time-dependence convention \(e^{-i\omega t}\). Stable decaying modes therefore have \(\omega_I<0\).

The calculations use \(r_+=1\) and \(\ell=2\), unless otherwise specified.

## 4. Main Numerical Results

### 4.1 Schwarzschild fundamental mode

The computed fundamental frequency is

\[
\boxed{
\omega_{\mathrm{Sch}}
=0.747343368836
-0.177924631378i
}
\]

This agrees with the published benchmark of approximately

\[
0.747344-0.177924i.
\]

The reference error is approximately \(8.93\times10^{-7}\).

### 4.2 Physical BCL fundamental mode

For \(r_-=0.5\), the computed fundamental frequency is

\[
\boxed{
\omega_{\mathrm{physical}}
=0.843718274430
-0.197227192645i
}
\]

This agrees with the published Roussille et al. result to approximately \(4.5\times10^{-12}\) in complex-frequency error.

### 4.3 Physical BCL higher overtones

The two selected higher overtones are reproduced as follows:

| Overtone | Computed frequency |
|---|---|
| \(n=1\) | \(0.794262381230-0.607533114299i\) |
| \(n=2\) | \(0.720858055032-1.059861354704i\) |

Both modes were recovered using two distinct initial guesses.

### 4.4 Test-field BCL fundamental mode

For \(r_-=0.5\), the computed test-field frequency is

\[
\boxed{
\omega_{\mathrm{test}}
=0.852397150930
-0.248265287012i
}
\]

The numerical solution stabilizes by truncation depth \(N=100\).

### 4.5 Physical versus test-field comparison

The magnitude discrepancy between the physical and test-field frequencies is

\[
\epsilon_{\mathrm{magnitude}}=
\frac{
\left||\omega_{\mathrm{test}}|-|\omega_{\mathrm{physical}}|\right|
}{
|\omega_{\mathrm{physical}}|
}\times100\%.
\]

The comparison over the investigated parameter range is:

| \(r_-\) | Magnitude discrepancy |
|---:|---:|
| 0.1 | 0.7779% |
| 0.2 | 1.3671% |
| 0.3 | 1.8229% |
| 0.4 | 2.1807% |
| 0.5 | 2.4643% |

The discrepancy increases across the investigated interval.

## 5. Numerical Convergence

Convergence calculations use truncation depths

\[
N=50,\ 100,\ 200,\ 400,\ 800.
\]

The successive frequency difference is defined as

\[
\Delta_N=|\omega_N-\omega_{N/2}|.
\]

The calculations also record continued-fraction residuals, reference errors where available, solver status, and runtime.

For the physical-versus-test-field parameter sweep, additional comparisons between \(N=200\) and \(N=400\) confirm numerical stability for both formulations.

## 6. Repository Structure

```text
BCL-QNM-Reproduction/
│
├── references/
│   ├── roussille_2024.pdf
│   └── arbey_2025.pdf
│
├── notebooks/
│
├── src/
│   ├── __init__.py
│   ├── geometry.py
│   ├── potentials.py
│   ├── wkb.py
│   ├── leaver.py
│   ├── matrix_cf.py
│   ├── convergence.py
│   ├── bcl_convergence.py
│   ├── bcl_overtone_validation.py
│   ├── testfield_cf.py
│   ├── testfield_convergence.py
│   ├── comparison.py
│   ├── plot_results.py
│   └── tables.py
│
├── tests/
│   ├── test_geometry.py
│   ├── test_potentials.py
│   └── test_schwarzschild.py
│
├── results/
│   ├── convergence/
│   ├── frequencies/
│   ├── figures/
│   └── final_tables/
│
├── docs/
│   ├── methodology.md
│   └── results_and_discussion.md
│
├── requirements.txt
└── README.md
```

## 7. Installation

### Requirements

- Python 3.14 or compatible Python environment.
- NumPy
- SciPy
- Matplotlib
- Pandas
- Pytest

### Setup

Clone the repository:

```bash
git clone <repository-url>
cd BCL-QNM-Reproduction
```

Create and activate a virtual environment.

Windows:

```cmd
python -m venv .venv
.venv\Scripts\activate
```

Install dependencies:

```cmd
python -m pip install -r requirements.txt
```

## 8. Running the Calculations

Run the modules from the project root directory.

### Schwarzschild convergence

```cmd
python -m src.convergence
```

### Physical BCL convergence

```cmd
python -m src.bcl_convergence
```

### Physical BCL higher-overtone validation

```cmd
python -m src.bcl_overtone_validation
```

### Test-field BCL convergence

```cmd
python -m src.testfield_convergence
```

### Physical versus test-field comparison

```cmd
python -m src.comparison
```

### Generate final research figures

```cmd
python -m src.plot_results
```

### Generate final result tables

```cmd
python -m src.tables
```

## 9. Running Tests

Run the test suite from the project root:

```cmd
python -m pytest tests -v
```

The implemented test suite currently passes all 16 tests.

To check the installed dependencies:

```cmd
python -m pip check
```

## 10. Generated Results

### Convergence data

The `results/convergence/` directory contains:

- `schwarzschild_convergence.csv`
- `bcl_physical_convergence.csv`
- `bcl_overtone_validation.csv`
- `testfield_convergence.csv`

### Frequency comparison

The `results/frequencies/` directory contains:

- `physical_vs_testfield.csv`

### Final research tables

The `results/final_tables/` directory contains:

- `table_1_schwarzschild.csv`
- `table_2a_physical_bcl_convergence.csv`
- `table_2b_physical_bcl_overtones.csv`
- `table_3_testfield_bcl.csv`
- `table_4_physical_vs_testfield.csv`

### Figures

The `results/figures/` directory contains:

| Figure | Description |
|---|---|
| `schwarzschild_convergence.png` | Schwarzschild frequency convergence |
| `bcl_physical_convergence.png` | Physical BCL fundamental-mode convergence |
| `testfield_convergence.png` | Test-field BCL convergence |
| `physical_vs_testfield.png` | Physical and test-field frequency comparison |
| `physical_testfield_discrepancy.png` | Frequency discrepancy across the parameter range |
| `bcl_overtone_convergence.png` | Physical BCL higher-overtone convergence |

## 11. Documentation

Additional technical details are provided in the `docs/` directory:

- **[Numerical Methodology](docs/methodology.md):** Mathematical formulation, perturbation potentials, recurrence relations, continued-fraction methods, and numerical convergence procedures.
- **[Results and Discussion](docs/results_and_discussion.md):** Numerical results, reference comparisons, overtone validation, and physical-versus-test-field analysis.

## 12. References

1. H. Roussille, D. Langlois, and K. Noui, *Numerical computation of quasinormal modes in the first-order approach to black hole perturbations in modified gravity* (2024).

2. A. Arbey, E. R. Livine, and C. Montagnon, *Test-Field vs Physical Quasi-Normal Modes in Scalar-Tensor Theories* (2025).

The original research papers are included in the `references/` directory.

---

**Project status:** Numerical implementation, benchmark reproduction, higher-overtone validation, convergence analysis, physical-versus-test-field comparison, result tables, figures, and technical documentation completed within the defined project scope.

