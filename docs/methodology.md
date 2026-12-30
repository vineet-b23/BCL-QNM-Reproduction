

\# Numerical Methodology



\## 1. Overview



This project implements numerical methods for computing quasinormal modes (QNMs) of Schwarzschild and BCL black-hole backgrounds.



The numerical implementation reproduces the Schwarzschild benchmark and investigates both physical and test-field gravitational perturbations of the BCL background.



The calculations use frequency-domain methods based on continued-fraction representations of the perturbation equations.



The adopted time dependence is



\\\[

e^{-i\\omega t},

\\]



where



\\\[

\\omega=\\omega\_R+i\\omega\_I.

\\]



For stable, decaying modes, the imaginary part satisfies



\\\[

\\omega\_I<0.

\\]



All frequencies are expressed in units where



\\\[

r\_+=1.

\\]



\## 2. Background geometries



\### 2.1 Schwarzschild geometry



The Schwarzschild metric function is



\\\[

f(r)=1-\\frac{r\_+}{r}.

\\]



The axial gravitational perturbation is governed by the Regge-Wheeler potential:



\\\[

V\_{\\mathrm{RW}}(r)

=

\\left(1-\\frac{r\_+}{r}\\right)

\\left\[

\\frac{\\ell(\\ell+1)}{r^2}

\-\\frac{3r\_+}{r^3}

\\right].

\\]



\### 2.2 BCL geometry



The BCL metric function is



\\\[

f(r)=

\\left(1-\\frac{r\_+}{r}\\right)

\\left(1+\\frac{r\_-}{r}\\right).

\\]



The Schwarzschild limit is recovered when



\\\[

r\_-\\rightarrow 0.

\\]



Two perturbation descriptions are implemented:



1\. Physical gravitational perturbations.

2\. Test-field gravitational perturbations.



These descriptions have different effective perturbation equations and are solved independently.



\## 3. Schwarzschild continued-fraction method



The Schwarzschild gravitational perturbation equation is transformed using a Leaver-type series ansatz.



The resulting radial series produces a three-term recurrence relation:



\\\[

\\alpha\_n a\_{n+1}

+\\beta\_n a\_n

+\\gamma\_n a\_{n-1}=0.

\\]



The quasinormal frequencies satisfy the associated infinite continued-fraction condition.



The numerical implementation truncates this condition at depth \\(N\\) and solves for the complex frequency using a nonlinear root-finding procedure.



The truncation depths investigated are



\\\[

N=50,\\ 100,\\ 200,\\ 400,\\ 800.

\\]



The fundamental mode is compared against the established Schwarzschild gravitational QNM benchmark.



\## 4. Physical BCL perturbations



The physical BCL perturbation equations are implemented using the first-order matrix formulation described by Roussille et al. (2024).



The physical effective potential is



\\\[

V\_{\\mathrm{phys}}

=

\\frac{(r-r\_+)(r+r\_-)}

{r^4(r^2+2r\_+r\_-)^3}

\\sum\_{k=0}^{6}p\_k r^k,

\\]



where the coefficients \\(p\_k\\) are determined by the angular parameter



\\\[

\\lambda=\\frac{\\ell(\\ell+1)}{2}-1.

\\]



The physical propagation speed is



\\\[

c(r)=

\\frac{r}{\\sqrt{r^2+2r\_+r\_-}}.

\\]



The physical tortoise-coordinate derivative is



\\\[

\\frac{d\\tilde{x}}{dr}

=

\\frac{1}{f(r)c(r)}.

\\]



\### 4.1 Matrix recurrence



The first-order perturbation system is transformed using a horizon- and infinity-adapted series ansatz.



Substitution into the perturbation equations produces a five-term matrix recurrence.



Gaussian elimination reduces this recurrence to a three-term matrix recurrence.



The resulting matrix continued-fraction condition is solved numerically to determine the complex QNM frequencies.



The implementation follows the recurrence and reduction procedure presented in Roussille et al. (2024), including the corresponding boundary conditions.



\### 4.2 Higher overtones



The physical BCL solver is also used to calculate the first two overtones.



Two distinct initial guesses are used for each overtone to test whether the numerical root-finding procedure converges consistently to the same frequency.



The calculations are repeated at increasing truncation depths.



\## 5. Test-field BCL perturbations



The test-field calculation follows the formulation presented by Arbey et al. (2025).



The effective potential for the spin-2 test-field perturbation is



\\\[

V\_{\\mathrm{field}}

=

f(r)

\\left\[

\\frac{\\ell(\\ell+1)}{r^2}

\-\\frac{3(r\_+-r\_-)}{r^3}

\-\\frac{4r\_+r\_-}{r^4}

\\right].

\\]



A series ansatz adapted to the BCL horizon and asymptotic boundary conditions is substituted into the radial perturbation equation.



This gives a five-term scalar recurrence relation.



Two Gaussian-elimination reductions transform the recurrence into a three-term recurrence, which is solved through a continued-fraction condition.



The spin-2 fundamental mode is calculated for



\\\[

\\ell=2,\\qquad r\_-=0.5.

\\]



The truncation depths are



\\\[

N=50,\\ 100,\\ 200,\\ 400,\\ 800.

\\]



\## 6. Numerical convergence and robustness



Convergence is investigated by increasing the continued-fraction truncation depth.



The successive frequency difference is defined as



\\\[

\\Delta\_N=

\\left|\\omega\_N-\\omega\_{N/2}\\right|.

\\]



The continued-fraction residual is also monitored.



For the physical BCL and Schwarzschild calculations, the numerical frequencies are compared against reference values.



For the overtone calculations, independent initial guesses are used to check root consistency.



The test-field calculation is similarly checked for stability under increasing truncation depth and an alternative initial guess.



\## 7. Physical versus test-field comparison



The physical and test-field fundamental QNM frequencies are compared over



\\\[

r\_-=0.1,\\ 0.2,\\ 0.3,\\ 0.4,\\ 0.5.

\\]



The angular multipole is fixed at



\\\[

\\ell=2.

\\]



Both formulations use the same background parameter values and are solved independently.



The relative real-frequency discrepancy is defined as



\\\[

\\epsilon\_R=

\\left|

\\frac{\\omega\_R^{\\mathrm{test}}

\-\\omega\_R^{\\mathrm{phys}}}

{\\omega\_R^{\\mathrm{phys}}}

\\right|.

\\]



The relative imaginary-frequency discrepancy is



\\\[

\\epsilon\_I=

\\left|

\\frac{\\omega\_I^{\\mathrm{test}}

\-\\omega\_I^{\\mathrm{phys}}}

{\\omega\_I^{\\mathrm{phys}}}

\\right|.

\\]



The complex-frequency discrepancy is



\\\[

\\epsilon\_{\\mathrm{complex}}

=

\\frac{

|\\omega\_{\\mathrm{test}}-\\omega\_{\\mathrm{phys}}|

}{

|\\omega\_{\\mathrm{phys}}|

}.

\\]



The relative magnitude discrepancy is



\\\[

\\epsilon\_{\\mathrm{magnitude}}

=

\\frac{

\\left|

|\\omega\_{\\mathrm{test}}|-|\\omega\_{\\mathrm{phys}}|

\\right|

}{

|\\omega\_{\\mathrm{phys}}|

}.

\\]



These quantities are evaluated independently at each investigated value of \\(r\_-\\).



\## 8. Software and reproducibility



The implementation uses Python and the following numerical libraries:



\- NumPy

\- SciPy

\- SymPy

\- mpmath

\- pandas

\- Matplotlib

\- pytest



The source code is organised into separate modules for geometry, effective potentials, continued-fraction solvers, convergence validation, comparison and plotting.



Numerical results are stored in CSV files, and final figures are generated from these saved datasets.



The project includes automated tests for the background geometry, effective potentials and Schwarzschild solver.



The calculations are reproducible using the Python environment and dependency list provided with the project.



