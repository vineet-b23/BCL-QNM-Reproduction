



\# Scientific Results and Discussion



\## 1. Overview



This section presents the numerical results obtained from the reproduction of Schwarzschild and BCL black-hole quasinormal modes (QNMs). The analysis covers the Schwarzschild benchmark, physical BCL gravitational perturbations, higher overtones, test-field BCL perturbations, and the comparison between physical and test-field predictions.



All frequencies are expressed in units where \\(r\_+=1\\). The time-dependence convention is \\(e^{-i\\omega t}\\), so a negative imaginary component corresponds to a decaying mode.



The numerical analysis focuses on three aspects:



\- Agreement with published reference frequencies.

\- Stability of the computed roots under increasing truncation depth.

\- Differences between physical and test-field QNM predictions.



\## 2. Schwarzschild QNM Reproduction



The Schwarzschild fundamental axial gravitational mode was used as the initial benchmark for validating the continued-fraction implementation.



For \\(r\_+=1\\) and \\(\\ell=2\\), the computed frequency was



\\\[

\\boxed{

\\omega\_{\\mathrm{Sch}}

=0.747343368836

\-0.177924631378i

}

\\]



The published benchmark is approximately



\\\[

\\omega\_{\\mathrm{ref}}

=0.747344-0.177924i.

\\]



The numerical result agrees with the reference to within approximately \\(8.93\\times10^{-7}\\).



The continued-fraction residual is of the order of machine precision. Increasing the truncation depth from \\(N=50\\) to \\(N=800\\) also produces a stable frequency.



The remaining difference from the published benchmark should not be interpreted as a failure of numerical convergence. The reference value is rounded, whereas the successive numerical solutions converge to a stable value at higher precision.



\*\*Result:\*\* The Schwarzschild calculation successfully reproduces the expected fundamental gravitational QNM and validates the baseline numerical implementation.



\## 3. Physical BCL QNM Results



The physical BCL gravitational perturbation calculation was performed using the first-order matrix formulation and matrix continued-fraction method.



For



\\\[

r\_+=1,\\qquad r\_-=0.5,\\qquad \\ell=2,

\\]



the fundamental mode converges to



\\\[

\\boxed{

\\omega\_{\\mathrm{physical}}

=0.843718274430

\-0.197227192645i

}

\\]



This agrees closely with the published Roussille et al. reference:



\\\[

\\omega\_{\\mathrm{ref}}

=0.84371827443

\-0.19722719264i.

\\]



At \\(N=800\\), the reference error is approximately \\(4.5\\times10^{-12}\\), while the continued-fraction residual remains below \\(10^{-13}\\).



The frequency stabilizes as the truncation depth increases. The successive difference between the \\(N=400\\) and \\(N=800\\) solutions is approximately \\(1.67\\times10^{-15}\\).



\*\*Result:\*\* The physical BCL fundamental mode is reproduced with excellent numerical agreement and strong truncation stability.



\## 4. Higher-Overtone Validation



To test whether the physical BCL solver could recover modes beyond the fundamental frequency, two higher overtones were evaluated using distinct initial guesses.



The reference frequencies were taken from Roussille et al., Table IV.



| Overtone | Computed frequency at N = 800 | Reference error |

|---|---|---:|

| \\(n=1\\) | \\(0.794262381230-0.607533114299i\\) | \\(1.16\\times10^{-12}\\) |

| \\(n=2\\) | \\(0.720858055032-1.059861354704i\\) | \\(4.64\\times10^{-12}\\) |



Both initial guesses converged to the same corresponding root for each overtone.



All eight solver runs for each overtone were successful across the tested truncation depths. The residuals remained small, with maximum values of approximately \\(2.64\\times10^{-13}\\) for the first overtone and \\(1.64\\times10^{-12}\\) for the second.



This provides evidence that the implementation can recover the selected higher-overtone roots and that the results are not dependent on a single initial guess.



\*\*Result:\*\* Both selected physical BCL overtones were reproduced with close agreement to the published values and consistent root recovery from two initial guesses.



\## 5. Test-Field BCL QNM Results



The test-field calculation follows the scalar continued-fraction formulation described by Arbey et al.



For



\\\[

r\_+=1,\\qquad r\_-=0.5,\\qquad \\ell=2,

\\]



the computed fundamental spin-2 test-field frequency is



\\\[

\\boxed{

\\omega\_{\\mathrm{test}}

=0.852397150930

\-0.248265287012i

}

\\]



The numerical solution stabilizes by \\(N=100\\). Further increases in truncation depth produce negligible changes in the reported frequency.



The continued-fraction residual is of the order of \\(10^{-15}\\). An additional calculation using a different initial guess converged to the same root.



\*\*Result:\*\* The test-field BCL implementation produces a stable fundamental QNM and passes the numerical convergence and initial-guess checks.



\## 6. Physical Versus Test-Field Comparison



The central comparison evaluates the fundamental physical and test-field QNM frequencies over



\\\[

r\_-=0.1,\\ 0.2,\\ 0.3,\\ 0.4,\\ 0.5,

\\]



with \\(r\_+=1\\) and \\(\\ell=2\\).



The magnitude discrepancy is defined as



\\\[

\\epsilon\_{\\mathrm{magnitude}}

=

\\frac{

\\left||\\omega\_{\\mathrm{test}}|-|\\omega\_{\\mathrm{physical}}|\\right|

}{

|\\omega\_{\\mathrm{physical}}|

}\\times100\\%.

\\]



The computed results are:



| \\(r\_-\\) | Physical frequency | Test-field frequency | Magnitude discrepancy |

|---:|---|---|---:|

| 0.1 | \\(0.766174726-0.180690653i\\) | \\(0.769827532-0.191615401i\\) | 0.7779% |

| 0.2 | \\(0.785460189-0.184147935i\\) | \\(0.791535210-0.205542173i\\) | 1.3671% |

| 0.3 | \\(0.804908948-0.188139797i\\) | \\(0.812506257-0.219651066i\\) | 1.8229% |

| 0.4 | \\(0.824359083-0.192534447i\\) | \\(0.832780697-0.233902062i\\) | 2.1807% |

| 0.5 | \\(0.843718274-0.197227193i\\) | \\(0.852397151-0.248265287i\\) | 2.4643% |



The discrepancy increases across the investigated parameter interval.



The real-frequency component differs by a smaller relative amount than the imaginary-frequency component. At \\(r\_-=0.5\\), the relative component discrepancies are approximately:



\- Real component: 1.0286%.

\- Imaginary component: 25.8778%.

\- Complex-frequency difference: 5.9749%.

\- Frequency-magnitude discrepancy: 2.4643%.



These quantities measure different aspects of the frequency difference and should not be treated as interchangeable.



The results indicate that the test-field approximation and the physical perturbation formulation do not predict identical QNM frequencies. In particular, the difference in the imaginary component is more pronounced over the investigated interval.



The magnitude discrepancies are consistent with the approximate range reported in Arbey et al., increasing from about 0.78% at \\(r\_-=0.1\\) to about 2.5% at \\(r\_-=0.5\\).



\*\*Result:\*\* The physical and test-field predictions show a systematic difference across the investigated BCL parameter range, with the magnitude discrepancy increasing as \\(r\_-\\) increases.



\## 7. Numerical Convergence and Reliability



Convergence was checked independently for the Schwarzschild, physical BCL, test-field BCL, and higher-overtone calculations.



The principal numerical checks were:



1\. Continued-fraction residuals.

2\. Stability under increasing truncation depth.

3\. Agreement with published reference frequencies where available.

4\. Recovery of the same root from distinct initial guesses for the selected higher overtones and test-field fundamental mode.

5\. Agreement between \\(N=200\\) and \\(N=400\\) in the physical-versus-test-field parameter sweep.



For the parameter sweep, the physical frequency differences between \\(N=200\\) and \\(N=400\\) were between approximately \\(5.28\\times10^{-14}\\) and \\(2.24\\times10^{-13}\\). The corresponding test-field differences were zero at the displayed numerical precision.



Small residuals and stable successive differences provide evidence of numerical consistency. They do not, by themselves, establish the physical correctness of the underlying perturbation equations; that is why the independent comparison with published reference frequencies and the documented derivation of the recurrence relations are also important.



\## 8. Overall Discussion



The calculations demonstrate that the implemented numerical methods reproduce the selected Schwarzschild and BCL QNM results with strong numerical agreement.



The Schwarzschild calculation provides a successful baseline validation. The physical BCL fundamental mode agrees closely with the published result, while the two selected higher overtones are recovered with high precision and consistent convergence from different initial guesses.



The test-field calculation independently produces a stable fundamental frequency. Comparing the two BCL formulations reveals a systematic difference over the investigated parameter range. The increasing magnitude discrepancy, together with the larger relative difference in the imaginary component, highlights the importance of distinguishing physical perturbation calculations from test-field approximations when interpreting QNM predictions.



Within the defined scope, the numerical results support the reliability of the implemented continued-fraction procedures and establish a reproducible comparison between physical and test-field BCL QNMs.



\## 9. Scope and Limitations



The results are restricted to the configurations and parameter values investigated in this work:



\- Schwarzschild fundamental axial gravitational mode with \\(\\ell=2\\).

\- Physical BCL fundamental mode and the two selected higher overtones.

\- Test-field BCL fundamental spin-2 mode.

\- Physical-versus-test-field comparison for \\(r\_-=0.1\\) to \\(0.5\\), with \\(r\_+=1\\) and \\(\\ell=2\\).



The conclusions should therefore be interpreted within this scope. They are not intended to establish behavior for untested multipoles, additional parameter ranges, or other perturbation sectors.





