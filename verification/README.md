# Reproducible finite verification

From the repository root:

```bash
python -m pip install -r verification/requirements.txt
OPENBLAS_NUM_THREADS=1 python verification/run_all.py
```

The tests are deterministic. The development run used Python 3.12.16, NumPy 2.3.5 and SciPy 1.17.0. They require no hardware, external datasets, calibration data, or network access after installation.

| Suite | Scope |
|---|---|
| Mask moments | Enumerates full masks on 2–8 sites and tests both the general-degree interpolation and the fixed-sector, even-only interpolation for homogeneous, heterogeneous, and identity noise. Checks moment residuals, normalization and the latent signed budget. |
| Finite LP | Numerically solves primal and bounded-dual programs over real masks and independently over exchangeable Hamming-weight classes for every allowed excitation number on 2–8 sites. Compares the exact one-excitation formula, the Chebyshev upper bound, and the arbitrary-CPTP lower bound. |
| Exact rational pair witnesses | Uses Python fractions at three rational inverse factors on 2–8 sites. Verifies the pair moments and signed-mass optimum with an explicit bounded witness without floating-point arithmetic. |
| Independent groups | Constructs exact signed inverses for independent singleton and larger blocks, checks cross-block moments, verifies multiplicativity of their signed norms, and tests the three-block consistency condition. |
| Johnson spectrum | Direct diagonalization of homogeneous inverse Schur kernels on 2–9 sites for excitation numbers up to three. Compares eigenvalues and multiplicities with both summation forms of the Johnson formula. |
| Jordan channels | Checks positive semidefinite Schur kernels and unit diagonals, explicit Choi partial traces on small cases, reference-extended cancellation, and the one-particle Fourier-ramp implementation. |
| Fixed-particle asymptotics | Evaluates the spectral formula through 10,000 sites at fixed excitation numbers up to four, and checks the finite Hamming-class polynomial witness against its collision bound and the compressed LP. |
| Five-site local-phase theorem (symbolic) | Checks the real-mask and unrestricted exact costs, rational root-of-unity benchmark, symmetric moment representation, phase multiplicity formulas, sharp continuous dual contacts and exact attaining weights for every homogeneous inverse factor. |
| Interacting multi-slice example | Two distinct noncommuting number-conserving Hamiltonians with XY exchange and density-density interactions. Five sites, two excitations, a two-dimensional reference system, heterogeneous dephasing, and all 1,024 spacetime masks. Checks direct signed reconstruction against the ideal coherent output. |

The eight original numerical and rational suites passed **2,126 explicit assertions**. The entry point also executes `verification/verify_phase_optimum.py`, which checks exact symbolic identities, including the cubic and quartic factorization, rational phase benchmarks, all-phase dual contacts and primal costs. Numerical tolerances are in the script; the signed LP feasibility and objective checks are numerical, while the rational pair checks are exact.

## Example results

For the interacting two-slice circuit, the largest absolute entrywise reconstruction error using the shared even-sector interpolation was approximately 1.11e-16. The latent norm bound of this joint construction was approximately 27.2542; separately correcting the two slices gave a smaller product bound of approximately 8.7082 and also recovered the ideal state. This example illustrates validity of the spacetime construction, not its optimality or superiority to separate-slice correction.

For 100 sites in the one-excitation sector with per-site inverse factor `exp(0.1)`, the exact Pauli signed norm is approximately 1.43838, giving a standard bounded-estimator variance budget of approximately 2.06893, versus approximately 4.85165e8 for independent full-site cancellation. These are signed-estimator budget comparisons, not measured wall-clock speedups or lower bounds for all possible estimators.

### Exact five-site two-excitation check

For homogeneous inverse factor `t=5/4`, the unrestricted, optimal local-phase and real-mask norms are respectively `457/160`, `2.9800861017691428...` and `6143/2048`. The root-of-unity construction of cost `52013/17408` is feasible but its interpolating witness fails on the continuous phase set. The symbolic checks also verify the general-strength expressions; numerical root isolation is used only for decimal reporting. Run the symbolic check separately with `python verification/verify_phase_optimum.py`.

## Evidence boundary

These finite checks independently corroborate the algebra, construction, and small-instance optimality comparisons. The asymptotic theorems, general optimality, independence lower bound, and guarantees at arbitrary sector sizes depend on the analytical proofs in the [scientific account](../science/README.md). The full-mask enumeration is a small-instance verification method, not the proposed estimator; the estimator samples an interpolation node and then local signs instead of storing all masks. All tests use ideal calibrated dephasing and mask-independent implementations. No claim is made about a real device's calibration or other sources of noise.
