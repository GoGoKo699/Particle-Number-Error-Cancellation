# Particle-Number Error Cancellation

**How much signed sampling overhead is unavoidable when exactly cancelling dephasing on an entire fixed-particle-number sector, and how much can coordinated local controls reduce it?**

A number-conserving simulation can spread a few excitations across a large register. Local dephasing does not change the conserved number, but it damages interference inside that sector. Cancelling every physical noise channel separately restores many coherences that the computation never uses. Here we compare exact inverse-channel costs for the same allowed inputs, including inputs entangled with an untouched reference.

## Main results

Let `m` be the number of sites, `k` the fixed excitation number with $`1\leq k\leq m/2`$, and $`t=e^{2\lambda}\geq1`$ the inverse single-site attenuation for one homogeneous independent dephasing slice. The cost $`\Gamma`$ is the sum of absolute signed correction coefficients; its square controls the second moment of the standard unbiased estimator.

| Allowed corrections | Cost for exact universal sector cancellation |
| --- | --- |
| Separate exact inverses at all sites | $`t^m`$ |
| Independent signed blocks of size at most $`B`$, with $`g\geq3`$ blocks | At least $`t^g`$ |
| Globally coordinated real Pauli masks | At most $`T_{2k}(t)`$; sharp as $`m\to\infty`$ at fixed $`k,t`$ |
| Arbitrary ideal sector-preserving CPTP corrections | Exact trace norm below; limit $`(2t^2-1)^k`$ |

Here $`T_r`$ denotes the first-kind Chebyshev polynomial. The constructive sampler uses a single shared classical choice followed by local signs, with no enumeration of exponentially many masks. The independent-block lower bound uses precisely the same sector restoration requirement, not the stronger demand to correct every physical coherence.

For one excitation, define $`a=(m\bmod2)/m`$ and $`b=[1+(m-1)t^2]/m`$. The exact finite-width cost of real Pauli masks is

```math
\Gamma_{\mathrm{Pauli}}=2\frac{b-a^2}{1-a^2}-1 .
```

The unrestricted correction cost is exactly

```math
\Gamma_{\mathrm{all}}=\frac{\|Q\|_1}{\binom{m}{k}},
\qquad Q_{xy}=t^{|x\triangle y|},
```

where the indices run over the occupation strings of weight $`k`$ and $`\|Q\|_1`$ is the matrix trace norm. We derive its finite Johnson-scheme spectrum and a two-branch CPTP realization by the spectral positive and negative parts. For $`k=1`$ it equals $`2b-1`$: complex local phase ramps strictly outperform real masks for odd $`m`$ and nonzero dephasing. For every fixed $`k\geq2`$ and $`t>1`$, the unrestricted asymptotic norm is strictly smaller than the real-mask limit.

For example, at $`m=100,\ k=1,\ \lambda=0.05`$, the absolute sum of independent inverse coefficients gives a squared norm of about $`4.85\times10^8`$, whereas the exact coordinated real-mask squared norm is about $`2.069`$. This compares signed estimator budgets in a calibrated model, not measured hardware performance or the best possible estimator for a given observable.

## Read the science

- [Model and exact task](science/01-model.md): sector, noise, controls and necessary and sufficient moments.
- [Coordinated Pauli masks](science/02-pauli-masks.md): exact one-particle formula, sharp fixed-particle limit, independent-block obstruction, and heterogeneous and multi-slice bounds.
- [Unrestricted correction cost](science/03-unrestricted-correction.md): Choi lower bound with exact saturation, finite spectrum, and comparison.
- [Physical meaning and limitations](science/04-physical-meaning.md): number-preserving simulations, local phase ramps, shot and calibration accounting.
- [Related work](references/RELATED_WORK.md): connection to probabilistic error cancellation, restricted information, and channel implementability.

## Learn the mathematics

The educational anchor is John Watrous, [*The Theory of Quantum Information*](https://cs.uwaterloo.ca/~watrous/TQI/) (Cambridge University Press, 2018). Begin with the [learning route](learning/README.md), then use the [anchor bridge](learning/anchor_bridge.md) and [30 milestones](learning/milestones.md) (12 background and 18 project targets). The anchor provides foundations; the exact interpolation and finite-sector formulas are developed in the scientific pages.

## Reproduce

See [the verification guide](verification/README.md). With Python and the listed dependencies:

```sh
python -m pip install -r verification/requirements.txt
python verification/run_all.py
```

The suite checks finite moment constraints, primal-dual optimization, exact rational witnesses, block lower bounds, spectral multiplicities, Jordan channels, asymptotic examples, and interacting multi-slice dynamics. Finite numerical checks complement the proofs; they do not replace them.

## Scope and remaining questions

The exact cost comparisons assume a single calibrated independent-dephasing slice with ideal allowed corrections and a preserved sector. Extension to heterogeneous rates and multiple number-preserving slices gives constructive upper bounds, not an optimal multi-slice theorem. General CPTP branches need not be cheap to synthesize. Efficient synthesis at higher particle number, finite-width real-mask optima beyond one excitation, robustness to correlated noise and leakage, and fair end-to-end comparisons are open directions here.

## Purpose and contact

This repository serves as a record of the work and a guide for the author’s self-directed learning. For discussion or potential collaboration, please contact Ruge Lin at [gogoko699@gmail.com](mailto:gogoko699@gmail.com).
