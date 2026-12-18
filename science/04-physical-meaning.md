# Physical meaning, implementations, and resource boundaries

The [five-site two-excitation optimum](05-local-phase-optimum.md) shows that the coincidence of local-phase and general-channel costs in the one-excitation example does not persist for every sector. For each nonzero homogeneous dephasing strength on five sites with two excitations, the local optimum is strictly between the unrestricted and real-mask costs. The attaining sampler selects one of three phase patterns, permutes its sites uniformly using shared randomness, and applies the chosen five local phases; no ancilla or entangling correction is needed.

The main distinction is between the number of **available dephasing locations** and the number of locations that can attenuate a **single allowed coherence**. This distinction is physical: a system with $`m`$ sites and a fixed number $`k`$ of excitations may have coherences between configurations on distant sites, yet their two occupation strings differ in at most $`2k`$ positions. One coordinated signed ensemble can restore the expectations associated with all those coherences, using a common channel decomposition.

## 1. A number-conserving simulation

Let $`n_i=(I-Z_i)/2`$ be the occupation operator, and consider a simulation with ideal number-preserving gates, for example slices of evolution under

```math
H=\sum_{i\lt j}J_{ij}(X_iX_j+Y_iY_j)
  +\sum_i v_i n_i+\sum_{i\lt j}V_{ij}n_i n_j.
```

Take the coefficients real. The exchange terms preserve the total occupation $`N=\sum_i n_i`$, as do the diagonal terms. A circuit can implement each exchange pair as a number-preserving two-site gate and separate the evolution into exchange and diagonal layers. The theorem applies to a calibrated dephasing slice at a boundary where the ideal operations preserve the fixed sector $`N=k`$. It does **not** identify the noise within an arbitrary native compilation of this simulation with the boundary noise.

For homogeneous independent dephasing of strength $`\lambda\geq0`$ at such a boundary, write $`t=e^{2\lambda}`$. The coherence $`\lvert x\rangle\langle y\rvert`$ has its amplitude reduced by $`t^{-|x\triangle y|}`$. For instance, the two components of

```math
\frac{\lvert i\rangle+\lvert j\rangle}{\sqrt2}
```

in the one-excitation register differ only at sites $`i,j`$. The off-diagonal coherence is multiplied by $`t^{-2}`$. Across any pair of sites the same multiplier must be inverted; correcting only one designated pair is not universal mitigation. A mask $`\prod_{i:s_i=-1}Z_i`$, with signs $`s_i\in\{-1,1\}`$, acts on that coherence by $`s_i s_j`$. Coordinating the signs across the entire experiment therefore addresses every pair, although each individual mask contains only local gates.

The same reasoning survives entanglement with an untouched reference system. The signed channel identity is an identity on the full operator space of the particle-number sector, not merely on one supplied input, one measured observable, or one classical mixture of occupation strings.

## 2. Why excitation-number verification is insufficient

Every dephasing event $`Z_i`$ commutes with $`N`$. A projective check of the number sector always passes both an ideal state in that sector and the state after this dephasing. Consequently postselecting that check does not restore the lost off-diagonal elements. The mitigation studied here addresses **within-sector** noise, which cannot be detected by merely checking the conserved particle number.

This is not an argument against symmetry verification. Leakage, relaxation, or other errors that move the state out of the sector are different errors and should be treated with a model that accounts for them.

## 3. Real masks and general channel corrections

The implementable real-mask ensemble contains only products of $`I`$ and $`Z`$. It requires classical coordination of local decisions, not a quantum gate connecting distant sites. In the one-excitation sector, write

```math
b=\frac{1+(m-1)t^2}{m},
\qquad a=\frac{m\bmod 2}{m}.
```

The [exact minimum signed norm for the real masks](02-pauli-masks.md#the-one-excitation-sector-exact-finite-size-optimum) is

```math
\Gamma_{\mathrm{Pauli}}
=2\frac{b-a^2}{1-a^2}-1.
```

By contrast, the [minimum signed norm for arbitrary ideal CPTP corrections](03-unrestricted-correction.md#one-particle-exact-parity-dependent-comparison) acting on the sector is $`\Gamma_{\mathrm{all}}=2b-1`$. The models coincide for even $`m`$; for odd $`m\geq3`$ and $`t>1`$, complex phases reduce the norm by the strictly positive amount

```math
\Gamma_{\mathrm{Pauli}}-\Gamma_{\mathrm{all}}
=\frac{2a^2(b-1)}{1-a^2}.
```

There is a simple realization of the latter norm even when $`m`$ is odd. Index the physical sites by $`j\in\{0,\ldots,m-1\}`$. Define the discrete Fourier phase ramps on the one-excitation basis by

```math
D_\ell\lvert j\rangle
=e^{2\pi i\ell j/m}\lvert j\rangle,
\qquad \ell=1,\ldots,m-1.
```

Such a ramp is implemented by single-site occupation phases $`\prod_j e^{2\pi i\ell j n_j/m}`$, or equivalently single-qubit $`Z`$-axis rotations up to global phases. This uses the Fourier characters themselves, not a quantum Fourier-transform circuit. Their uniform random mixture

```math
\mathcal F(\rho)=\frac1{m-1}
  \sum_{\ell=1}^{m-1}D_\ell\rho D_\ell^\dagger
```

acts trivially on the populations and multiplies every off-diagonal element by $`-1/(m-1)`$, since the complete discrete Fourier sum on unequal sites vanishes. The signed combination

```math
\mathcal C=b\,\mathcal I-(b-1)\,\mathcal F
```

therefore leaves all populations unchanged and multiplies each off-diagonal element by

```math
b+\frac{b-1}{m-1}=t^2.
```

It attains the general-channel optimum using identity and product phase ramps alone. This supplies a physical explanation of the odd-size separation: balanced real phases cannot attain the zero total sign sum available to the nontrivial Fourier phase ramps on an odd number of sites. A shot needs one classical branch choice, and, on the negative branch, one uniform integer from $`1`$ to $`m-1`$ and at most $`m`$ local phases.

The general fixed-$`k`$ optimum is a statement about the signed norm over *all* sector-preserving CPTP corrections. Its abstract Schur-channel implementation via positive and negative spectral parts does not by itself supply an efficient native circuit for arbitrary $`k`$. The real-mask protocol instead gives the explicit local-control implementation, and the two optima concern different allowed operation classes. The Fourier ramp construction above is a special case where the general optimum is also accessible by local physical controls, subject to calibration.

## 4. What the signed norm buys

For a Hermitian observable $`O`$ with spectral norm at most one, let $`Y\in[-1,1]`$ be the outcome of measuring it on a masked noisy run. If the signed coefficients are $`q_s`$, sample the mask $`s`$ from $`\lvert q_s\rvert/\Gamma`$, where $`\Gamma=\sum_s\lvert q_s\rvert`$, and use the classical output

```math
X=\Gamma\,\mathrm{sgn}(q_s)Y.
```

In the conditional-mask construction one can instead sample the latent interpolation index with probability proportional to its absolute weight and then draw the mask. In that implementation the budget in the following estimates is the sum of the absolute *interpolation* weights (which can exceed the norm of the aggregated mask coefficients when different latent branches cancel). The unbiasedness proof works directly for the latent signed ensemble.

If the decomposition is exact, then the mean of $`X`$ equals the noiseless expectation. Its second moment is at most $`\Gamma^2`$; for a binary outcome $`Y\in\{-1,1\}`$, this second moment is exactly $`\Gamma^2`$. Averaging $`M`$ independent shots gives

```math
\Pr\bigl(\lvert\overline X-\mathbb E X\rvert\geq\epsilon\bigr)
\leq 2\exp\!\left(-\frac{M\epsilon^2}{2\Gamma^2}\right).
```

Thus $`M\geq 2\Gamma^2\epsilon^{-2}\ln(2/\eta)`$ suffices for additive sampling error $`\epsilon`$ at failure probability $`\eta`$. The coefficient-norm optima determine this signed-decomposition sampling budget. They do not automatically bound all possible estimators, including biased estimators, estimators tailored to a known input/observable pair, access to other experiments, and collective processing of several noisy outputs.

As one scale example, take one excitation, $`m=100`$, and an integrated local dephasing strength $`\lambda=0.05`$. Then $`t=e^{0.1}`$ and

| Single-slice correction | Signed norm | Squared norm |
| --- | ---: | ---: |
| Independent exact inverses on all 100 sites | $`e^{10}\approx 22026`$ | $`e^{20}\approx4.85\times10^8`$ |
| Coordinated real-mask inverse on the sector | $`1.43838`$ | $`2.06893`$ |

The second column follows from the exact even-size one-excitation formula. These are theoretical estimator budgets, not measured device performance or a guaranteed advantage over the best estimator for some chosen observable.

With fixed $`k`$, one identically calibrated slice admits the general bound $`\Gamma\leq T_{2k}(t)`$, independent of $`m`$, where $`T_r`$ is the degree-$`r`$ Chebyshev polynomial. This width independence must not be confused with efficiency as $`k`$ or the noise strength grows: $`T_r(t)=\cosh(r\,\mathrm{arcosh}(t))`$ for $`t\geq1`$.

## 5. Multiple slices and heterogeneous noise

For repeated slices, a ket-bra path through a circuit that stays in the $`k`$-excitation sector can encounter at most $`2k`$ mismatching sites per slice. For $`L`$ slices it encounters at most $`2kL`$ dephasing locations. The bounded-incidence construction therefore yields a common signed protocol with degree at most $`\min\{mL,2kL\}`$. Heterogeneous calibrated factors $`t_i`$ are allowed in that construction, with $`T=\max_i t_i`$ replacing the homogeneous value in its Chebyshev upper bound.

When each slice separately preserves the sector, one can alternatively compose the exact restricted inverse slice by slice. Its coefficient budget is at most the product of the slice budgets. In particular a single joint $`T_{2kL}(T)`$ upper bound is not necessarily better than this product; it is useful as a general bounded-incidence guarantee, not as a claim that cross-slice coordination always helps.

An ideal number-preserving gate may be internally implemented using gates that leave the sector at intermediate times. Such compilation and the timing of the calibrated noise locations determine whether the incidence promise remains valid. The particle-number argument does not license dropping arbitrary faults merely because the whole algorithm conserves number at its endpoints.

A low-weight Pauli-observable promise on arbitrary full-register inputs is a different restriction. Both models can be expressed through bounded-degree sign moments, but a low-weight observable need not be an operator supported on a fixed particle-number sector, and an observable confined to such a sector need not have low ordinary Pauli weight on the full register. In particular, arbitrary independent depolarizing noise can move occupations between sectors; the dephasing-sector inverse is not a theorem for that noise model.

## 6. Error and implementation accounting

For each physical mask branch, suppose its actual noisy experimental channel differs from the idealized calibrated branch by at most $`e`$ in the unhalved diamond norm, restricted to allowed inputs and allowing an untouched reference. The triangle inequality for the signed combination gives

```math
\left\|\sum_s q_s\widetilde{\mathcal E}_s
     -\sum_s q_s\mathcal E_s\right\|_\diamond
\leq \sum_s\lvert q_s\rvert e
=\Gamma e.
```

Consequently an observable of norm at most one has absolute systematic bias at most $`\Gamma e`$. This is a conservative robustness guarantee, separate from the sampling bound. If a physical branch has independently bounded per-operation channel discrepancies, a sum of those discrepancies is a valid upper bound on $`e`$; no claim of cancellation of these discrepancies is implicit.

For example, on a single site the dephasing channel is the mixture of $`\mathcal I`$ and conjugation by $`Z`$, with $`Z`$ probability $`(1-e^{-2\lambda})/2`$. Two nonnegative fitted strengths $`\lambda,\widehat\lambda`$ differ in unhalved channel diamond norm by

```math
\lvert e^{-2\lambda}-e^{-2\widehat\lambda}\rvert
\leq 2\lvert\lambda-\widehat\lambda\rvert.
```

The sum over relevant physical locations supplies one sufficient calibration bound. It can be pessimistic at large width; a width-independent coefficient norm does not establish a width-independent calibration error. Mask-dependent noise, leakage, gate imperfections, unmodeled correlations, temporal drift, and readout errors require their own evidence or bounds.

The constructive sampler costs $`O(m)`$ classical sign decisions per slice, or $`O(mL)`$ across $`L`$ slices. Conditional independent signs and the single shared classical branch variable do not require QRAM or enumeration of $`2^m`$ masks. The local correction operations may be implemented as frame updates or virtual phases when the hardware and compiled gate sequence support that; otherwise their native control costs and their errors must be counted. Calibration experiments, preparation, the number-conserving simulation circuit, all measurement settings for the desired observable, classical processing and gate synthesis are additional resources.

A signed sum is not a physical recovery channel that restores an unknown specimen in one run. Its output is a classical expectation estimate, built from repeated supplied preparations. There is no assertion of a quantum speedup, fault-tolerance threshold, or an end-to-end hardware advantage. In particular, a fixed-$`k`$ pure sector has dimension $`\binom{m}{k}`$, polynomial in $`m`$ when $`k`$ is fixed, so one must compare against applicable classical simulation before making any advantage claim.

For a precise comparison with existing noise-learning, information-filtering and mitigation work, see [related work](../references/RELATED_WORK.md).
