# Educational anchor and source-to-project bridge

## Selected source

John Watrous, *The Theory of Quantum Information*, Cambridge University Press, 2018. DOI: [10.1017/9781316848142](https://doi.org/10.1017/9781316848142). The [author's book page](https://cs.uwaterloo.ca/~watrous/TQI/) provides a [standard-layout manuscript](https://cs.uwaterloo.ca/~watrous/TQI/TQI.pdf) for personal use. Section numbers and printed starting pages below are verified against that manuscript (not the PDF viewer's page index). The [publisher's book record](https://www.cambridge.org/core/books/theory-of-quantum-information/AE4AA5638F808D2CFEB070C55431D897) identifies the 2018 edition.

This source covers both the physical channels used by the local-mask construction and the operator geometry needed for its unrestricted-channel converse. That makes it possible to learn the two correction models in a common mathematical language. There is no need to read the entire textbook first.

## Reading connections

| Watrous section (printed starting pages) | Ideas to take into this project | Project connection |
|---|---|---|
| 1.1.2 (8), 1.1.3 (24) | Linear operators, orthogonal subspaces, spectral decompositions, trace norm | Matrix units on the fixed-number sector; positive and negative parts of the inverse Schur kernel. |
| 1.2.1 (35), 1.2.2 (47) | Convexity, probability, expectations, independent random variables | Signed combinations are not physical probability mixtures; conditional independent masks and classical estimation. |
| 2.1.2 (61), 2.1.3 (67) | Density matrices, joint states, purifications | A state may remain in one number sector while being entangled with a reference; correctness of a linear map is stronger than correcting populations. |
| 2.2.1 (72), 2.2.2 (77), 2.2.3 (91) | Quantum channels, positivity, trace preservation, Choi and Kraus representations | Express dephasing as a physical channel and its inverse as a linear but generally nonphysical map. Theorem 2.22 supplies the Choi criterion for complete positivity. |
| 2.3.1 (100), 2.3.2 (105) | Measurement descriptions and outcome probabilities | Construct an estimator by combining individual valid experimental outcomes with signed classical weights. |
| 3.1.1 (125), 3.3.2 (166), 3.3.3 (175) | Trace norm, completely bounded trace norm, and distances between channels | Bound the norm of an inverse via a maximally entangled test; control deviations of imperfect correction operations with a reference-aware channel norm. |
| 4.1.1 (202), 4.1.3 (219) | Mixed-unitary channels and entrywise Schur maps | View masks as diagonal conjugations; identify the inverse kernel and use the positive-semidefinite, unit-diagonal criterion for physical Schur channels. |

## From a general channel to a fixed-number inverse

Let the number of sites be $`m`$ and the number of excitations be $`k`$. The computational basis of the sector $`\mathcal H_{m,k}`$ is indexed by subsets $`x\subseteq\{1,\ldots,m\}`$ of size $`k`$, so its dimension is $`d=\binom{m}{k}`$. Write $`E_{xy}=|x\rangle\langle y|`$ for its matrix units. These are a linear basis of operators on the sector. Consequently, correcting every matrix unit suffices to correct every state supported there, even when it is entangled with an untouched reference.

Independent dephasing multiplies a coherence $`E_{xy}`$ by $`t^{-|x\triangle y|}`$ when the homogeneous inverse factor is $`t>1`$. In Watrous's Choi notation, the inverse map is the Schur multiplier with kernel $`Q_{xy}=t^{|x\triangle y|}`$. Its action fixes all diagonal entries but enlarges off-diagonal coherence. The inverse need not be a channel; one must represent it as a signed sum of physical correction channels, and apply the signs only to the measured data.

The fixed-number promise is crucial: $`|x\triangle y|\le 2k`$. This reduces the required inverse factors to a bounded family of low-order moments rather than every moment on the full $`m`$-qubit space. The exact promise and correction interface are given in the [model](../science/01-model.md).

## From mixed unitary channels to signed masks

A mask $`s\in\{-1,+1\}^m`$ indicates whether each site receives a Pauli $`Z`$ phase. Its channel multiplies $`E_{xy}`$ by the product of mask signs over $`x\triangle y`$. A real signed coefficient function is allowed in the mathematical inverse, but a physical run samples its absolute weights and records its sign. If $`q_s`$ denotes the coefficient, the total coefficient norm is $`\Gamma=\sum_s |q_s|`$. Under the standard estimator convention, sample mask $`s`$ with probability $`|q_s|/\Gamma`$ and multiply the measured value by $`\Gamma\,\mathrm{sgn}(q_s)`$.

This is where textbook probability and channels meet the new construction: the required even moments are polynomial in the square of the conditional sign bias. Interpolating at the shifted Chebyshev extrema in the unit interval evaluates those polynomials at $`t^2>1`$, beyond the allowed interval. A degree-$`k`$ interpolation covers every required even moment through degree $`2k`$. One globally shared classical choice selects the conditional bias, while the individual mask decisions can be drawn independently given that choice. The [mask analysis](../science/02-pauli-masks.md) supplies the interpolation proof, the dual witnesses and the coordination obstruction. These are not results asserted by Watrous.

### A complete two-site illustration

With one excitation on two sites, consider input $`(|10\rangle+|01\rangle)/\sqrt{2}`$. The observable exchanging the two basis states has ideal expectation one; dephasing reduces it to $`t^{-2}`$. In a positive-weight branch, use no phase operation; in a negative-weight branch, use $`Z`$ on just one site. Set the signed weights to

```math
c_+=\frac{1+t^2}{2},\qquad c_-=\frac{1-t^2}{2}.
```

They sum to one. Their signed difference is $`t^2`$, so they multiply the damped coherence by the exact inverse factor. Both experimental branches remain in the one-excitation sector. Draw the branch with probability proportional to its absolute coefficient and rescale its measured $`\pm1`$ outcome by the signed norm $`\Gamma=t^2`$. The mean returns the ideal observable without postselection; the second moment is $`\Gamma^2`$. For larger sectors the same idea requires one signed law meeting many moments simultaneously, which motivates the global mask construction.

## From Choi matrices to an unrestricted inverse cost

Watrous represents a map $`\Phi`$ by the unnormalized operator $`J(\Phi)=\sum_{x,y}\Phi(E_{xy})\otimes E_{xy}`$. The corresponding normalized Choi operator comes from applying $`\Phi`$ to half of a maximally entangled state. For a Schur inverse, it is isometric to $`Q/d`$ through the embedding $`|x\rangle\mapsto|x\rangle|x\rangle`$. Every physical completely positive trace-preserving correction map yields a positive, unit-trace normalized Choi state. The triangle inequality therefore lower-bounds the total signed coefficient norm by $`\|Q\|_1/d`$.

The [unrestricted-correction analysis](../science/03-unrestricted-correction.md) goes beyond that lower bound. Permutation symmetry of a homogeneous fixed-number sector makes the diagonal entries of the positive and negative spectral parts of $`Q`$ constant. Their suitable normalization gives actual Schur channels and closes the converse. The spectrum of the resulting subset-intersection matrix then yields explicit costs. The Choi and Schur criteria are textbook foundations; constructing this sector-specific attaining decomposition, and evaluating its eigenvalues and comparison with Pauli masks, belong to this project.

## From real masks to a continuous phase torus

Watrous §§1.2.1–1.2.2 (convexity and mixtures) and §4.1.1 (mixed-unitary channels) also support the intermediate control model. In the complete two-excitation sector on five sites, a local phase correction contributes the phase product at the occupied pair; permuting sites and conjugating the phases uniformly converts its action into two real coherence multipliers. They are determined by

```math
P=\left|\sum_j z_j\right|^2,\qquad
Q=\left|\sum_{i\lt j}z_i z_j\right|^2,\qquad |z_j|=1.
```

Here $`Q`$ is a scalar symmetric moment, not the inverse-kernel matrix used in the preceding section. Real masks supply only three possible moment points, but local phases give a continuous feasible set. An affine real functional bounded by one on that whole set gives a lower bound on the signed weight norm. The [five-site theorem](../science/05-local-phase-optimum.md) derives a sharp bound via phase stationarity and proves it is saturated by three explicitly twirled phase patterns. Thus local phases strictly improve over real signs but still cannot attain the arbitrary-channel norm, for any homogeneous $`t>1`$ in this sector. Watrous supplies the channel and convexity framework, not this sharp five-phase inequality.

## What the learning route does not assume

- The signed inverse is an estimator construction, not a physical deterministic channel that reverses dephasing.
- The noise rates are supplied or calibrated. Neither the textbook nor the correction method promises free characterization of the device.
- The sector condition does not diagnose dephasing through number measurements; no leakage postselection is part of the model.
- A signed-norm bound controls the stated estimation scheme. It is not by itself a sample-complexity lower bound for every conceivable estimator.
- The unrestricted-channel comparison prices signed norm, not the subsequent cost of compiling a general channel. Local Pauli masks and local unit-modulus phases require different control interfaces; neither should be equated with an arbitrary sector channel.

Complete the [milestone map](milestones.md) to connect these foundations, the new construction and the exact scope of the result. See [physical meaning](../science/04-physical-meaning.md) for practical modeling and resource boundaries.
