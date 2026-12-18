# Fixed-excitation dephasing and the mitigation task

## Encoded system

Let $`m`$ be the number of two-level sites and $`k`$ the number of excitations. We work in the fixed-number subspace

```math
\mathcal H_{m,k}=\mathrm{span}\{\lvert x\rangle:x\in\{0,1\}^m,\ |x|=k\},
\qquad d=\binom{m}{k},
```

where $`|x|`$ is Hamming weight. Assume $`1\leq k\leq m/2`$. Complementing all bits gives the same dephasing and sign-mask problem when there are fewer holes than particles. The empty and full sectors are one-dimensional, so there is no nontrivial coherence to mitigate.

At a designated noise slice the noise is independent local dephasing,

```math
\mathcal D=\mathcal D_1\circ\cdots\circ\mathcal D_m,\qquad
\mathcal D_i(\rho)=
\frac{1+e^{-2\lambda_i}}{2}\rho+
\frac{1-e^{-2\lambda_i}}{2}Z_i\rho Z_i,
\quad \lambda_i\geq 0 .
```

The noise rates $`\lambda_i`$ are known integrated, dimensionless rates. Define the inverse single-hit attenuation $`t_i=e^{2\lambda_i}`$. In particular,

```math
\mathcal D(\lvert x\rangle\langle y\rvert)
=\left(\prod_{i\in x\oplus y}t_i^{-1}\right)
\lvert x\rangle\langle y\rvert .
```

Here $`x\oplus y`$ denotes the support of the bitwise XOR. Since $`|x|=|y|=k`$, this support has even cardinality at most $`2k`$. All those even cardinalities occur: if $`S`$ has size $`2j\leq 2k`$, split it into disjoint sets $`A`$ and $`B`$ of size $`j`$, and select a common set $`C`$ of size $`k-j`$ outside $`S`$. The assumption $`m\geq 2k`$ guarantees room for $`C`$. The strings with supports $`A\cup C`$ and $`B\cup C`$ have difference support $`S`$.

This is an exact kinematic consequence of number conservation, not a bound on the ordinary geometric light cone. Interactions may be arbitrary within the fixed-number subspace.

## Allowed correction controls

In the basic model, a correction mask is a product of local $`Z`$ gates. Write $`s=(s_1,\ldots,s_m)\in\{-1,+1\}^m`$ and

```math
U_s=\prod_{i:s_i=-1} Z_i,
\qquad \mathcal U_s(\rho)=U_s\rho U_s^\dagger .
```

We may sample correlated masks using shared classical randomness. A real signed distribution $`q(s)`$ need not be nonnegative. It is a quasiprobability decomposition, with

```math
\mathcal R_q=\sum_s q(s)\mathcal U_s,
\qquad \Gamma(q)=\sum_s |q(s)|.
```

We require exact cancellation as a **channel on the entire fixed-excitation sector**:

```math
\mathcal R_q\circ\mathcal D\big|_{\mathcal H_{m,k}}=\mathrm{Id}.
```

This requirement is stronger than matching one expectation for one known input. It permits a single calibrated correction rule to work with an unknown input, possibly entangled with a reference, any number-preserving circuit before and after the designated slice, and any bounded final measurement. It does not claim optimality for a known, fixed observable or for all possible error-mitigation protocols.

The diagonal action of every $`\mathcal U_s`$ yields the exact necessary and sufficient conditions

```math
\boxed{\displaystyle
\sum_s q(s)\prod_{i\in S}s_i=\prod_{i\in S}t_i
\quad\text{for every even }S\subseteq[m],\ |S|\leq 2k.}
```

The empty set demands $`\sum_s q(s)=1`$. No odd moments are constrained. The conditions follow by testing the matrix-unit basis of the sector; equality on that basis is equivalent to equality on all operators supported there, including those entangled with a reference.

The Pauli-mask optimum is the smallest $`\Gamma(q)`$ subject to these equations. A finite linear program over signed masks expresses it exactly, but a direct enumeration has exponentially many variables. The symmetric constructions of the next section avoid that enumeration.

## Sampling cost and comparator

For an observable with $`\|O\|_\infty\leq 1`$, one unbiased trial proceeds as follows.

1. Sample a mask $`s`$ with probability $`|q(s)|/\Gamma(q)`$.
2. Apply its local phase flips after the designated noisy slice, complete the original circuit, and measure the required observable, obtaining an outcome $`Y\in[-1,1]`$.
3. Return $`\Gamma(q)\,\mathrm{sgn}(q(s))Y`$.

Its expectation is the noiseless target expectation; its absolute value is at most $`\Gamma(q)`$. Thus $`N\geq 2\Gamma(q)^2\epsilon^{-2}\ln(2/\eta)`$ independent trials suffice for additive error $`\epsilon`$ with failure probability at most $`\eta`$ by Hoeffding's inequality. The square of the norm is the standard worst-case sampling overhead of this estimator. That is distinct from a lower bound on sample complexity for unrestricted quantum experiments.

Conventional separate cancellation inverts the entire single-site channel using coefficients

```math
\mathcal D_i^{-1}=\frac{1+t_i}{2}\,\mathrm{Id}
+\frac{1-t_i}{2}\,\mathcal U_{Z_i}.
```

Taking their product has coefficient norm $`\prod_i t_i`$, or $`t^m`$ for identical rates $`t_i=t`$. It restores every physical coherence, including those outside the sector.

A matched restriction is important: comparison with independent signed blocks will be against decompositions that only need to restore the very same sector, rather than demanding that our comparator restore unnecessary coherences.

## Assumptions and boundaries

- The dephasing occurs at the named slice, is independent across sites, and has known rates. The constructive mask scheme uses their calibrated values.
- Ideal operations before and after the slice preserve the sector. The input may be an arbitrary state of the sector, not merely a stabilizer state.
- The inserted local phase flips are ideal or are effectively calibrated implementations whose insertion does not alter the assumed noise. Ordinary phase-frame control can help satisfy this premise on suitable hardware, but the premise is not guaranteed on every device.
- We neither postselect runs nor add protected quantum memory. Computational cost of choosing a mask is accounted for separately from the shot cost. Hardware noise learning, state preparation, readout errors and any other noise channels are not included in this isolated dephasing model.
- If mask implementation changes the physical channel, or errors take the state out of the fixed-number sector, the exact result need not hold. For example, if the actual circuit channel for every mask differs in diamond norm by at most $`\delta`$ from the model, its contribution to the mitigation bias for $`\|O\|_\infty\leq1`$ is bounded by $`\Gamma(q)\delta`$. This coarse bound follows by summing the signed channel errors. It does not assert that $`\delta`$ remains small as the circuit grows.

The single-slice model is the main setting for exact control-cost comparisons. The same moment method also gives a constructive upper bound for a number-preserving circuit with several such slices.
