# Exact costs for coordinated Pauli masks

For the exact finite five-site, two-excitation real-mask optimum and its strict separation from arbitrary local phases, see [the five-site theorem](05-local-phase-optimum.md). The general mask results and interpolation below are unchanged.

## The one-excitation sector: exact finite-size optimum

Assume identical rates, write $`t=e^{2\lambda}\geq1`$, and take $`k=1`$, $`m\geq2`$. All and only the nontrivial correction constraints are the pair moments

```math
\sum_s q(s)s_i s_j=t^2\quad (i\ne j),
\qquad \sum_s q(s)=1 .
```

Define the mask magnetization and its smallest attainable absolute value,

```math
X(s)=\frac{1}{m}\sum_{i=1}^m s_i,
\qquad
a=\begin{cases}0,&m\text{ even},\\1/m,&m\text{ odd}.\end{cases}
```

Writing signed averaging as $`L_q(f)=\sum_s q(s)f(s)`$, expansion of $`X^2`$ forces

```math
L_q(X^2)=b=\frac{1+(m-1)t^2}{m}.
```

Every mask obeys $`a^2\leq X(s)^2\leq1`$. Therefore the function

```math
P(s)=\frac{2(X(s)^2-a^2)}{1-a^2}-1
```

has $`|P(s)|\leq1`$. Its forced signed average is a lower bound for the coefficient norm:

```math
\Gamma(q)\geq L_q(P)
=\frac{2(b-a^2)}{1-a^2}-1 .
```

This bound concerns **all** admissible signed real Pauli masks, whether or not exchangeable.

For achievability, let

```math
c=\frac{b-a^2}{1-a^2}\geq1 .
```

Assign positive coefficient $`c`$ to the all-positive mask; assign total negative coefficient $`1-c`$ uniformly among masks with $`|X|=a`$. The decomposition has total signed mass one and $`L_q(X^2)=b`$. It is exchangeable, so all off-diagonal pair moments coincide. Expanding $`X^2`$ then fixes each pair moment to $`t^2`$. All constraints are satisfied. Positive and negative supports are disjoint, so the coefficient norm attains the lower bound.

Consequently,

```math
\boxed{\displaystyle
\Gamma^{\rm Pauli}_{m,1}(t)=
\frac{2(b-a^2)}{1-a^2}-1 .}
```

For even $`m`$ this is $`2b-1`$. For odd $`m`$ the difference from $`2b-1`$ is $`2a^2(b-1)/(1-a^2)`$. Both converge to $`2t^2-1`$ as $`m\to\infty`$. The exact sampling rule requires only an all-positive mask or a randomly chosen nearly balanced mask, not a lookup table of exponentially many strings. In each selected branch one may randomize using a uniform subset of the specified size.

The parity effect is physical: a balanced real sign mask is impossible when the number of sites is odd.

## Fixed particle number: an asymptotically sharp norm

The even moments in the fixed-$`k`$ sector have a useful exact interpolation representation. Denote the first-kind Chebyshev polynomial of degree $`k`$ by $`T_k`$.

### Upper bound and sampling rule

Use the $`k+1`$ distinct interpolation nodes

```math
u_j=\frac{1+\cos(j\pi/k)}{2},\quad j=0,\ldots,k ,
\qquad w_j=\prod_{\ell\ne j}\frac{t^2-u_\ell}{u_j-u_\ell}.
```

They lie in $`[0,1]`$, and the Lagrange weights evaluate any degree-$`k`$ polynomial at $`t^2`$:

```math
\sum_{j=0}^k w_j u_j^p=t^{2p},\qquad p=0,\ldots,k .
```

Conditional on node $`u_j`$, draw site signs independently with mean $`\sqrt{u_j}`$, defining a probability distribution $`p_j(s)`$. Use the signed mixture $`q(s)=\sum_j w_j p_j(s)`$. For every $`S`$ with $`|S|=2p\leq 2k`$,

```math
L_q\left(\prod_{i\in S}s_i\right)
=\sum_j w_j u_j^p=t^{2p}.
```

Thus this construction gives exact cancellation in the entire sector.

For $`t>1`$ the weights have sign $`(-1)^j`$, since nodes decrease with $`j`$ while all numerator factors are positive. The polynomial $`T_k(2u-1)`$ takes value $`(-1)^j`$ at node $`u_j`$. Hence

```math
\sum_j |w_j|=\sum_j w_j(-1)^j=T_k(2t^2-1)=T_{2k}(t).
```

The last identity is Chebyshev composition. When $`t=1`$ the correction is simply the identity.

Sampling this signed mixture directly requires only a choice of node with probability $`|w_j|/T_{2k}(t)`$, followed by $`m`$ local sign choices. The output is weighted by $`T_{2k}(t)\,\mathrm{sgn}(w_j)`$. The mixture yields an explicit unbiased estimator with bounded magnitude $`T_{2k}(t)`$, and the underlying mask distribution has coefficient norm no greater than that bound.

The classical controller needs the $`k+1`$ node weights, computed once, and linear-in-$`m`$ random choices per run; local phase flips act in parallel at the slice. No full-space error inverse or numerical solution of an exponential-size mask program is required.

### Matching asymptotic lower bound

Take any exact real mask decomposition on $`\mathcal H_{m,k}`$. For fixed $`k,t`$ with $`m\geq2k`$, define again $`X=m^{-1}\sum_i s_i`$ and write

```math
F_k(X)=T_k(2X^2-1)=\sum_{p=0}^k A_p X^{2p}.
```

For every mask $`|F_k(X)|\leq1`$.

For a given $`p`$, expand $`X^{2p}`$ as an average over ordered tuples of $`2p`$ site indices. A tuple with all distinct indices has signed expectation $`t^{2p}`$ by the sector constraints. If an index occurs more than once, use $`s_i^2=1`$ to reduce the product to an even-sized subset of cardinality at most $`2p`$. Its expectation is also fixed by the constraints and lies between $`1`$ and $`t^{2p}`$. The fraction of tuples with a repeated index is at most $`\binom{2p}{2}/m`$ by a union bound. Therefore

```math
\left|L_q(X^{2p})-t^{2p}\right|
\leq\frac{\binom{2p}{2}t^{2p}}{m}.
```

(For $`p=0`$ the error is zero.) Since $`|F_k(X)|\leq1`$, we get

```math
\begin{aligned}
\Gamma(q)&\geq L_q(F_k(X))\\
&\geq T_{2k}(t)-\frac{C_{k,t}}{m},\\
C_{k,t}&=\sum_{p=1}^k |A_p|\binom{2p}{2}t^{2p}.
\end{aligned}
```

This bound holds for arbitrary signed real masks, including highly nonuniform correlated distributions. Together with the explicit upper construction it establishes

```math
\boxed{\displaystyle
\lim_{m\to\infty}\Gamma^{\rm Pauli}_{m,k}(t)=T_{2k}(t)
\quad\text{for fixed }k,t .}
```

No uniform limit as $`k`$ grows with $`m`$ follows from this proof. In particular the constant $`C_{k,t}`$ may grow quickly with $`k`$. The finite upper bound still applies in every allowed sector. For fixed $`t>1`$ it is exponential in $`k`$, not in the number of sites.

## Independent bounded blocks cannot attain the constant-site law

Consider the same universal sector correction, but constrain $`q`$ to factor into independent signed distributions on blocks of sites with sizes at most $`B`$. Internal correlations within each block are unrestricted. Let $`g`$ be the number of blocks, and assume $`g\geq3`$.

Since the total signed mass is one, each block factor has nonzero signed mass. We can divide each factor by its signed mass without changing the product or its total coefficient norm; hence every factor may be normalized to signed mass one. Denote the signed first moment of site $`i`$ in its factor by $`\mu_i`$.

In any nontrivial sector with $`1\leq k\leq m/2`$, every pair constraint is compulsory. For sites in different blocks, independence gives

```math
\mu_i\mu_j=t_it_j .
```

With positive $`t_i`$ and at least three blocks, take any three sites in three different blocks. Setting $`r_i=\mu_i/t_i`$ yields $`r_i r_j=r_j r_\ell=r_\ell r_i=1`$, so each ratio is the same sign $`+1`$ or $`-1`$. Every other site is linked by cross-block constraints to these three; consequently $`|\mu_i|=t_i`$ throughout.

The coefficient norm of a block is at least the absolute signed mean of any one of its bounded signs. Product norms multiply. Therefore an exact independently factored correction satisfies

```math
\Gamma(q)\geq\prod_{J\text{ block}}\max_{i\in J}t_i .
```

For uniform $`t>1`$ and fixed block size bound $`B`$, this is at least $`t^g\geq t^{\lceil m/B\rceil}`$. It proves an exponential separation from the coordinated-mask upper bound when $`k,t,B`$ are fixed. The comparison demands the very same sector-wide exact correction from both methods, and allows arbitrary intra-block correlations. The single-site case reproduces the usual product norm $`t^m`$.

It does not exclude task-specific estimators that need only one known observable, correlated sampling across the blocks, or stronger physical correction primitives; those are different admissible control models.

## Heterogeneous rates and multiple slices: a constructive extension

The interpolation principle also supplies a width-insensitive bound without assuming identical rates. For a single slice let $`\tau=\max_i t_i`$. Use the same nodes and weights, now evaluating at $`\tau^2`$, and conditionally draw sign $`i`$ with mean $`\sqrt{u_j}\,t_i/\tau`$. This is a valid sign bias in $`[0,1]`$. For an even support $`S`$ of size $`2p`$ the signed average is

```math
\left(\prod_{i\in S}\frac{t_i}{\tau}\right)
\sum_j w_j u_j^p=\prod_{i\in S}t_i .
```

Thus an exact upper bound is $`T_{2k}(\tau)`$.

Now suppose the circuit has $`L`$ such slices, interleaved with arbitrary operations preserving $`\mathcal H_{m,k}`$, with rates $`t_{\ell,i}`$ and $`\tau=\max_{\ell,i}t_{\ell,i}`$. Expand the circuit through the matrix units $`\lvert x\rangle\langle y\rvert`$ at every noisy slice. Each path has at most $`2k`$ hits per slice, always an even number, and at most $`2kL`$ hits in total. Use one shared interpolation node of degree $`kL`$ across all slices. Conditional on the node, draw all spacetime signs independently with means $`\sqrt{u_j}\,t_{\ell,i}/\tau`$. The same moment identity cancels the product attenuation of every path exactly. The result is an unbiased, possibly signed estimator with norm upper bound

```math
\Gamma\leq T_{2kL}(\tau).
```

This accounts only for the specified independent dephasing slices and assumes mask-independent implementation noise. It is a constructive bound, not an optimality theorem for multiple slices and not a guarantee for circuits with other error sources. The general attenuation-interpolation mechanism is shared with broader low-weight error-mitigation formulations; the exact finite-size sector optimum and the sector-wide control hierarchy above depend specifically on the fixed-excitation model.
