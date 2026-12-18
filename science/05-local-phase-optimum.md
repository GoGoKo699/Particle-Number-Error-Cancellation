# Exact local-phase cancellation on the complete two-excitation sector

The exact five-site result is developed here in full. Its signed-moment duality is connected to the [sister account in Pauli-Weight Error Cancellation](https://github.com/GoGoKo699/Pauli-Weight-Error-Cancellation/blob/main/science/fixed-sector-phase-bridge.md), which studies different inverse constraints for low-Pauli-weight observables under depolarizing noise. Neither the noise model nor the correction promise is identified with the other.

## Statement

Fix five qubits and the complete two-excitation sector, with basis indexed by the ten two-element subsets $`X\subseteq[5]`$. One homogeneous independent dephasing step has inverse

```math
\mathcal D_t^{-1}(|X\rangle\langle Y|)=t^{|X\triangle Y|}|X\rangle\langle Y|,\qquad t\ge1.
```

A local-phase correction is conjugation by the product $`\bigotimes_{j=1}^5\mathrm{diag}(1,z_j)`$, where $`|z_j|=1`$. Shared classical randomness is allowed; this local-phase class uses no ancillas, entangling gates, or postselection. The unrestricted CPTP comparator permits arbitrary ideal sector-preserving channels without assuming inexpensive local realizations. The cost is the sum of absolute real signed weights in an exact decomposition. The equality is required as a linear map on the full sector, hence also on states entangled with arbitrary references.

Let $`r=t^2`$, $`\eta=r-1`$, and define $`c_*`$ to be the unique root in $`[-1,1]`$ of

```math
g(c)=4c^3+15c^2+18c+3=0,
```

and

```math
\kappa=\frac{2(c_*+2)(c_*^2+c_*+3)}{2c_*+3}=2+3(1+c_*)^2.
```

Then the exact minimum costs with unrestricted CPTP correction channels, real product masks, and arbitrary unit-modulus product masks are, respectively,

```math
\begin{aligned}
\Gamma_{\mathrm{all}}(t)&=1+\frac{12}{5}\eta+\frac85\eta^2,\\
\Gamma_{\mathrm{real}}(t)&=1+\frac52\eta+\frac{15}{8}\eta^2,\\
\boxed{\Gamma_{\mathrm{local}}(t)}&=\boxed{1+\frac52\eta+\frac{15}{4(6-\kappa)}\eta^2}.
\end{aligned}
```

In particular, for $`t=5/4`$,

```math
\Gamma_{\mathrm{all}}=\frac{457}{160},\qquad
\Gamma_{\mathrm{local}}=\frac{15999-2464\kappa}{1024(6-\kappa)}
\approx2.98008610176914,\qquad
\Gamma_{\mathrm{real}}=\frac{6143}{2048}.
```

The feasible benchmark of cost $`52013/17408\approx2.98787913602941`$ is feasible but not optimal. For each $`t\gt 1`$, the exact local optimum is attained by the same three phase orbits:

```math
(1,1,1,1,1),\quad
(1,e^{i\theta_*},e^{i\theta_*},e^{-i\theta_*},e^{-i\theta_*}),\quad
(1,1,1,1,-1),
\qquad \cos\theta_*=c_*.
```

The first two have positive signed weights; the last has negative weight. At $`t=1`$ all costs are one.

## Twirled moment representation

Twirl each correction over all coordinate permutations and complex conjugation. The inverse is invariant under that twirl. A convex average of allowable corrections remains implementable with shared randomness and does not increase the cost. Let

```math
A=e_1(z)=\sum_jz_j,\qquad B=e_2(z)=\sum_{i\lt j}z_i z_j,
\qquad P=|A|^2,\ Q=|B|^2.
```

For a twirled correction there are exactly three real matrix-unit multipliers: $`1`$ for $`X=Y`$, $`a`$ when $`|X\triangle Y|=2`$, and $`b`$ when $`|X\triangle Y|=4`$. They satisfy

```math
a=\frac{P-5}{20},\qquad Q=10+60a+30b,
\quad b=\frac{Q-3P+5}{30}.
```

Indeed, in $`|A|^2`$ there are five diagonal terms and twenty ordered off-diagonal terms. In $`|B|^2`$ there are ten diagonal terms, sixty ordered terms corresponding to intersecting distinct two-subsets, and thirty ordered terms for disjoint two-subsets. Permutation averages assign equal means within those classes; conjugation makes the means real. Thus the exact signed moment constraints are

```math
\begin{aligned}
\sum_j w_j&=1,\\
\sum_j w_jP_j&=P_t=5+20r=25+20\eta,\\
\sum_j w_jQ_j&=Q_t=10+60r+30r^2\\
&=100+120\eta+30\eta^2.
\end{aligned}
```

These constraints match *every* matrix unit. Tensoring the resulting map identity with the identity on any reference preserves it for all joint inputs.

An affine functional $`d(P,Q)`$ satisfying $`|d(P,Q)|\le1`$ for every local phase choice gives a lower bound: $`d(P_{t},Q_{t})=\sum_{j}w_{j}d(P_{j},Q_{j})\le\sum_{j}|w_{j}|`$. This also holds for arbitrary randomized signed implementations, by integration. Such a bound certified over the whole phase torus is a dual certificate, not merely a finite-grid witness.

## Unrestricted benchmark

Let $`H`$ be the ten-by-ten inverse Schur-multiplier matrix, $`H_{X,Y}=t^{|X\triangle Y|}`$. Its Johnson-scheme eigenvalues are

```math
\lambda_0=1+6r+3r^2,\quad
\lambda_1=1+r-2r^2,\quad
\lambda_2=1-2r+r^2
```

with multiplicities $`1,4,5`$. For example, write $`H=(1-r^2)I+(r-r^2)A_J+r^2J`$, where $`A_J`$ is adjacency of the Johnson graph on two-subsets of five points and $`J`$ is all ones. The adjacency eigenvalues are $`6,1,-2`$; they follow from the two-subset incidence matrix $`N`$ whose rows are two-subsets, columns are points, and entries record membership. Specifically $`NN^\top=2I+A_J`$ and $`N^\top N=3I+J_5`$, giving eigenvalues $`8,3,0`$ of $`NN^\top`$ with the stated multiplicities.

The normalized Choi operator is the isometric embedding of $`H/10`$ under $`|X\rangle\mapsto |X\rangle|X\rangle`$. Each CPTP channel has a normalized positive Choi operator of trace one, so any signed CPTP decomposition costs at least $`\|H\|_1/10`$. This bound is attained: by permutation symmetry the positive and negative Jordan parts $`H_+,H_-`$ have constant diagonals. Dividing each nonzero part by its constant diagonal yields a positive semidefinite Schur correlation matrix with unit diagonal and hence a CPTP Schur channel. Their differences with the corresponding coefficients reconstruct $`H`$, with cost $`\|H\|_1/10`$. For $`\eta\ge0`$, the signs of the three eigenvalues are nonnegative, nonpositive, nonnegative, giving the stated unrestricted formula. At $`t=5/4`$, the eigenvalues are $`4531/256,-297/128,81/256`$, yielding $`457/160`$.

## Real-mask benchmark

The real masks $`z_j\in\{\pm1\}`$ fall, up to permutations and an irrelevant common sign, into three classes with zero, one, or two minus signs. Their $`(P,Q)`$ are

```math
(25,100),\ (9,4),\ (1,4).
```

The affine dual $`d=1-P/4+Q/16`$ has values $`+1,-1,+1`$ on these three points. The exact weights solving the moment equations are

```math
w_0=1+\frac54\eta+\frac5{16}\eta^2,\qquad
w_1=-\frac54\eta-\frac{15}{16}\eta^2,\qquad
w_2=\frac58\eta^2.
```

The matching signs establish optimality for all $`\eta\ge0`$. At $`t=5/4`$, the weights are $`7381/4096,-4095/4096,405/2048`$, giving $`6143/2048`$.

## A feasible three-orbit benchmark and its limitation

For $`\omega=e^{2\pi i/3}`$, one feasible benchmark twirls $`(1,1,1,1,1)`$, $`(1,1,\omega,-1,\omega^2)`$, and $`(1,1,1,1,-1)`$. The middle orbit has $`A=0`$ and $`B=-1`$ (use $`2B=A^2-\sum_j z_j^2`$), so the three points are

```math
(25,100),\ (0,1),\ (9,4).
```

At $`t=5/4`$, the signed weights in this order are

```math
\frac{62941}{34816},\quad \frac{405}{2176},\quad -\frac{34605}{34816}.
```

They satisfy the three moment constraints, with cost $`52013/17408`$. However, their interpolating affine dual with the required signs is

```math
d_0(P,Q)=\frac{383-99P+25Q}{408}.
```

Take $`z=(1,e^{i\theta},e^{i\theta},e^{-i\theta},e^{-i\theta})`$, $`\cos\theta=-1/4`$. Then $`P=0`$ and $`Q=25/16`$, giving $`d_0=1+225/6528\gt 1`$. Thus this interpolation is not a valid all-phase dual.

## All-phase inequality

Define

```math
F(z)=|B|^2-\kappa|A|^2,
\qquad M=100-25\kappa,\quad L=4-9\kappa.
```

We prove the uniform sharp bound

```math
\boxed{L\le F(z)\le M\qquad (z\in\mathbb T^5).}
```

### Choice and rigorous bracket of $`\kappa`$

On the family $`(1,e^{i\theta},e^{i\theta},e^{-i\theta},e^{-i\theta})`$ with $`c=\cos\theta`$,

```math
P(c)=(1+4c)^2,\quad Q(c)=(4c^2+4c+2)^2.
```

For $`-1\le c\lt 1`$,

```math
\frac{100-Q(c)}{25-P(c)}=K(c)
=\frac{2(c+2)(c^2+c+3)}{2c+3}.
```

The rational function extends continuously to $`c=1`$. Its derivative is

```math
K'(c)=\frac{2g(c)}{(2c+3)^2}.
```

The cubic derivative $`g'(c)=6(2c+3)(c+1)`$ is positive in $`(-1,1]`$, and $`g(-1/4)\lt 0\lt g(0)`$. Hence $`c_*\in(-1/4,0)`$ uniquely minimizes $`K`$ on $`[-1,1]`$; $`\kappa=K(c_*)`$. Since

```math
K(c)=\left(1+\frac1{2c+3}\right)(c^2+c+3),
```

we have the rational bracket

```math
\frac{33}{10}\le\kappa\le K(-1/5)=\frac{1278}{325}<4.
```

Consequently $`M\ge22/13\gt 0`$ and $`L\lt 0`$.

### Reduction of extrema to a finite number of multiplicity cases

The torus is compact and $`F`$ is smooth. At any global extremum all phase derivatives vanish. Write

```math
C=A\overline B-\kappa\overline A.
```

Setting each derivative to zero gives

```math
\mathrm{Im}(Cz_j-\overline B z_j^2)=0.
```

The unit circle relation $`\overline z_j=1/z_j`$ implies

```math
-\overline B z_j^4+Cz_j^3-\overline C z_j+B=0.
```

If $`B=0`$ and $`A=0`$, then $`F=0`$ lies within $`[L,M]`$. If $`B=0`$ but $`A\ne0`$, then every $`z_j`$ is on the same antipodal pair. For five phases the sum of these normalized signs is one of $`\pm1,\pm3,\pm5`$; the normalized second elementary symmetric polynomial $`(s^2-5)/2`$ cannot vanish. Thus the latter case is impossible.

When $`B\ne0`$, the quartic has at most four distinct roots, so the phase tuple contains at most four distinct phases.

### Four distinct phases

Suppose there are exactly four distinct phases, with one duplicate $`u`$. Let $`S`$ be the sum of the four distinct roots. From the quartic coefficients, their second elementary symmetric polynomial vanishes, and $`S=C/\overline B`$. Therefore

```math
A=S+u,\qquad B=uS,\qquad
u=\frac{\kappa\overline A}{\overline B}.
```

Removing the common phase $`u`$ (which preserves $`F`$), take $`u=1`$. Now $`B=A-1=\kappa A`$, hence $`A=1/(1-\kappa)`$ and $`B=\kappa/(1-\kappa)`$. The resulting value is

```math
F=\frac{\kappa}{\kappa-1}\le\frac{33}{23}<\frac{22}{13}\le M.
```

It is nonnegative, thus greater than $`L`$.

### At most three distinct phases: multiplicities $`(3,1,1)`$

By symmetry and common-phase invariance, write the tuple as $`(1,1,1,we^{i\theta},we^{-i\theta})`$, with $`|w|=1`$. Let $`c=\cos\theta`$, $`v=\mathrm{Re}w`$. The resulting polynomial is

```math
F=L+(36-4\kappa)c^2+12(4-\kappa)cv+12v^2.
```

The added quadratic is positive definite: its first diagonal coefficient is at least twenty, its second is twelve, and the off-diagonal coefficient has magnitude at most six. Thus its determinant is at least $`20\cdot12-6^2\gt 0`$. The minimum is $`L`$, and convexity on the square $`[-1,1]^2`$ bounds its maximum by the largest vertex value. Equal-sign vertices give $`M`$; opposite-sign vertices give $`4-\kappa\lt M`$.

### At most three distinct phases: multiplicities $`(1,2,2)`$

Write the tuple as $`(1,we^{i\theta},we^{i\theta},we^{-i\theta},we^{-i\theta})`$. Then

```math
A=1+4cw,\qquad B=4cw+(4c^2+2)w^2.
```

For fixed $`c`$, $`F`$ is affine in $`v=\mathrm{Re}w`$. Its extrema therefore occur at $`v=\pm1`$; changing $`c`$ to $`-c`$ accounts for the second endpoint. It is enough to bound

```math
f(c)=(4c^2+4c+2)^2-\kappa(1+4c)^2,
\qquad -1\le c\le1.
```

The upper bound follows directly from $`\kappa\le K(c)`$ and $`25-P(c)\gt 0`$ for $`c\lt 1`$; $`c=1`$ gives $`M`$ by direct substitution. Equality also occurs at $`c=c_*`$. Equivalently, reducing the coefficients using $`g(c_*)=0`$ gives

```math
f(c)-M=16(c-1)(c-c_*)^2(c+3+2c_*).
```

The last factor is positive on $`[-1,1]`$, so this also proves the upper bound.

For the lower bound, factor

```math
f(c)-L=8(c+1)[2c^2(c+1)+2c+\kappa(1-2c)].
```

When $`c\le1/2`$, using $`\kappa\ge3`$ bounds the bracket below by $`2c^2(c+1)+3-4c\ge1`$. When $`c\ge1/2`$, using $`\kappa\le4`$ bounds it below by

```math
2(c^3+c^2-3c+2)=2[(c-1)^2(c+3)+2c-1]\ge0.
```

Thus $`f(c)\ge L`$ on the whole interval.

Every multiplicity pattern with fewer than three phases is obtained by phase coincidences in these two three-phase families, so these arguments also cover them. All stationary cases are exhausted: the global inequality is proved. Equality at the identity and the paired orbit gives $`M`$; the one-minus real orbit gives $`L`$.

## Exact primal and dual

The certified dual is

```math
d(P,Q)=\frac{2(Q-\kappa P)-M-L}{M-L}.
```

It is in $`[-1,1]`$ at *every* phase vector and has signs $`(+1,+1,-1)`$ on the three optimal orbits. Its value at the desired moments is

```math
d(P_t,Q_t)=1+\frac{2[(Q_t-\kappa P_t)-M]}{M-L}
=1+\frac52\eta+\frac{15}{4(6-\kappa)}\eta^2.
```

Let $`P_*=P(c_*)`$, $`Q_*=Q(c_*)`$, and

```math
q=\frac54\eta+\frac{15}{8(6-\kappa)}\eta^2,
\quad
w_B=\frac{30\eta^2}{(6-\kappa)(25-P_*)},
\quad w_A=1+q-w_B,\quad w_C=-q.
```

Assign these weights to the all-equal, paired, and one-minus orbits in that order. The sum of weights is one. The $`P`$ moment is

```math
25+w_B(P_*-25)+16q=25+20\eta=P_t.
```

The $`F`$ moment is $`M+q(M-L)=Q_t-\kappa P_t`$, implying the $`Q`$ moment as well. Since $`0\lt P_*\lt 1`$, we have $`25-P_*\gt 24\gt 16`$, and

```math
w_A=1+\frac54\eta+
\frac{15}{8(6-\kappa)}\left(1-\frac{16}{25-P_*}\right)\eta^2>0.
```

For $`\eta\gt 0`$, $`w_B\gt 0`$ and $`w_C\lt 0`$. Their cost is $`1+2q=d(P_t,Q_t)`$, matching the all-phase dual exactly. No ancillas or entangling gates are needed: each orbit is implemented by sampling a permutation and a conjugation of its local phases with shared classical randomness.

Numerically,

| Quantity | Value |
| --- | ---: |
| $`c_*`$ | -0.1974425064626745433 |
| $`\kappa`$ | 3.9322955912987425767 |
| $`P_*`$ | 0.0441966420308161144 |
| $`Q_*`$ | 1.8664044781394224946 |
| $`w_A`$ at $`t=5/4`$ | 1.80609029455356 |
| $`w_B`$ at $`t=5/4`$ | 0.183952756331012 |
| $`w_C`$ at $`t=5/4`$ | -0.990043050884571 |
| $`\Gamma_{\mathrm{local}}(5/4)`$ | 2.980086101769142804 |

The strict hierarchy for $`t\gt 1`$ is $`\Gamma_{\mathrm{all}}\lt \Gamma_{\mathrm{local}}\lt \Gamma_{\mathrm{real}}`$. Indeed, the local quadratic coefficient is smaller than $`15/8`$ because $`\kappa\lt 4`$, and larger than $`8/5`$ because $`c_*\in(-1/4,0)`$ implies $`\kappa\ge (4/3)(45/16)=15/4\gt 117/32`$; the local linear coefficient is also larger than the unrestricted one.

## Scope and reproduction

The all-phase inequality and attaining law are specific to the five-site, two-excitation sector with one calibrated homogeneous independent-dephasing slice. General finite-width local-phase optima, correlated or heterogeneous noise, multi-slice optimality, and noisy correction controls are not implied. The signed estimator samples each orbit with probability proportional to its absolute mass, draws a uniform permutation (and conjugation), applies the five local phases and rescales the measured value by the corresponding signed normalization. Its norm squared controls the unbiased estimator's second moment, not a general shot-complexity lower bound.

The [symbolic verification script](../verification/verify_phase_optimum.py) checks algebra and rational benchmarks, while the stationary-point proof establishes all-phase coverage. The unrestricted comparator agrees with the [sector spectrum](03-unrestricted-correction.md). The original interpolation and mask results remain in [the coordinated Pauli-mask analysis](02-pauli-masks.md). See [the literature account](../references/RELATED_WORK.md) for related work.
