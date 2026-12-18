# Exact optimum with unrestricted correction channels

The [exact five-site theorem](05-local-phase-optimum.md) specializes this unrestricted spectrum to two excitations and compares it with the strictly larger optimum over local product phases.

This section separates the cost of the inverse noise map from the cost imposed by restricting the available corrections to real Pauli masks. In the unrestricted comparison, each correction may be any ideal completely positive, trace-preserving (CPTP) channel on the fixed-particle-number sector. A physical realization can use an auxiliary system and discard it. There is no postselection, free noise inversion, or access to the noise environment. The cost optimized here is the sum of absolute real quasiprobability coefficients, not the gate count of these general channels.

## Inverse on the sector

Let $`m`$ be the number of sites, let $`1\leq k\leq m/2`$, and use the computational basis indexed by the $`k`$-subsets $`x\subseteq[m]`$. Write $`d=\binom{m}{k}`$ for the sector dimension. Independent homogeneous $`Z`$ dephasing attenuates a matrix element $`|x\rangle\langle y|`$ by $`t^{-|x\mathbin{\triangle} y|}`$, where $`t>1`$ is the calibrated single-site inverse attenuation.

The channel is invertible as a linear map on this sector. Its inverse $`\mathcal Q`$ is the entrywise (Schur) multiplier with real symmetric matrix

```math
Q_{xy}=t^{|x\mathbin{\triangle}y|}=t^{2k}(t^{-2})^{|x\cap y|}.
```

Universality, including sector inputs entangled with an untouched reference, requires implementing this same inverse linear map by a signed sum of correction channels:

```math
\mathcal Q=\sum_a c_a\mathcal C_a,\qquad
\Gamma_{\mathrm{all}}=\inf\sum_a|c_a|,
```

where each $`c_a`$ is real and each $`\mathcal C_a`$ is CPTP. Trace preservation of the inverse implies $`\sum_a c_a=1`$ for every such decomposition. The optimization is in the noiseless correction-interface model; synthesis and implementation errors of the corrections are separate.

## The coefficient norm is exactly a trace norm

Define the normalized maximally entangled vector $`|\Phi_d\rangle=d^{-1/2}\sum_x |x\rangle|x\rangle`$. For a map $`\mathcal A`$, its normalized Choi matrix is $`J(\mathcal A)=(\mathcal A\otimes I)(|\Phi_d\rangle\langle\Phi_d|)`$. A CPTP channel has a positive Choi matrix of trace one. The triangle inequality therefore gives

```math
\|J(\mathcal Q)\|_1
\leq \sum_a |c_a|\,\|J(\mathcal C_a)\|_1
=\sum_a |c_a|.
```

Here $`\|\cdot\|_1`$ denotes the matrix trace norm. The isometry $`V|x\rangle=|x\rangle|x\rangle`$ gives the exact formula

```math
J(\mathcal Q)=\frac{1}{d}VQV^\dagger,
\qquad
\Gamma_{\mathrm{all}}\geq\frac{\|Q\|_1}{d}.
```

This use of the general physical-implementability norm and its Choi lower bound follows the framework of [Jiang, Wang and Wang](https://arxiv.org/abs/2012.10959). Saturation in the particular particle-number sector requires an additional property.

Write $`Q=Q_+-Q_-`$ for the positive and negative parts of the Hermitian matrix, so that $`Q_+,Q_-\succeq0`$ and $`Q_+Q_-=0`$. Every permutation of the sites commutes with $`Q`$, and consequently with its two spectral parts. The action of those permutations on the $`k`$-subsets is transitive. Each part therefore has a constant diagonal, with respective values

```math
a_+=\frac{\mathrm{Tr}(Q_+)}{d},\qquad
a_-=\frac{\mathrm{Tr}(Q_-)}{d}.
```

The diagonal of $`Q`$ is one, so $`a_+-a_-=1`$. If a part has positive coefficient $`a_\pm`$, its normalized matrix $`C_\pm=Q_\pm/a_\pm`$ is positive semidefinite with unit diagonal. Its Schur multiplier $`\mathcal C_\pm`$ is CPTP: factor the matrix as a sum of outer products and use the corresponding diagonal Kraus operators. The unit diagonal is precisely the condition that their adjoint products sum to identity. A zero part needs no channel.

The signed decomposition

```math
\mathcal Q=a_+\mathcal C_+-a_-\mathcal C_-
```

attains the lower bound with only two abstract branches. Thus:

```math
\boxed{\displaystyle
\Gamma_{\mathrm{all}}(m,k,t)=\frac{\|Q\|_1}{\binom{m}{k}}.}
```

This lower bound permits even non-Schur correction channels, but Schur channels suffice to attain it. If channels must be defined on the full register, each sector channel can be extended to a CPTP channel by using it on the promised sector and assigning a trace-preserving replacement on the orthogonal subspace. No such extension changes the action on allowed inputs. The construction is a mathematical optimum in the broad control model; it does not imply that the two Jordan-part channels are cheap to synthesize.

## Finite spectrum by incidence operators

Here is a derivation that also establishes the sign and multiplicity of every eigenvalue. Set

```math
v=t^{-2}-1\in(-1,0).
```

For $`0\leq j\leq k`$, let $`W_j`$ be the incidence matrix whose rows are $`k`$-subsets and columns are $`j`$-subsets: $`(W_j)_{xa}=1`$ exactly when $`a\subseteq x`$. Then

```math
\begin{aligned}
(W_j W_j^\dagger)_{xy}&=\binom{|x\cap y|}{j},\\
Q&=t^{2k}\sum_{j=0}^k v^j W_j W_j^\dagger.
\end{aligned}
```

To diagonalize this family, let $`\mathcal V_r`$ be the vector space with orthonormal basis indexed by $`r`$-subsets. Define the up operator $`U_r:\mathcal V_r\to\mathcal V_{r+1}`$ to send a basis set to the sum of its one-element supersets, and the down operator $`D_{r+1}=U_r^\dagger`$. At level zero take $`D_0=0`$ and interpret $`U_{-1}D_0=0`$. Counting the common one-step supersets and subsets of two distinct basis sets gives the elementary identity

```math
D_{r+1}U_r-U_{r-1}D_r=(m-2r)I_{\mathcal V_r}.
```

Indeed the off-diagonal terms count the same one-element exchanges, whereas the two diagonal counts are $`m-r`$ and $`r`$.

For $`r\lt m/2`$ this gives $`\|U_r f\|^2=\|D_r f\|^2+(m-2r)\|f\|^2`$, so $`U_r`$ is injective. Thus $`H_i=\ker D_i`$ has dimension

```math
\mu_i=\binom{m}{i}-\binom{m}{i-1},\qquad
0\leq i\leq k,
```

with $`\binom{m}{-1}=0`$.

For $`h\in H_i`$ put $`h_i=h`$ and recursively define $`h_{r+1}=U_r h_r`$. The same up-down identity, starting at $`D_i h_i=0`$, gives

```math
D_r h_r=(r-i)(m-r-i+1)h_{r-1}
\qquad (i\lt r\leq k).
```

For induction, the coefficient at level $`r+1`$ is the coefficient at level $`r`$ plus $`m-2r`$, which equals $`(r+1-i)(m-r-i)`$. The lifted space generated by $`H_i`$ at level $`k`$ has dimension $`\mu_i`$ by injectivity. These spaces are mutually orthogonal: in an inner product of two lifted vectors of degrees $`i\lt i'`$, move the up operators of the degree-$`i`$ vector to the other side as down operators; the down chain reaches and annihilates $`H_{i'}`$. The dimensions telescope to $`\binom{m}{k}`$, giving a complete orthogonal decomposition.

The incidence map is exactly

```math
W_j=\frac{U_{k-1}\cdots U_j}{(k-j)!},
```

since a fixed inclusion has $`(k-j)!`$ possible insertion orders. Empty products at $`j=k`$ are identities. If $`j\lt i`$, applying $`W_j^\dagger`$ to a lifted degree-$`i`$ vector annihilates it. For $`j\geq i`$, the down formula and the subsequent up chain show that the eigenvalue of $`W_j W_j^\dagger`$ on that lifted space is

```math
\frac{\prod_{r=j+1}^{k}(r-i)(m-r-i+1)}
{((k-j)!)^2}
=\binom{k-i}{j-i}\binom{m-j-i}{k-j}.
```

Consequently the eigenvalues of $`Q`$, indexed by these orthogonal Johnson-scheme spaces, are

```math
\boxed{\displaystyle
\lambda_i=t^{2k}\sum_{j=i}^{k}(t^{-2}-1)^j
\binom{k-i}{j-i}\binom{m-j-i}{k-j},\qquad
\mu_i=\binom{m}{i}-\binom{m}{i-1}.}
```

In particular, the exact coefficient norm is

```math
\boxed{\displaystyle
\Gamma_{\mathrm{all}}(m,k,t)=
\frac{1}{\binom{m}{k}}\sum_{i=0}^k \mu_i|\lambda_i|.}
```

This is a sum over $`k+1`$ terms, not an eigendecomposition of a matrix of size $`\binom{m}{k}`$.

### The sign has a closed form

Although the binomial expression alternates, each eigenvalue has the sign $`(-1)^i`$ for $`t>1`$. To see this, set $`\ell=k-i`$ and $`M=m-2i`$; denote by $`[z^\ell]f(z)`$ the coefficient of $`z^\ell`$ in a polynomial. The binomial sum after extracting $`v^i`$ satisfies

```math
\begin{aligned}
\sum_{r=0}^{\ell}\binom{\ell}{r}v^r\binom{M-r}{\ell-r}
&=[z^\ell]\sum_{r=0}^{\ell}\binom{\ell}{r}
(vz)^r(1+z)^{M-r}\\
&=[z^\ell](1+z)^{M-\ell}
(1+(1+v)z)^\ell.
\end{aligned}
```

Substituting $`M-\ell=m-k-i`$ and $`1+v=t^{-2}>0`$ gives a strictly positive coefficient. Both exponents are nonnegative in the stated regime. Hence the sign conclusion, including the boundary $`k=m/2`$, follows. If $`t=1`$, the inverse is identity, and the norm is simply one.

## Fixed particle number: the sharp large-system law

Keep $`k`$ and $`t>1`$ fixed while $`m\to\infty`$. In the sum for $`\lambda_i`$, the $`j=i`$ term has highest degree in $`m`$; every other term has degree at most $`k-i-1`$. Therefore

```math
\lambda_i=t^{2k}v^i\frac{m^{k-i}}{(k-i)!}
\bigl(1+O_{k,t}(m^{-1})\bigr).
```

The case $`i=k`$ is exact. Also $`\mu_i=m^i/i!\,(1+O_k(m^{-1}))`$ for $`i\geq1`$, with $`\mu_0=1`$, and $`d=m^k/k!\,(1+O_k(m^{-1}))`$. Multiplying these expansions and summing the absolute values gives

```math
\begin{aligned}
\Gamma_{\mathrm{all}}(m,k,t)
&=t^{2k}\sum_{i=0}^k\binom{k}{i}|v|^i
+O_{k,t}(m^{-1})\\
&=t^{2k}(1+|v|)^k+O_{k,t}(m^{-1})\\
&=\boxed{(2t^2-1)^k+O_{k,t}(m^{-1})}.
\end{aligned}
```

This asymptotic is not claimed uniformly when $`k`$ or $`t`$ increases with $`m`$.

The corresponding optimal Pauli-mask-only norm from the correlated-mask construction and its fixed-$`k`$ dual witness tends to $`T_{2k}(t)=T_k(2t^2-1)`$, where $`T_j`$ is the degree-$`j`$ Chebyshev polynomial. Consequently the two control models have distinct limiting constants for every fixed $`k\geq2`$ and $`t>1`$:

```math
T_{2k}(t)>(2t^2-1)^k.
```

For proof, write $`2t^2-1=\cosh u`$ with $`u>0`$: the left side is $`\cosh(ku)`$, which is strictly greater than $`(\cosh u)^k`$ by the hyperbolic addition formula. For $`k=1`$ the limiting constants agree; the finite-size distinction can nevertheless be strict.

## One particle: exact parity-dependent comparison

For $`k=1`$, define

```math
b=\frac{1+(m-1)t^2}{m}.
```

Here $`Q`$ has unit diagonal and every off-diagonal entry is $`t^2`$. Its eigenvalues are $`mb`$ on the uniform vector and $`1-t^2`$ with multiplicity $`m-1`$. Thus

```math
\Gamma_{\mathrm{all}}(m,1,t)=2b-1.
```

Moreover its optimal Jordan channels have a simple realization. The positive channel is identity; the negative branch has diagonal one and off-diagonal entries $`-1/(m-1)`$ in its Schur matrix. Index the site basis by $`x=0,\ldots,m-1`$. Apply the diagonal unitary

```math
D_l|x\rangle=e^{2\pi i l x/m}|x\rangle
```

with uniform $`l\in\{1,\ldots,m-1\}`$. The nontrivial roots-of-unity sum gives exactly the required off-diagonal multiplier. On the one-particle sector each such diagonal unitary is implemented by individual site phase gates. No entangling correction is needed in this example. The signed masses of the identity and this randomized channel are respectively $`b`$ and $`-(b-1)`$.

For real Pauli masks, let $`a=(m\bmod 2)/m`$. The exact pair-moment optimum is instead

```math
\Gamma_{\mathrm{Pauli}}(m,1,t)
=2\frac{b-a^2}{1-a^2}-1.
```

Indeed the squared mean of the mask signs is at least $`a^2`$ and at most one. Its required signed expectation is $`b`$, so the affine witness mapping $`[a^2,1]`$ to $`[-1,1]`$ yields this lower bound. The signed mixture of same-sign masks and masks with the smallest attainable squared mean realizes it.

Thus even $`m`$ admits equality, while for odd $`m\geq3`$ the unrestricted norm is strictly smaller:

```math
\Gamma_{\mathrm{Pauli}}-\Gamma_{\mathrm{all}}
=\begin{cases}
0,&m\text{ even},\\
\dfrac{2(t^2-1)}{m(m+1)},&m\text{ odd}.
\end{cases}
```

These are exact universal inverse-map comparisons. The norm determines a standard signed-sampling variance budget when using those branches and measuring a bounded observable; it is not by itself a lower bound on the sample complexity of every possible estimator or a guarantee about the hardware cost of implementing general CPTP control.
