# A limit of repetition with two displaced Gaussian states

Consider the thermal attenuator $`G_a`$ of [Ahmed et al., Theorem 6](https://arxiv.org/abs/2609.39747) with transmissivity $`a=1-4q/3`$ in $`(0,1)`$ and mean bath photon number $`1/(2a)`$. Take two distinct pure Gaussian states on any fixed finite number of input modes, with the **same covariance** and arbitrary different means. Fix both states and a prior $`0<\pi<1`$. Encode one binary label by repeating the corresponding state $`n`$ times. The input is the mixture

```math
\rho_n=\pi\left(|u\rangle\langle u|\right)^{\otimes n}
+(1-\pi)\left(|v\rangle\langle v|\right)^{\otimes n}.
```

**Claim.** Let $`a_0`$ be the unique root of $`2a^3-5a^2+2=0`$ in $`(0,1)`$ and set
$`q_0=3(1-a_0)/4=0.18182323232697\ldots`$.
For $`q\ge q_0`$ every such fixed pair has strictly negative coherent information for all sufficiently large $`n`$. For $`0<q<q_0`$ some one-mode pair has strictly positive coherent information for all sufficiently large $`n`$. Thus this method stops even before the qubit hashing threshold. The conclusion places no restriction on arbitrary qubit codes, finite repetition lengths, or families whose covariance or prior changes with $`n`$.

## The binary error exponent

Write $`B`$ for the receiver and $`E`$ for the entire purifying environment. Both output ensembles are pairs of states with equal covariance. Use natural logarithms throughout. Since the conditional inputs are pure, their conditional entropies at $`B`$ and $`E`$ agree, and

```math
I_c(\rho_n)=H(X\mid E^n)-H(X\mid B^n).
```

For either output let $`\rho,\sigma`$ denote the two conditional states of one block. Write $`Q=\operatorname{Tr}\sqrt{\rho}\sqrt{\sigma}`$, which lies in $`(0,1)`$ here. Parity around the midpoint of the two means is a unitary involution interchanging the states. Consequently the Chernoff overlap is minimized at exponent $`1/2`$ by symmetry and convexity. We show directly that

```math
\lim_{n\to\infty}-\frac1n\log H(X\mid Y^n)=-\log Q,\qquad Y=B,E.
```

This also handles the infinite-dimensional outputs. The spectral argument follows [Nussbaum and Szkoła](https://arxiv.org/abs/quant-ph/0607216), with the countable sums justified below.

Let $`A=\pi\rho^{\otimes n}`$, $`D=(1-\pi)\sigma^{\otimes n}`$, and $`P_e`$ be the optimal binary error probability. Then

```math
-\log(1-P_e)\le H(X\mid Y^n)\le h(P_e)
```

with $`h`$ binary entropy. The upper bound follows by measuring and applying Fano's inequality. For the lower bound, $`Z=(A+D+|A-D|)/2`$ dominates both operators and $`\operatorname{Tr}Z=1-P_e`$ by the optimal binary test. Operator monotonicity of the logarithm and nonnegativity of relative entropy give

```math
H(X\mid Y^n)\ge\operatorname{Tr}(A+D)[\log(A+D)-\log Z]\ge-\log\operatorname{Tr}Z.
```

One can add $`\epsilon I`$ inside the logarithms and pass to the limit on the supports. All ensemble entropies are finite since the states have finite energy.

The error satisfies $`P_e\le\sqrt{\pi(1-\pi)}\,Q^n`$. Indeed put $`L=\sqrt A-\sqrt D`$. Then
$`\operatorname{Tr}|A-D|\ge\operatorname{Tr}[\operatorname{sgn}(L)(A-D)]=\operatorname{Tr}|L|(\sqrt A+\sqrt D)\ge\operatorname{Tr}L^2`$, where the last inequality holds in an eigenbasis of $`L`$.

Choose eigenbases $`u_i,v_i`$ for $`\rho,\sigma`$ related by the involution, with common eigenvalues $`\lambda_i`$. Put $`p_{ij}=\lambda_i|\langle u_i,v_j\rangle|^2`$ and $`r_{ij}=\lambda_j|\langle u_i,v_j\rangle|^2`$. The optimal projective test $`T`$ satisfies

```math
2P_e\ge\sum\min\{\pi p^{\otimes n},(1-\pi)r^{\otimes n}\}.
```

To see this, split the inner product of tensor eigenvectors using $`T+(I-T)`$, bound its squared magnitude by twice the sum of squared magnitudes, and use the respective error weights on the two terms. Summation by Parseval gives the inequality. Every summand is nonnegative.

On the common support, $`w_{ij}=\sqrt{p_{ij}r_{ij}}/Q`$ is a probability law. Under $`w`$, $`F=\log(p_{ij}/r_{ij})`$ is symmetric by the involution, with $`\mathbb E_w e^{\pm F/2}\le1/Q`$. Thus $`F`$ is integrable and centered. The sum of minima above is at least

```math
\min(\pi,1-\pi)Q^n\,\mathbb E_{w^{\otimes n}}\exp\left(-\tfrac12\left|\sum_{k=1}^n F_k\right|\right).
```

The expectation is subexponential by the law of large numbers. Together these inequalities prove the entropy exponent. Therefore the eventual sign of $`I_c`$ is the sign of $`\xi_B-\xi_E`$ whenever these exponents differ, with $`\xi_Y=-\log Q_Y`$.

## Computing the two exponents

Use vacuum covariance $`I`$ and $`[x,p]=2i`$. For a Gaussian covariance $`V=S\operatorname{diag}(\nu_j I_2)S^T`$ write $`V^\#`$ for the covariance of the normalized square root of the state. Replace each symplectic eigenvalue $`\nu_j`$ by $`\nu_j+\sqrt{\nu_j^2-1}`$, keeping $`S`$ fixed. For means differing by $`\delta`$, [Pirandola and Lloyd, Theorem 2, equations (52)–(55)](https://arxiv.org/pdf/0806.1625#page=4) give

```math
\xi=\tfrac14\delta^T(V^\#)^{-1}\delta.
```

For one mode rotate the common input covariance to $`\operatorname{diag}(s,1/s)`$, $`s>0`$. Define

```math
w=1+1/a,\quad b=(1-a)w,\quad
\nu^2=(as+b)(a/s+b),\quad z=\sqrt{1-\nu^{-2}},\quad c=\sqrt{a(w^2-1)}.
```

The beam splitter mixes the input and the first mode of a two-mode squeezed vacuum purifying the bath. With the environment ordered by modes, the two covariances are

```math
V_B=\operatorname{diag}(as+b,a/s+b),\quad
W_E=\begin{pmatrix}
(1-a)s+aw&0&c&0\\
0&(1-a)/s+aw&0&-c\\
c&0&w&0\\
0&-c&0&w
\end{pmatrix}.
```

An input difference $`d=(d_x,d_p)^T`$ gives differences $`\sqrt a\,d`$ and $`(-\sqrt{1-a}\,d,0,0)^T`$ respectively, with the latter understood as concatenation. The symplectic spectra are $`\nu`$ for $`B`$ and $`(\nu,1)`$ for $`E`$. For instance the two environment squared eigenvalues have product $`\det W_E=\nu^2`$ and sum $`-\operatorname{Tr}[(JW_E)^2]/2=\nu^2+1`$, with $`J`$ the direct sum of the standard two-dimensional symplectic forms.

Writing $`W=W_E`$, Williamson decomposition gives

```math
V_B^\#=(1+z)V_B,\qquad
(W^\#)^{-1}=\frac1{1+z}\left[W^{-1}+\frac{z}{\nu^2-1}\left(\nu^2 W^{-1}-JWJ^T\right)\right].
```

Indeed $`W^{-1}`$ and $`JWJ^T`$ are congruent by the same inverse symplectic transformation to the reciprocal and direct Williamson diagonals. The second term in brackets restores the weight of the pure mode. Dropping that mode would change the result.

For the $`x`$ coordinate, inversion of the two-by-two block gives $`(1-a)(W^{-1})_{11}=b/(bs+a)`$. Also

```math
(1-a)\left(\nu^2 W^{-1}-JWJ^T\right)_{11}=\frac{b^2-(1-a)^2}{s}.
```

The $`p`$ coordinate follows by $`s\mapsto1/s`$. Cross terms vanish. Subtracting the exponents now yields

```math
4(\xi_B-\xi_E)=
\frac{d_x^2/s+s d_p^2}{(1+z)z\nu^2}
\left[z(a^2-b^2)-b^2+(1-a)^2\right].
```

For finite $`s`$, $`0<z<1`$. If $`a^2\le b^2`$ the bracket is strictly negative. Otherwise its supremum over $`s`$ is obtained as $`s\to\infty`$ and is

```math
a^2+(1-a)^2-2b^2=-\frac{2a^3-5a^2+2}{a^2}.
```

The cubic is strictly decreasing on $`(0,1)`$ and changes sign there. At its root the bracket remains strictly negative for every finite $`s`$. Above the root one can choose a sufficiently large finite $`s`$ to make it positive.

For any finite number of modes the [Bloch–Messiah decomposition](https://arxiv.org/pdf/1110.3234#page=9) reduces the common pure covariance to a product of single-mode squeezers followed by passive mixing. Identical attenuators commute with that mixing. The environment transforms unitarily as well, by the same passive mixing on the lost modes and its complex conjugate on their purifiers, which together leave the initial bath purification invariant. Thus the overlaps factor and the exponents add. At least one displacement difference is nonzero. This proves the claim.
