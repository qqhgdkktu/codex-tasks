# A two-point transfer for the depolarizing-channel threshold

**Conditional result, 12 December 2026.** The conclusion is $`Q(D_{0.208350005})>0`$ assuming two explicit spectral inputs on the **same input**. They come from the target and the negative control of [Yi Yu, v2, Table 1 and Appendix A](https://zenodo.org/records/25074864). The proof below uses no newly fitted eigenvalues. The control is essential to this version of the argument. Its historical producer attribution has weaker provenance than the positive run. The two large spectral computations have **not** been repeated here. This is a research note, without peer review or a claim of priority.

The mathematical mechanism is an estimate on how far a bounded monotone function can fall near an endpoint if it has an accurate polynomial approximation. Here a finite thermal bath gives such an approximation. Mere interpolation between opposite signs would give no useful positive endpoint.

## 1. Statement and conventions

Let $`D_q`$ apply $`I,X,Y,Z`$ with probabilities $`1-q,q/3,q/3,q/3`$. Its Bloch multiplier is $`t=1-4q/3`$. Use vacuum covariance $`I`$ and write $`C(t,z)`$ for a phase-insensitive Gaussian channel carrying first moments by $`\sqrt t`$ and covariance $`V`$ to $`tV+(1-t+2z)I`$. Equivalently, on the symmetric characteristic function it acts by

```math
\chi_{\rm out}(\xi)=\chi_{\rm in}(\sqrt t\,\xi)
                 \exp[-(1-t+2z)|\xi|^2/2].
```

This formula specifies the channel on arbitrary inputs. Here $`z`$ is the output mean photon number for vacuum input. Define

```math
z(t)=\frac{1-t}{2t},\qquad G_t=C(t,z(t)).
```

This is [Ahmed et al., Theorem 6, Eq. (17)](https://arxiv.org/pdf/2609.39747v3#page=4), a pure loss of transmissivity $`2t^2/(1+t)`$ followed by a quantum-limited amplifier of gain $`(1+t)/(2t)`$. Equivalently, the beam splitter of transmissivity $`t`$ has a thermal bath of mean photon number $`1/(2t)`$.

Fix a purification on a reference qubit and one Fock mode,

```math
|\Psi\rangle=2^{-1/2}\sum_{i=0}^1 |i\rangle_R|\psi_i\rangle,\qquad
\langle n|\psi_i\rangle\propto
e^{-(n-800)^2/3042}\mathbf1_{0\le n<1888,\ n\equiv i\pmod3}.
```

Normalize the two vectors separately. Write $`F(C)=S(B)-S(RB)`$ on this purification after $`C`$ in bits. Entropies are finite by the bounded input energy and finite output mean energy. Let $`U=10^{-195}`$, $`b=10^{-188}`$ and $`t_0=0.7222,\ t_1=0.7219`$. Use the following hypotheses:

```math
2.12b\le F(G_{t_0})\le2.13b,\qquad F(G_{t_1})\ge-4.58b. \tag{H}
```

The upper bound at $`t_0`$ is included to simplify the constants. The sign of $`F(G_{t_1})`$ alone would be insufficient. [Section 5](#5-what-is-assumed-about-the-two-computations) explains precisely how the archived intervals imply (H).

**Claim.** With $`q_2=41670001/200000000`$ and $`t_2=1-4q_2/3=108329999/150000000`$, (H) implies

```math
F(G_{t_2})>10^{-189},\qquad Q(D_{q_2})>0.
```

Numerically $`q_2-0.20835=5\cdot10^{-9}`$. This is a quantitative refinement. Strict positivity already implies positivity on an open neighborhood by continuity at a fixed finite block length. Neither argument establishes the exact threshold.

## 2. A monotone path at fixed transmissivity

Set $`L=0.00036,\ h=1.75\cdot10^{-8}`$ and $`f(u)=F(C(t_0,z(t_0)+u))`$ for $`0\le u\le L`$. Independent random displacement noise adds to $`z`$, so data processing makes $`f`$ nonincreasing. Pure loss of transmissivity $`r`$ changes $`(t,z)`$ to $`(rt,rz)`$. A quantum-limited amplifier of gain $`g`$ changes it to $`(gt,gz+g-1)`$. Two exact rational comparisons are

```math
\frac{t_1}{t_0}\,[z(t_0)+L]<z(t_1),\qquad
\frac{t_0}{t_2}\,[z(t_2)+1]<z(t_0)+h+1.
```

In the first case finish the simulation by adding noise after loss. In the second add noise after amplification. Thus

```math
F(G_{t_1})\le f(L)\le f(u)\le f(0)=F(G_{t_0}),\qquad F(G_{t_2})\ge f(h).
```

In particular the total variation of this monotone function is at most $`6.71b`$. The negative control bounds how much this **one** function can decrease. It does not rule out any other code.

## 3. Uniform polynomial approximation

Write $`a=1-t_0`$, $`z=z(t_0)+u`$ and $`w=z/(a+z)`$. The thermal environment is a mixture of number states with weights $`(1-w)w^m`$. Keep $`0\le m<520`$ without renormalizing. For real $`u`$, $`w<0.411`$ and the discarded weight $`p=w^{520}<2\cdot10^{-201}`$.

Use the homogeneous extension $`F(A)=S(A_B)-S(A)`$ for a positive substate $`A`$ on $`RB`$, with $`S(A)=-\operatorname{Tr}A\log_2 A`$. The terms from scaling cancel. Keeping the good/bad label in a classical register changes the functional by $`I(R;\mathrm{label}\mid B)\in[0,h_2(p)]`$, and the discarded branch has absolute contribution at most $`p`$ because the reference is a qubit. Hence dropping the tail costs at most $`h_2(p)+p<2\cdot10^{-198}`$. Here $`h_2(p)\le p(\log_2(1/p)+2)`$.

The remaining output substate $`A(z)`$ and its marginal are finite matrix sums of fixed positive matrices of trace one with coefficients $`(1-w)w^m`$. The beam splitter preserves total photon number, so their dimensions are at most $`2\cdot2407`$ and $`2407`$. This avoids a separate output truncation.

Map $`[-1,1]`$ to $`[0,L]`$ and take the closed Bernstein ellipse of parameter $`\rho=20`$. The real and imaginary semiaxes are $`L(\rho+\rho^{-1})/4`$ and $`L(\rho-\rho^{-1})/4`$. Throughout its interior and boundary $`\Re z>0.190`$, $`|\Im z|<0.0018`$. For $`\Im z\ge0`$,

```math
0\le\arg w \le \frac{a\,|\Im z|}{\Re z(a+\Re z)},\qquad
-0.004<\arg(1-w)\le0 .
```

Indeed $`w=z/(a+z)`$ and the tangent of its phase has the additional nonnegative term $`(\Im z)^2`$ in the denominator. Therefore all coefficient phases lie in $`[-0.004,2.92]`$, an interval of width less than $`\pi`$. The lower half is its conjugate. For each matrix restrict to the fixed span of the ranges of its positive summands. Every nonzero vector on this span has a strictly positive quadratic form for at least one summand. The numerical range thus lies in the same sector and excludes zero (rotate the sector about its midpoint). The principal matrix logarithm is holomorphic there, even at multiple eigenvalues. Common zero directions are omitted permanently.

The sum of absolute weights is at most $`a/(|a+z|-|z|)<2`$, by rationalizing the denominator using the above bounds (also $`\Re z<0.195`$). Thus $`|\lambda|\le2`$ for all eigenvalues. Each $`|\lambda\operatorname{Log}\lambda/\ln 2|<16`$ by $`|\arg\lambda|<\pi`$ and the elementary bound on $`r|\ln r|`$. The trace is the sum over eigenvalues with multiplicity even for a nonnormal matrix. Consequently the homogeneous entropy difference is analytic on a neighborhood of the ellipse and has modulus below $`10^6`$.

Expanding in Chebyshev polynomials gives a **real** polynomial $`P`$ of degree at most 155 with

```math
\sup_{[0,L]}|f-P|\le 2\cdot10^{-198}
 +\frac{2\cdot10^6}{(20-1)20^{155}} < U .
```

For completeness, substitute $`x=(v+v^{-1})/2`$ in the function on $`[-1,1]`$. The Laurent coefficients at indices $`\pm k`$ agree by inversion and have magnitude at most $`10^6\,20^{-k}`$ for $`k\ge0`$ by Cauchy's estimate. Summing both tails on the unit circle proves the stated error.

## 4. A one-sided polynomial bound

For a polynomial $`R\ge0`$ on $`[0,d]`$ of degree at most $`2k`$,

```math
R(0)\le \frac{(k+1)^2}{d}\int_0^d R(x)\,dx. \tag{1}
```

Here is a proof of the Gauss–Radau endpoint weight. Rescale to $`d=1`$. For the usual Legendre polynomials $`P_i`$, the kernel $`K(x)=\sum_{i=0}^k(2i+1)(-1)^iP_i(2x-1)`$ reproduces evaluation at zero under integration for degree at most $`k`$, by orthogonality. Therefore $`K`$ is orthogonal to lower degrees with weight $`x`$ and has $`k`$ distinct interior roots. Otherwise the product of factors at its interior sign changes has lower degree and multiplying by it gives a fixed nonzero sign almost everywhere, a contradiction. Interpolation at zero and the roots gives exact integration through degree $`2k`$ by division by $`xK`$. Every weight is the integral of a squared Lagrange basis polynomial, hence positive. At zero that polynomial before squaring is $`K/K(0)`$ and the weight is $`1/K(0)=1/(k+1)^2`$. This proves (1).

Apply (1) with $`d=L-h,\ k=77`$ to

```math
R(x)=P(x)-P(x+h)+2U.
```

Monotonicity and the uniform approximation give $`R\ge0`$ and $`f(0)-f(h)\le R(0)`$. Differencing lowers the degree to at most 154. The integral of the difference reduces to the first and last length-$`h`$ intervals. The range of $`P`$ is at most $`6.71b+2U<6.8b`$. Consequently

```math
\frac{f(0)-f(h)}{b}
 \le 78^2\frac{6.8h+2\cdot10^{-7}L}{L-h}
 =\frac{181108512}{89995625}<2.02.
```

This leaves $`f(h)>(2.12-2.02)b=10^{-189}`$ bits. By the fixed-cutoff convergence theorem of Ahmed et al., embedding each $`|n\rangle`$ into the Dicke vector of weight $`n`$ on sufficiently many qubits makes the coherent information positive. The [quantum coding theorem](https://arxiv.org/abs/quant-ph/0304127) then gives positive unassisted rate. [An explicit length and rate](finite.md) follow independently from a direct estimate.

## 5. What is assumed about the two computations

The [archived records](https://zenodo.org/records/25074864/files/mu800_supplement.zip?download=1) refer to output levels $`0,\ldots,1619`$ and a single orthogonal overflow flag. Let $`p`$ be the true overflow. For both endpoints and $`t_2`$, a check using $`s=2.1`$, $`B=1/(1-(s-1)z(t))`$, $`H=1+t(s-1)B`$ gives

```math
p\le \frac{1888 B}{1520/1521}
 \exp[-1620\ln s+800\ln H+(1521/4)(\ln H)^2]<10^{-195}.
```

Indeed pure loss followed by the amplifier gives the generating function $`BH^n`$ on input number $`n`$ by the binomial and negative-binomial series. Off-diagonal inputs do not affect output populations. Each squared-amplitude normalizer contains a term at 799 or 801 of size at least $`1520/1521`$. Complete the square in the weighted Gaussian sum and apply Markov's inequality. Exact Taylor estimates $`\ln s>0.7419`$, $`\ln H<0.6972`$, $`\ln10<2.303`$ are in [check.py](../audit/check.py).

Write $`F_{\rm flag}`$ for the decoded functional. Removing coherences between the two sectors increases either entropy by between zero and $`h_2(p)`$ (a binary projective measurement with an isometric record). Replacing the overflow block by a flag then loses $`p I(R;B\mid\mathrm{overflow})\le2p`$. Thus $`0\le F-F_{\rm flag}\le h_2(p)+2p<784U`$.

We treat the retained spectral enclosures and the containment of the true flag masses in their raw intervals as external computational inputs. The archived flag entropy routine can miss an interior maximum. Following Yu §3.3, the endpoint minimum is valid by concavity, the maximum used is nonnegative, and each true flag entropy term is below $`780U`$. The exact flag correction to the retained difference is between $`-U`$ and zero. Subtract $`781U`$ from the printed lower endpoint and add $`1560U`$ to the upper endpoint, after padding each outward by $`10^{-227}`$ for decimal printing. Undo the decoder as above. Both A and B records give, in units of $`b`$,

| Multiplier | Lower rounded down | Upper rounded up |
|---|---:|---:|
| 0.7222 | 2.12 | 2.13 |
| 0.7219 | −4.58 | −4.56 |

Only the lower endpoint at the control is required. The archive has a source- and environment-recorded rerun of A at 0.7222. There is no matching provenance rerun of the control. A checksum verifies file identity only. The [exact ledger](../audit/check.py) reads the endpoints, verifies the rational corrections, channel conversions, ellipse, truncation and final budgets. Its verification does not extend to the original eigenvalue generation. The [direct spectral calculation](spectrum.md) is logically separate.

## 6. Why this argument cannot decide equality at one quarter

For $`1/2\le t\le1/\sqrt2`$, amplify with gain $`2t`$ and split equally with vacuum. Each output has multiplier $`\sqrt t`$ on first moments and added covariance $`tI`$. The desired covariance noise is $`(1/t-t)I`$, reachable by independent classical displacements since $`1/t-2t\ge0`$. This constructs a simultaneous pair of outputs with the desired marginals. For $`0<t<1/2`$ a passive split to two fractions $`t`$ and discarded remainder followed by added noise suffices. See also [Lami et al., Eq. (11)](https://arxiv.org/pdf/1904.02692#page=3).

Every number of copies of this **limiting channel** has nonpositive coherent information by weak monotonicity on the two equal marginals. Thus $`3(1-1/\sqrt2)/4=0.2196699141\ldots`$ is a ceiling for strict positive-limit witnesses of this form. It is not a qubit converse. Convergence to zero permits positive values at finite lengths. Growing excitation cutoffs and other nonsymmetric inputs require separate control.
