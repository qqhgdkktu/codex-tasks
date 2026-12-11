# How far is a block of depolarizing channels from admitting two equal outputs?

A channel $`M`$ is **self-compatible** if a joint channel with two output systems has both marginals equal to $`M`$. This is equivalent to antidegradability by [Heinosaari and Miyadera, discussion following Proposition 11](https://arxiv.org/pdf/1608.01794#page=14). The proof below uses the two-output definition throughout. All logarithms are natural.

Let $`D_q`$ apply $`I,X,Y,Z`$ with probabilities $`1-q,q/3,q/3,q/3`$. For $`n`$ uses define

```math
d_n(q)=\inf_{M\ \mathrm{self\text{-}compatible}} \frac12\left\|D_q^{\otimes n}-M\right\|_\diamond .
```

The infimum allows *arbitrary joint processing of the block*. There is no product assumption on $`M`$ or its extension. Write $`a=1/4`$, $`b=3/4`$, $`\sigma=\sqrt{3}/4`$ and let $`\Phi`$ denote the standard normal distribution function.

## Results

1. For $`a\le q\le 1`$, $`d_n(q)=0`$. For fixed $`0\le q<a`$, $`d_n(q)\to 1/2`$.
2. For fixed $`c\ge 0`$ and $`q_n=a-c/\sqrt n`$ in the physical range,

   ```math
   \lim_{n\to\infty}d_n(q_n)=\Phi(c/\sigma)-\tfrac12.
   ```

3. For $`q_n=a-\delta_n`$ with $`\delta_n>0`$, $`\delta_n\to 0`$ and $`n\delta_n^2\to\infty`$,

   ```math
   \lim_{n\to\infty}\frac{-\log(1/2-d_n(q_n))}{n\delta_n^2}=\frac83.
   ```

4. For $`0\le q<a`$ put $`\eta(q)=(1-2q)/2+\sqrt{3q(1-q)}`$. For every $`N\ge1`$,

   ```math
   \frac{\eta(q)^N}{4(\lfloor N/2\rfloor+1)^2}
   \ \le\ \tfrac12-d_N(q)\ \le\ \eta(q)^N.
   \tag{5}
   ```

   In particular the exact exponential decay rate of the gap for fixed $`q`$ is $`-\log\eta(q)`$.

These statements concern approximation by self-compatible channels. Even a distance approaching $`1/2`$ does not produce an encoding or imply positive quantum capacity. The asymptotic arguments below are analytic. [Cloner.lean](../formal/Cloner.lean) addresses the Gram extension, Bell inequalities and one-site algebra. It does not formalize the norm bounds on arbitrary tensor powers or the limits. No priority claim is made for the estimates.

For context, [Kaur, Das, Wilde and Winter, Eqs. (180)–(182)](https://arxiv.org/pdf/1803.10710#page=17) use hypothesis testing against a product of isotropic states to bound finite-block quantum communication. Here the quantity being optimized is a diamond distance to the entire set of self-compatible channels. A single depolarizing map on a space of dimension $`2^n`$ generally differs from $`n`$ independent qubit depolarizing maps. The distinction matters when comparing with the one-map formula in [Eriksson, Theorem 6.1(b), unrefereed](https://airr.science/papers/ARR-2026-22A49K073S94EVV0/).

## A finite-block upper bound from asymmetric cloning

When $`q\ge a`$, tensor the two-output extension from the [one-site construction](../formal/Cloner.lean). Concretely, in the order $`A,B,E`$, put

```math
A_s|i\rangle=s|ii,i\rangle+(|01\rangle+|10\rangle)|1-i\rangle,\qquad
B_0|i\rangle=|1-i,1-i,i\rangle.
```

With $`[V](\rho)=\operatorname{Tr}_E(V\rho V^\dagger)`$ the extension is $`((4-4q)[A_2]+(4q-1)([A_{-1}]+3[B_0]))/18`$. Each marginal is $`D_q`$, and tracing either marginal gives the input trace.

Now let $`0\le q\le a`$. Use the asymmetric cloning isometry of [Fiurášek, Filip and Cerf, Eq. (24)](https://arxiv.org/pdf/quant-ph/0505212#page=3). If $`|\phi\rangle=(|00\rangle+|11\rangle)/\sqrt2`$, set

```math
V|\psi\rangle=\alpha|\psi\rangle_A|\phi\rangle_{BE}+\beta|\psi\rangle_B|\phi\rangle_{AE},
\quad
\beta=2\sqrt{q/3},\qquad \alpha=\sqrt{1-q}-\sqrt{q/3}.
```

The cross contraction of the two isometries is $`I/2`$, and $`\alpha^2+\beta^2+\alpha\beta=1`$. At $`A`$ the two cross terms add to $`\alpha\beta\rho`$. The other two contributions are $`\alpha^2\rho`$ and $`\beta^2 I\operatorname{Tr}(\rho)/2`$. The roles of $`\alpha,\beta`$ reverse at $`B`$. The marginals are therefore $`D_q,D_r`$, where

```math
r=r(q)=\tfrac34\left(\sqrt{1-q}-\sqrt{q/3}\right)^2,
\qquad r(a-\delta)=a+\delta+O(\delta^2).
```

Apply $`V^{\otimes n}`$, discard the environments and swap the **whole output blocks** with probability $`1/2`$. Both marginals then equal $`(D_q^{\otimes n}+D_r^{\otimes n})/2`$. Half the diamond norm between Pauli channels equals the total variation distance of their Pauli laws. The triangle inequality gives the upper bound, and a maximally entangled test gives equality because distinct Pauli strings give orthogonal Bell vectors. Conditional on the number of errors, the string is uniform among strings of that weight. Thus, writing $`B_{n,u}=\operatorname{Bin}(n,u)`$ and $`\operatorname{TV}(P,Q)=\tfrac12\sum_k|P(k)-Q(k)|`$,

```math
d_n(q)\le\tfrac12\operatorname{TV}(B_{n,q},B_{n,r})\le\tfrac12.\tag{1}
```

## A finite-block lower bound from two Bell tests

Feed normalized Bell pairs to the input of the joint channel, keeping the references $`R`$. On a single triple $`RAB`$, let $`P`$ project onto the Bell state of $`RA`$ tensored with the identity of $`B`$. Define $`Q`$ by exchanging $`A`$ and $`B`$. Let $`P_i,Q_i`$ act on the $`i`$-th triple. For $`b<p<1`$ let $`T_A,T_B`$ be the spectral projections of $`\sum_i P_i,\sum_i Q_i`$ onto $`[np,\infty)`$.

For any orthogonal projections $`S,T`$, $`\|S+T\|\le 1+\|ST\|`$ in operator norm. Indeed map $`(u,v)`$ in $`\operatorname{ran}S\oplus\operatorname{ran}T`$ to $`u+v`$. The squared norm is at most $`1+\|ST\|`$ on unit vectors, and the map times its adjoint is $`S+T`$. For the joint channel with equal marginals the two tests have equal success probability, hence each is at most $`(1+\|T_AT_B\|)/2`$.

For $`t>0`$, insert $`e^{-t\sum_iP_i}e^{t\sum_iP_i}`$ and $`e^{t\sum_iQ_i}e^{-t\sum_iQ_i}`$ in this order between the projections. The outside factors on the test subspaces have norm at most $`e^{-tnp}`$ each. The middle product is a tensor power, so

```math
\|T_AT_B\|\le\exp\{n[h(t)-2pt]\},\qquad h(t)=\log\|e^{tP}e^{tQ}\|.\tag{2}
```

There is no commutativity assumption between $`P`$ and $`Q`$. The bases $`|\phi\rangle_{RA}|j\rangle_B`$ and $`|\phi\rangle_{RB}|k\rangle_A`$ have cross inner products $`\delta_{jk}/2`$. Their span splits into two mutually orthogonal planes. On each plane the projectors have rank one with overlap amplitude $`1/2`$. On the remaining subspace both vanish. In one plane the product $`e^{tP}e^{tQ}`$ has determinant $`e^{2t}`$ and the sum of squared singular values is

```math
\operatorname{Tr}(e^{2tP}e^{2tQ})=2e^{2t}+\tfrac14(e^{2t}-1)^2 .
```

Writing its singular values as $`e^{t\pm u}`$ with $`u\ge 0`$ gives $`\sinh u=\sinh(t)/2`$. Consequently

```math
h(t)=t+\operatorname{arsinh}(\sinh(t)/2)=\tfrac32t+\tfrac1{16}t^3+O(t^5).\tag{3}
```

On the true product channel the Bell count has law $`B_{n,1-q}`$. The difference of test probabilities is bounded above by the trace distance of the normalized Choi states, hence by half the diamond distance of the channels. Taking the infimum gives

```math
d_n(q)\ge\Pr\{B_{n,1-q}\ge np\}-\tfrac12-\tfrac12\exp\{n[h(t)-2pt]\}.\tag{4}
```

Here and below a probability involving $`B_{n,u}`$ refers to a random variable with that law. For $`q<a`$ fixed, choose $`b<p<1-q`$ and then a small fixed $`t>0`$. By (3) the exponential vanishes, and the law of large numbers gives the first result together with (1).

## The transition on the scale of the central limit theorem

Let $`q_n=a-c/\sqrt n`$ with $`c>0`$. Use $`p=b+n^{-3/5}`$ and $`t=n^{-3/10}`$ in (4) for all sufficiently large $`n`$. Equation (3) gives

```math
n[h(t)-2pt]=-(31/16+o(1))n^{1/10}.
```

The test threshold is $`nb+o(\sqrt n)`$ and the mean Bell count is $`nb+c\sqrt n`$. The variance divided by $`n`$ tends to $`\sigma^2`$. The central limit theorem gives a limiting test success probability of $`\Phi(c/\sigma)`$. It applies to these triangular arrays because the independent summands are bounded and the row variances diverge.

For the other direction, $`r_n=r(q_n)=a+c/\sqrt n+O(1/n)`$. The binomial likelihood ratio of $`q_n`$ to $`r_n`$ decreases in the count $`k`$. Its real crossing point is $`k=nx_n`$ with

```math
x_n=\frac{\int_{q_n}^{r_n} u\,[u(1-u)]^{-1}\,du}{\int_{q_n}^{r_n}[u(1-u)]^{-1}\,du}
    =\tfrac12(q_n+r_n)+O((r_n-q_n)^2)=a+O(1/n).
```

The middle estimate follows by subtracting the midpoint in the numerator and using bounded derivative and a positive lower bound for the weight near $`a`$. The variation distance is the difference of the two lower tails at $`\lfloor nx_n\rfloor`$. They converge to $`\Phi(c/\sigma)`$ and $`\Phi(-c/\sigma)`$, respectively. Equation (1) now matches (4). At $`c=0`$ the exact extension applies.

## Exact exponential rate for fixed noise

We prove (5) with two different constructions. The first uses a smooth test whose acceptance probabilities on the two marginals add to at most one. The second explicitly constructs a self-compatible approximant. Write $`g_n=1/2-d_n(q)`$, $`p_{n,i}=\Pr\{B_{n,1-q}=i\}`$, and $`E_{n,i},F_{n,j}`$ for the exact-count spectral projections of $`\sum P_\ell,\sum Q_\ell`$ at $`i,j`$ respectively. Define $`C_{n,ij}=\|E_{n,i}F_{n,j}\|`$.

### Upper bound on the gap

For $`t>0`$ put $`X=\exp(t\sum P_\ell-nh(t)I/2)`$ and define $`Y`$ with the $`Q_\ell`$. By the tensor product formula, $`\|XY\|=1`$. Thus $`YX^2Y\le I`$ and $`X^2\le Y^{-2}`$. Positive definite inversion reverses the order, so

```math
I-(I+X^2)^{-1}\ \le\ I-(I+Y^{-2})^{-1}=(I+Y^2)^{-1}.
```

In other words, the effects $`I-(I+X^2)^{-1}`$ and $`I-(I+Y^2)^{-1}`$ sum to at most $`I`$. Each has expectation at most $`1/2`$ on the Choi state of a joint channel with equal marginals. Testing the true output with the first effect gives

```math
g_n\le\sum_i \frac{p_{n,i}}{1+e^{2ti-nh(t)}}
\le \left[e^{h(t)}\big(q+(1-q)e^{-2t}\big)\right]^n.
\tag{6}
```

To evaluate the bracket, work on one principal plane in the basis in which $`P=\operatorname{diag}(1,0)`$. We may take $`Q=HPH`$ for

```math
H=\tfrac12\begin{pmatrix}1&\sqrt3\\ \sqrt3&-1\end{pmatrix},
\quad L=\operatorname{diag}(e^t,1),
\quad w=(\sqrt{1-q},\sqrt q)^{\mathsf T}.
```

Then $`e^{h(t)}=\|LHL\|`$, and $`w^{\mathsf T}Hw=\eta(q)`$. The bracket in (6) is $`\|LHL\|\|L^{-1}w\|^2`$. For $`0<q<a`$ choose

```math
e^{2t}=\frac{\sqrt{1-q}\big(\sqrt{3(1-q)}-\sqrt q\big)}
{\sqrt q\big(\sqrt{1-q}+\sqrt{3q}\big)}>1 .
```

This makes $`L^{-1}w`$ an eigenvector of $`LHL`$ with positive eigenvalue. Its modulus is the operator norm because the determinant is negative and the trace positive. Hence the bracket equals $`\eta(q)`$. For $`q=0`$ let $`t\to\infty`$ in (6) and use (3), giving the same upper bound with $`\eta(0)=1/2`$.

### Lower bound on the gap

For each $`i`$, take unit vectors in the ranges of $`E_{n,i}`$ and $`F_{n,i}`$ with real inner product $`C_{n,ii}`$. Their normalized sum passes either exact-count test with probability at least $`(1+C_{n,ii})/2`$, by projection onto the corresponding unit vector.

Average the state of this sum with its image under the exchange of the two output blocks. Now average independently at every site over $`\bar U_R\otimes U_A\otimes U_B`$ for single-qubit Clifford unitaries $`U`$, then over simultaneous permutations of the triples. The exchange average makes the two marginal states equal. The subsequent averages preserve both test probabilities. On either marginal the Pauli subgroup dephases the Bell basis because the four Bell vectors have distinct characters under bilateral Pauli conjugation. The Clifford action permutes the three nonidentity Pauli labels transitively while fixing the Bell target. The permutation average then makes strings with the same count equiprobable. Each marginal is Bell diagonal and the reference is maximally mixed. Thus this is a normalized joint Choi state of a channel, and the common marginal is a Pauli channel.

Mix these joint states using weights $`p_{n,i}`$. The resulting common marginal has probability at least $`p_{n,i}(1+C_{n,ii})/2`$ for every count $`i`$, with identical conditional distribution to the target on its support. Since one minus total variation is the sum of the pointwise minima, the Pauli distance formula in (1) gives

```math
g_n\ge \tfrac12\sum_i p_{n,i}C_{n,ii}.
\tag{7}
```

On the tensor power of a single principal plane set $`W=w^{\otimes n}`$ and $`U=H^{\otimes n}`$. The restriction of $`F_{n,j}`$ to this space is $`UE_{n,j}U`$ and $`\|E_{n,i}W\|^2=p_{n,i}`$. Expanding both vectors in the count decomposition gives

```math
\eta^n=\langle W,UW\rangle
\le \sum_{i,j}\sqrt{p_{n,i}p_{n,j}}\,C_{n,ij}.
```

Indeed the operator norm of $`E_{n,i}UE_{n,j}`$ on this subspace is bounded by the full-space norm $`C_{n,ij}`$. By Cauchy–Schwarz,

```math
\sum_{i,j}p_{n,i}p_{n,j}C_{n,ij}^2\ge\frac{\eta^{2n}}{(n+1)^2}.
\tag{8}
```

Now double the block. The range of $`E_{2n,i+j}`$ contains that of $`E_{n,i}\otimes E_{n,j}`$, and that of $`F_{2n,i+j}`$ contains the range of $`F_{n,j}\otimes F_{n,i}`$. Consequently $`C_{2n,i+j,i+j}\ge C_{n,ij}C_{n,ji}=C_{n,ij}^2`$, using exchange symmetry. Convolving the binomial laws in (7) and applying (8) gives $`g_{2n}\ge\eta^{2n}/(2(n+1)^2)`$.

For an odd block, append one site to both tensor products. Each one-site diagonal overlap is at least $`1/2`$ by the same plane representation. The convolved estimate becomes $`g_{2n+1}\ge\eta^{2n}/(4(n+1)^2)`$. This also holds for $`n=0`$ directly by (7). Since $`0<\eta\le1`$ by the formula for $`H`$, this proves (5).

## Moderate deviations

Write $`\delta=\delta_n`$, $`g_n=1/2-d_n(a-\delta)`$. The upper bound in (5) and $`-\log\eta(a-\delta)=(8/3+o(1))\delta^2`$ give the lower bound on $`-\log g_n`$. The polynomial denominator in the other side of (5) could matter when $`n\delta^2`$ diverges slowly, so we use a separate argument.

Conversely, (1) implies

```math
g_n\ge\tfrac12\sum_k\min\{B_{n,q_n}(k),B_{n,r_n}(k)\}.
```

Restrict the sum to $`|k-na|\le\sqrt n`$. The $`B_{n,a}`$ mass there is at least $`1-\sigma^2`$ by Chebyshev's inequality. For $`u=q_n`$ or $`r_n`$, uniformly on this interval,

```math
\log\frac{B_{n,u}(k)}{B_{n,a}(k)}
=-nD(a\Vert u)+(k-na)\log\frac{u(1-a)}{a(1-u)}
=-(8/3+o(1))n\delta^2.
```

Indeed $`u=a\pm\delta+O(\delta^2)`$ and $`\sqrt n\,\delta=o(n\delta^2)`$. This lower bound avoids a polynomial prefactor even when $`n\delta^2`$ grows very slowly. The third result follows.

## Consequence for unassisted finite codes

For an encoder and decoder transmitting a system of dimension $`K\ge 2`$, let $`F_e`$ be the overlap with a maximally entangled target after transmission of one half of that state. Replacing the physical channel by any self-compatible $`M`$ preserves self-compatibility of the effective channel. Apply the encoder once and the decoder to each output block separately. The same projection argument as above in dimension $`K`$ has cross inner products $`\delta_{jk}/K`$, giving overlap at most $`(1+1/K)/2`$ for either output. The change in test probability is at most half the diamond distance. Thus

```math
F_e\le (1+1/K)/2+d_n(q).
```

For $`q\ge 1/4`$ this rules out reliable transmission even for a single qubit. For $`K_n\to\infty`$ and $`q_n=1/4-c/\sqrt n`$, the limit superior of $`F_e`$ is at most $`\Phi(4c/\sqrt3)`$.
There is also a reliability consequence for fixed $`0<q<1/4`$. Set $`E=-\log\eta(q)`$. If $`\liminf_n(\log K_n)/n>E`$, then (5) gives

```math
1-F_e\ge \frac{\eta(q)^n}{4(\lfloor n/2\rfloor+1)^2}-\frac1{2K_n},
\qquad \limsup_n\frac{-\log(1-F_e)}{n}\le E .
```

This restricts how fast the error can decrease. The lower bound on error tends to zero and permits reliable communication. It gives no new zero-capacity interval.
