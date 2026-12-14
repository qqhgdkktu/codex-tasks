# A finite block from a limiting sign

At $`q=0.2085`$ a [direct spectral calculation](spectrum.md) and $`M=10^{240}`$ give $`Q(D_q)>5\cdot10^{-467}`$. At $`q=0.2084`$ a direct [spectral certificate](spectrum.md) and $`M=10^{203}`$ give $`Q(D_q)>5\cdot10^{-392}`$.

For the [independently computed 0.2072 point](spectrum.md), take $`M=10^{109}`$. The result is $`Q(D_{0.2072})>5\cdot10^{-205}`$ without either archived spectrum. The estimate holds for excitation and retained output indices below 2100, $`M\ge10^{109}`$, and the stated parameter rectangle. The benchmark at 0.2055 only uses the Gaussian limit. The [English preprint](../reports/depolarizing-threshold-en.pdf) derives the exact finite-spin identity from the Schur decomposition.

Under the [two spectral hypotheses](transfer.md), the symmetric input there on
$`M=10^{203}`$ qubits at $`q_2=0.208350005`$ satisfies

```math
I_c(\rho_M,D_{q_2}^{\otimes M})>7\cdot10^{-190},
\qquad Q(D_{q_2})>7\cdot10^{-393}.
```

The block length is sufficient, not optimized. The input is a mixture of two explicit Dicke superpositions. The rate is an asymptotic coding lower bound in qubits per channel use, not the fidelity of a single block. No matrix of size exponential in $`M`$ is constructed.

The useful estimate here is that **forgetting** the spin after decoding cancels the first-order fluctuations in a matrix-valued Taylor expansion. We bound trace distance before taking entropies. Keeping the spin label is also allowed, and can only improve coherent information.

## Exact retained output

For the two-point example fix $`t=t_2`$, $`r=(1-t)/(1+t)`$, $`\lambda=(1+t)/2`$, input numbers $`0\le n<1888`$ and retained output numbers $`0\le j<1620`$. Replace each number ket by the corresponding normalized Dicke vector on $`M`$ qubits. Measure the Schur spin $`s/2`$, discard its multiplicity, identify its levels $`j<1620`$ with one **common** output space (pad missing levels by zeros), and send all higher levels to a single orthogonal flag, removing cross terms. Finally discard $`s`$.

Use [Yi Yu, Theorem 4.5](https://zenodo.org/records/25074176), equivalently [Ahmed et al., Eqs. (10)–(11)](https://arxiv.org/pdf/2609.39747v3#page=3). Let $`K\sim\mathrm{Bin}(M,1-\lambda)`$, $`s=M-2K`$. For negative $`s`$ the retained contribution is zero. Otherwise draw $`l\mid s\sim\mathrm{Bin}(s,r)`$ and put $`N=s-l`$. Define a linear operator, with the last two indices recording the lost and added excitations,

```math
W_M|n\rangle=\sum_{b,v}\sqrt{c_M H(n,b)J(j,v)}\,|j,b,v\rangle,
\quad u=n-b,\quad j=u+v,\quad c_M=\frac{s+1}{M-K+1},
```

```math
H(n,b)=\frac{\binom{N}{u}\binom{M-N}{b}}{\binom Mn},
\qquad
J(j,v)=\frac{\binom{N}{u}\binom lv}{\binom sj}.
```

Use $`0\le b\le n,\ v\ge0,\ 0\le j\le s,\ j<1620`$ and zero for invalid numerator indices. For input purification $`\Psi`$ let $`\sigma(W)`$ denote the unnormalized positive operator obtained by applying $`I_R\otimes W`$ and tracing out $`b,v`$. The retained state equals $`\mathbb E\sigma(W_M)`$. In fact the spin multiplicity is $`\binom MK-\binom M{K-1}=\binom MK c_M`$. The remaining weights are exactly the two binomial laws above. Splitting a Dicke vector before tracing yields $`\sqrt H`$. The unnormalized symmetric amplifier, compression of the kept state tensored with identity, contributes $`\sqrt J`$. Its trace factor before the cutoff is $`(s+1)/(N+1)`$ by covariance and evaluation on identity. In particular $`\|\sigma(W_M)\|_1\le M+1`$. The formal binomial law includes $`s<0`$ only as zero summands. The decoder is trace preserving and the flag substate is the reference marginal minus the retained partial trace.

## Centered parameters

Let $`X=s/M`$ and $`Y=l/s`$ when $`s\ge M/2`$, setting $`Y=r`$ otherwise (the actual operator still uses $`l`$ for nonnegative $`s`$). Write $`\Delta=(X-t,Y-r)`$. Then

```math
\mathbb E\Delta=0,\qquad
\mathbb E\Delta_1^2\le 1/M,\qquad
\mathbb E\Delta_2^2\le1/(2M),\qquad
\mathbb E\|\Delta\|_1^2\le3/M.
```

These follow by conditioning and the binomial variance. Hoeffding on the two binomial proportions gives $`\Pr(\|\Delta\|_\infty>0.03)\le4e^{-M/10000}\le M^{-2}`$, using $`e^x\ge x^3/6`$. On the good rectangle $`0.69<x<0.76`$, $`0.13<y<0.20`$. Here $`x=X,y=Y`$.

In $`W_M`$ replace $`c_M,H,J`$ by

```math
c=\frac{2x}{1+x},\qquad
H_0=\binom nb T^u(1-T)^b,\quad T=x(1-y),\qquad
J_0=\binom jv(1-y)^u y^v.
```

Call the result $`W(x,y)`$, with the same retained levels. At the center $`(t,r)`$ we have $`c=1-r`$ and $`T=2t^2/(1+t)`$, exactly the loss and amplifier weights of the limiting channel with its output cutoff. In any column the sum of $`J_0`$ over unrestricted $`v`$ is $`1/(1-y)`$ by the negative-binomial series. Columns have disjoint support since $`n=j+b-v`$, also for all partial derivatives. Thus $`\|W\|^2\le c/(1-y)<2`$ in operator norm.

## Two error bounds

**Sampling without replacement.** For a hypergeometric probability of $`k`$ successes among $`w`$ draws out of $`P`$ positions with $`S`$ successes, divide by the binomial probability with parameter $`S/P`$. The ratio is

```math
\frac{\prod_{i\lt k}(1-i/S)\prod_{i\lt w-k}(1-i/(P-S))}
     {\prod_{i\lt w}(1-i/P)} .
```

Products start at zero. For both $`H,J`$ all three populations are at least $`0.08M`$, and $`w<2100`$. The numerator and denominator separately belong to $`[1-3\cdot10^7/M,1]`$ by summing the deficits of the factors. Also $`1\le c_M/c\le1+2/M`$. Thus the amplitude ratio differs from one by at most $`10^8/M`$. Disjoint support yields $`\|W_M-W\|\le2\cdot10^8/M`$. Expanding the difference of the outer products of purified vectors and then tracing gives

```math
\|\sigma(W_M)-\sigma(W)\|_1\le(\|W_M\|+\|W\|)\|W_M-W\|<10^9/M .
```

**Averaging.** Write $`S(x,y)=\sigma(W(x,y))`$. Up to a constant the logarithm of each nonzero amplitude is

```math
\tfrac12[\ln c+u\ln T+b\ln(1-T)+u\ln(1-y)+v\ln y].
```

Its first partial derivatives have absolute value below $`12000`$, second partials below $`10^5`$. Indeed the first derivatives of $`\ln T,\ln(1-T)`$ are bounded by 3 and the second by 12 since $`0.55<T<0.662`$, $`|\partial T|\le1`$, $`|\partial^2 T|\le1`$. For the last two logs use 8 and 60, and for $`\ln c`$ use 2 and 4. Use $`u+b=n<2100`$, $`u+v=j<2100`$. Disjoint columns give derivative norm bounds $`\sqrt2\cdot12000`$ and $`\sqrt2(12000^2+10^5)`$. By differentiating the purified outer product,

```math
\|\partial_i S\|_1\le48000,\qquad
\|\partial_i\partial_j S\|_1\le2(4\cdot12000^2+2\cdot10^5)<2\cdot10^9.
```

Subtract the affine approximation at $`(t,r)`$ from the exact random operator on **all** events. Its expectation is exactly $`S(t,r)`$ because $`\mathbb E\Delta=0`$. On the rectangle the error is bounded by $`10^9/M + 10^9\|\Delta\|_1^2`$ by Taylor's theorem and the first comparison. Off the rectangle it is at most $`M+1+2+3\cdot48000<2M`$. Combining the expectations yields

```math
\|\mathbb E\sigma(W_M)-S(t,r)\|_1 \le 6\cdot10^9/M < 10^{10}/M.
```

## Rate

The flag difference is minus the partial trace of the retained difference. Hence the trace **distance** of the two complete decoded states is at most $`\epsilon=10^{10}/M=10^{-193}`$. For the rate calculations $`D\le1950`$, so both relevant dimensions are below $`2^{12}`$. The [Fannes–Audenaert inequality](https://arxiv.org/abs/quant-ph/0610146) bounds the error in the entropy difference by

```math
2[12\epsilon+h_2(\epsilon)]<2\cdot10^{-190}.
```

By [the overflow estimate](transfer.md#5-what-is-assumed-about-the-two-computations), the limiting decoder itself loses less than $`784\cdot10^{-195}`$ at $`t_2`$. Subtraction from $`10^{-189}`$ leaves more than $`7\cdot10^{-190}`$. Data processing and the [quantum channel coding theorem](https://arxiv.org/abs/quant-ph/0304127) give the stated rate after division by $`M`$. The same rate lower bound applies at smaller total error by adding depolarization at the receiver.

## Direct certificate at 0.2072

Use $`t=1357/1875`$, $`r=259/1616`$, $`N_{\rm in}=861`$, $`D=864`$ and the reference weights in [the spectral note](spectrum.md). Both coordinates with radius 0.03 still lie within the good rectangle. The proof of the trace-distance estimate is independent of the two weights. With $`M=10^{109}`$ the trace distance is at most $`10^{-99}`$ and the entropy error is at most $`2(12+4\cdot99+2)10^{-99}<10^{-96}`$. The direct **decoded** lower bound exceeds $`6\cdot10^{-96}`$, so no additional flag correction is needed. The coherent information of the qubit block exceeds $`5\cdot10^{-96}`$. Divide by $`M`$.

## Direct certificate at 0.2084

For $`t=1354/1875`$, $`r=521/3229`$ the square of radius $`0.03`$ is inside the same rectangle. The bound just proved for fixed cutoffs applies to $`N_{\rm in}=1888`$, $`D=1620`$. Set $`M=10^{203}`$. Then $`\epsilon=10^{-193}`$ and the sum of the two entropy errors is at most $`2(12+4\cdot193+2)10^{-193}<10^{-189}`$. The [direct calculation](../evidence/2084.log) gives $`F_D>6\cdot10^{-189}`$ with the flag already included. The qubit block has coherent information greater than $`5\cdot10^{-189}`$ bits. Division by $`M`$ gives the quoted rate. The archived spectra and the two-point transfer do not enter this argument.

## Direct certificate at 0.2085

For $`q=417/2000`$, substitution gives $`t=361/500`$ and $`r=139/861`$. The same closed square lies within the prescribed rectangle. Take $`N_{\rm in}=2100`$ and $`D=1950`$. With $`M=10^{240}`$, the trace distance is at most $`10^{-230}`$ and the largest complete dimension is $`3902<4096`$. Using $`h_2(x)\le x(\log_2(1/x)+2)`$ gives a two-entropy error of at most

```math
2(12+4\cdot230+2)10^{-230}=1.868\cdot10^{-227}.
```

The [direct enclosure](../evidence/2085.log) lies above $`7\cdot10^{-227}`$ with the flag included. Even after subtracting the error, coherent information exceeds $`5\cdot10^{-227}`$ bits. Thus $`Q(D_{0.2085})>5\cdot10^{-467}`$. Finite-block continuity in $`q`$ yields the strict threshold inequality.
