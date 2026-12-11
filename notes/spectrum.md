# A lower spectrum and one scalar trace deficit

The executable [audit/spectrum.py](../audit/spectrum.py) builds **both** marginal and joint output matrices from the input amplitudes. The only imported numerical dependency is [python-flint](https://python-flint.readthedocs.io/en/latest/arb.html), used for Arb ball arithmetic. No state vector, matrix entry, numerical eigenvalue or output interval is read from the Yu or Henry archives. The proof uses the channel coding theorem and the symmetric embedding. These computations use a different numerical certificate than the two-sided eigenvalue enclosures in Yu.

## Input and output

Write $`N,D`$ for **counts** of input and retained output levels, starting at zero. For $`i=0,1`$, take independently normalized amplitudes proportional to
$`\exp(-(n-\mu)^2/(2\mu c^2))`$ for $`n\equiv i\bmod 3,\ 0\le n<N`$, zero otherwise. The reference label $`i`$ has probability $`p_i`$ with $`p_0=p`$ and $`p_1=1-p`$. Here $`c`$ is [Henry's amplitude convention, Eq. (3.1)](https://zenodo.org/records/24990550). [Yu's probability convention](https://zenodo.org/records/25074864) uses a width smaller by $`\sqrt2`$. The receiver projects on $`j<D`$, replacing overflow by an orthogonal flag. The reference has dimension two. The complete decoded dimensions are $`D+1, 2(D+1)`$.

For $`t=1-4q/3`$, set $`T=2t^2/(1+t)`$, $`a=2t/(1+t)`$, $`r=1-a`$. The loss and amplifier transition **amplitudes** are

```math
L_{kn}=\sqrt{\binom nk T^k(1-T)^{n-k}},
\qquad A_{jk}=\sqrt{\binom jk a^{k+1}r^{j-k}}.
```

Kraus labels are $`n-k`$ and $`j-k`$. Equal labels on both sides preserve the difference of the number indices. Let $`v_n`$ include the factor $`\sqrt{p_i}`$ for the appropriate reference label and write $`b_n=v_n\sqrt{n!}`$. For offset $`d\ge0`$ the joint entry on row $`(i,j)`$, column $`((i+d)\bmod3,j+d)`$ is zero if the right label is 2. Otherwise it equals

```math
\sqrt{j!(j+d)!}
\sum_{k=0}^{\min(j,N-d-1)}
\frac{r^{j-k}}{(j-k)!}\frac{a(Ta)^{k+d/2}}{k!(k+d)!}
\sum_{\substack{k\le n<N-d\\n\equiv i\ (3)}}
b_n b_{n+d}\frac{(1-T)^{n-k}}{(n-k)!}.
```

Multiply the two loss and two amplifier amplitudes to obtain this identity. The code evaluates these convolutions either directly or by polynomial multiplication after reversing the input diagonal. No loss or amplifier index contributing to a retained entry is omitted. Transposition supplies negative offsets. The marginal uses the sum over equal reference labels. There are three sectors for each matrix, indexed by $`j-i`$ modulo 3 for the joint state and $`j`$ modulo 3 for the marginal. The optional [Kraus tests](../tests/test_spectrum.py) compare both implementations entry by entry with the unreduced formula at small sizes, including $`D>N`$ and $`N>D`$.

## How to certify without trusting the eigensolver

For each retained positive semidefinite sector $`M`$:

1. Optionally propose a thin real factor $`A`$ by pivoted Cholesky on midpoints. Recompute $`e\ge\|M-AA^T\|_F`$ with outward bounds using the original ball matrix. The nonzero spectra of $`AA^T`$ and $`A^TA`$ agree, and Weyl's inequality bounds each ordered shift by $`e`$. Work with $`C=A^TA`$, or $`C=M,\ e=0`$ on the direct path.
2. Use approximate eigenvectors and a polar iteration to propose a rectangular matrix $`V`$ of exact dyadic midpoints. Only the following certified inequalities on the **final** $`V`$ matter. Enclose $`\delta\ge\|V^TV-I\|_F`$ and $`s\ge\|\operatorname{offdiag}(V^TCV)\|_F`$. The code rejects a failed Gram refinement. Put $`D_i`$ equal to the exact diagonal entries of $`V^TCV`$.
3. By Weyl, the descending eigenvalues of $`V^TCV`$ dominate the descending $`D_i-s`$. Also $`VV^T\preceq(1+\delta)I`$. Compare $`C^{1/2}VV^TC^{1/2}`$ with $`(1+\delta)C`$ and use the nonzero spectrum identity again. Thus the sorted, downward-rounded numbers
   $`l_i=\max(0,(D_i-s)/(1+\delta)-e)`$,
   padded by zeros, bound the descending spectrum of $`M`$ from below. The implementation can sum the entropy terms without sorting. Sorting preserves componentwise bounds. All discarded directions, including the flag, get zero lower bounds.
4. For either full state, $`0\le l_i\le\lambda_i`$ after matching, and the sum of unknown increments is exactly $`1-\sum_i l_i`$. Let $`\Delta`$ be an upper bound on this deficit. For $`g(x)=-x\log_2 x`$ and $`0\le x\le x+y\le1`$,
   $`-y/\ln2\le g(x+y)-g(x)\le g(y)`$.
   The lower inequality integrates $`g'\ge-1/\ln2`$, and the upper is scalar subadditivity. Concavity and $`\Delta<0.1`$ therefore give

```math
\left|S-\sum_i g(l_i)\right|\le \Delta\log_2(d/\Delta)
```

for the **full** dimension $`d`$. The right side increases in the range used. In particular no extrapolation of tiny or negative approximate eigenvalues enters the entropy. Subtract the two balls and test the result inside Arb before printing. Decimal displays include an outward radius. Elapsed times and the selected subspace sizes can vary by machine.

## Direct calculations

| Total error | Input $`(\mu,c,p)`$ | $`(N,D)`$ | Bits of precision | Enclosed decoded coherent information, bits |
|---|---|---|---:|---|
| 0.2055 | $`(210,1.52,0.525)`$ | $`(454,453)`$ | 256 | $`[3.63553384\pm0.00000000112]\,10^{-44}`$ |
| 0.2072 | $`(410,1.4,0.525)`$ | $`(861,864)`$ | 448 | $`[6.339168321\pm0.000000000731]\,10^{-96}`$ |
| 0.2084 | $`(800,0.975\sqrt{2},0.5)`$ | $`(1888,1620)`$ | 736 | $`[6.3757\pm0.0000336]\,10^{-189}`$ |
| 0.2085 | $`(960,0.970\sqrt{2},0.5)`$ | $`(2100,1950)`$ | 864 | $`[7.1522794\pm0.0000000518]\,10^{-227}`$ |

See [run 2055](../evidence/2055.log) and [run 2072](../evidence/2072.log). The latter uses exactly the input of Henry's Theorem 3.1. The output cutoff differs. This is a separate interval test at the same noise level, not a byte-for-byte reproduction of Henry's program. The [0.2084 calculation](../evidence/2084.log) uses the same input amplitudes as Yu at 0.20835, evaluated at increased noise. Both spectra were regenerated. The [0.2085 calculation](../evidence/2085.log) changes the center and width. Its two trace deficits are below $`8.18\cdot10^{-239}`$ and $`2.10\cdot10^{-238}`$. The three marginal sectors have dimension 650, and the three joint sectors have dimension 1300 before adding the flag. Positive decoded coherent information lower-bounds the full value by data processing. [The finite-block calculation](finite.md) converts the sign to a rate without using the archived 800-comb spectra.

## Scope of verification

The arithmetic is computer-assisted. The trusted base includes the stated Gaussian model, exact formulas above, standard matrix inequalities, the Python runtime and the FLINT implementation of ball arithmetic. The numerical calculations are not inside Lean. The solver's approximate eigenpairs and the proposed low-rank factor are untrusted hints because their residuals are checked. The log files are evidence of executions. A fresh verification regenerates the matrices, residuals and entropy bounds.

## A second construction by translating two polynomials

For the [cross-check at 0.2084](../audit/shift.py) put $`h_k=\binom{k+d}d`$. If $`z_n`$ is the input diagonal at offset $`d`$ for a fixed reference label, then the product of the loss amplitudes on both sides contains the binomial factor $`\binom nk\sqrt{h_n/h_k}`$. The amplifier factor is $`\binom jk\sqrt{h_j/h_k}`$. Define

```math
P(x)=\sum_{n<N-d}z_n\sqrt{h_n}\,x^n,\qquad
u_k=[x^k]P(1-T+Tx).
```

For $`m=D-d-1`$, form the polynomial

```math
B(x)=\sum_{k=0}^m \binom mk u_k a^k x^{m-k}/h_k .
```

Then the retained diagonal is

```math
a(Ta)^{d/2}\frac{\sqrt{h_j}}{\binom mj}[x^{m-j}]B(r+x).
```

This follows by expanding the two powers and using $`\binom mk\binom{m-k}{m-j}=\binom mj\binom jk`$. The calculation uses 752-bit arithmetic, a reversed basis in every sector, a different factor cutoff and separate one-sided estimates of the entropy error in natural units. It shares the low-rank and Ritz routines with the primary calculation. The independently implemented matrix formulas and the direct Kraus test cover different failure modes. Agreement is not an independent verification of the arithmetic library.

## Scalar entropy aggregation checked by Lean

The proof in [Entropy.lean](../formal/Entropy.lean) gives a second, coarser way to propagate the recorded deficits at $`q=0.2085`$. Scale both probabilities and entropies by $`10^{243}`$. Let $`u=\lambda_i-l_i\ge0`$. The pointwise lower bound above gives an entropy increment at least $`-2u`$. For the upper bound put $`\eta=2^{-810}<10^{-243}`$. The tangent line of $`g`$ at $`\eta`$ gives

```math
g(l_i+u)-g(l_i)\le g(u)\le
(810-1/\ln2)u+\eta/\ln2\le810u+2\cdot10^{-243}.
```

In scaled units the constant per entry is 2. A length bound of 3902 and a deficit at most 300000 imply an error between $`-600000`$ and $`243007804`$. Each actual deficit is smaller than the allowed one. The primary program's symmetric interval for the entropy difference contains both the exact decoded value and the nominal difference of the two lower-spectrum entropy sums, since it is obtained by adding balls containing zero. Its printed lower endpoint is above $`71500000000000000`$ in these units. Even the coarser estimate therefore gives a true difference above $`70000000000000000`$, or $`7\cdot10^{-227}`$ bits. This is a consistency check using the same lower spectra.

Lean proves the list aggregation, the implication from those scalar hypotheses and several integer comparisons. It does not derive the spectral matching, the tangent inequality, the nominal entropy sums or the numerical deficits.
