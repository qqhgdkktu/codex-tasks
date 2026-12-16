# Independent arithmetic for five members of the elliptic family

**Mikita Aharodni** · 16 December 2026

Use Python with SageMath 10.10 available in that environment, including
its GAP executable on the search path. With the directory containing the
input CSV, `packet.json` and `mu.json` as the first argument, the command is

```sh
python3 -B mumford_check.py INPUT_DIR
```

The optional second argument is the working prime. The five recorded
calculations use the defaults below. The script reads only the inputs.
It computes the local corrections before opening the reference table.
It imports no other code in this directory.

The method is the tangent interpolation and homogeneous doubling in
`MUMFORD.md`. The inputs have been ordered so that indices 1, 2 and 4
are the elliptic anchors, and the omitted entry has index 5. The program
checks all pair conditions, the three outer abscissae as a set, and
the transformation to the supplied monic quintic. It computes the
relations for two-descent via Hilbert symbols at the supplied witnesses.
It uses 21 duplications at each bad prime with bounds on precision and
on the denominator of the recovered correction.

For each group let $n$ be the least common multiple of the relevant
reduction orders. Put $e=\max(1,v_2(n))$ and choose a signed power of
two $\lambda$ congruent to 1 modulo the odd part of $n$.
The lifts at $2^e\lambda^i A$ for $i=0,1,2$ give a single disk.
For a negative multiplier the sign of the middle divisor is reversed
before evaluating differentials. If $z_i$ denotes the logarithm of the
first unit coordinate divided by $p$ modulo $p$, the local contribution
is recovered as

$$
\frac{z_2-(\lambda+1)z_1+\lambda z_0}
 {4^e\lambda(\lambda-1)^2(\lambda+1)}\pmod p.
$$

All five cases have $e=1$ on both groups. The determinant test uses the
columns of the abelian logarithm divided by $p$ in the basis $dx/y,x\,dx/y$.

| Input | $p$ | Orders of $D_0,D_1,P$ | $\lambda_J$ | $\lambda_E$ | Rank of descent equations | Global slopes | Local slopes | Difference |
| --- | ---: | --- | --- | --- | --- | --- | --- | ---: |
| $V_3$ | 83 | 1002, 1002, 42 | $2^{166}$ | $2^6$ | 106 of 112 | 43, 59 | 74, 27 | 71 |
| $V_5$ (S3457) | 83 | 746, 746, 42 | $-2^{186}$ | $2^6$ | 222 of 228 | 57, 59 | 27, 27 | 49 |
| $V_7$ | 101 | 350, 1050, 10 | $2^{60}$ | $-2^2$ | 342 of 348 | 18, 79 | 45, 90 | 96 |
| $V_9$ | 83 | 834, 278, 42 | $-2^{69}$ | $2^6$ | 422 of 428 | 9, 59 | 76, 27 | 35 |
| $V_{11}$ | 83 | 146, 438, 42 | $2^{18}$ | $2^6$ | 486 of 492 | 48, 59 | 37, 27 | 30 |

The last column is the difference of the two evaluations of the slope
with weights $1,-2$. For $V_7$ the prime 83 divides the discriminant of
the quintic, so the calculation instead uses 101. This computation
does not by itself establish the required sieve conditions or constancy
of the finite corrections on the candidate residue classes. Those are
separate requirements for each sextuple.
