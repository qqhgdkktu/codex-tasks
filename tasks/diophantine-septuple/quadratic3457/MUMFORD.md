# An independent doubling check for S3457

**Mikita Aharodni** · 16 December 2026

Run `python3 -B mumford_check.py` from this directory in a Python environment that imports SageMath. The reference run
used SageMath 10.10. The optional argument is the directory containing the
input files. The script imports no other program from this directory.
It reads the six rationals from `S3457.csv`, the five roots and local
descent witnesses from `packet.json`, and compares with `mu.json` only
after the finite corrections have been calculated. The output is recorded
in [mumford_check.log](mumford_check.log).

The independent part is the arithmetic. In particular neither the Kummer
polynomial tables nor a biquadratic addition ladder is used. The input
curve, local witnesses, normalization of the heights and mathematical
bounds for the correction terms are shared with the paper. This check
does not replace the argument for all depths in the disk. A [second script](sage_sieve.py) checks every seed, lift and depth of the sieve with SageMath elliptic curve arithmetic. See the [sieve transcript](sage_sieve.log).

## The two rank bounds

At each finite place the square-class map is evaluated through Hilbert
symbols against a local basis, consisting of a nonsquare unit and the
uniformizer at odd primes, and of $-1,2,5$ at 2. At infinity use the sign.
For each local image take a basis of its annihilator and pull it back to
the four free global coordinates. The resulting 228 by 228 matrix has
rank 222 over $\mathbf F_2$. Its kernel has dimension six, including four
dimensions from rational two-torsion. The local witnesses span the required
dimensions $2,6,4$ at infinity, 2 and odd primes respectively.
For the elliptic curve Sage computes the rank and generators with
`proof=True, use_database=False`. The rank is one, the torsion subgroup
has order 12 and a generator $G$ satisfies $6G=\pm 6P$.

## Tangent interpolation and the homogeneous scalar

Write $f(X)=X^5+aX^4+bX^3+cX^2+dX+e$ in the monic model of the paper.
A generic Mumford divisor has
$D=X^2-sX+r$ and $Z=uX+v$ with $D\mid f-Z^2$. Its lift is

$$
g(1,s,r,k), \qquad k=u^2-c-sb-s^2a-s(s^2-r).
$$

For doubling, let $H=(f-Z^2)/D$ and write $H\bmod D=T_1 X+T_0$.
With $B=ru^2+suv+v^2$, put

$$
q=\frac{vT_1-uT_0}{2B},\qquad
j=\frac{(us+v)T_0+ruT_1}{2B}.
$$

Then $Y=Z+(qX+j)D$ satisfies $Y^2=f\bmod D^2$. The new divisor has
$D'=(Y^2-f)/(qD)^2$, $Z'=-Y\bmod D'$ and the new scalar is
$g'=g^4(4qB)^2$. When doubling a theta point $(w,z)$ one starts with
$D'=(X-w)^2$, $Z'=z+(X-w)f'(w)/(2z)$ and scalar $4z^2$ times the fourth
power of the input scale.

Here is a justification of the scalar. On the chart $g=1$, write
$A=u^2$, $C=2uv$, $E=v^2$. The coefficients of $H=X^3+h_2X^2+h_1X+h_0$
and these three quantities can be recovered polynomially by

$$
\begin{aligned}
h_2&=a+s, &h_1&=b+sh_2-r, &h_0&=-k-r(a+s),\\
A&=k+c+sb+s^2a+s(s^2-r),& C&=d+sh_0-rh_1,& E&=e-rh_0.
\end{aligned}
$$

Now $T_1=h_1+sh_2+s^2-r$, $T_0=h_0-r(h_2+s)$. The polynomial

$$
4(ET_1^2-CT_1T_0+AT_0^2)+8s(C^2-4AE)
$$

has degree at most four in $s,r,k$ by expansion. It equals $(4qB)^2$
on the divisor chart. Its degree-four homogenization takes the value
$4f(w)$ at $(0,1,w,w^2)$. It gives the first coordinate of homogeneous
duplication as follows. The first Kummer coordinate cuts out twice the
theta divisor on the Jacobian. Every component of the inverse image of
theta under doubling meets the chart $gB\ne0$ generically. The omitted
curves are theta and its translates by branch classes, whose images
under doubling are not contained in theta. On this chart $q\ne0$
gives a reduced divisor of degree two on doubling, so $q$ vanishes along
that inverse image. The displayed quartic thus vanishes to order at
least two there. Since doubling is étale and both quartic sections
have the same line bundle, their ratio has no poles and is constant.
The theta value $4f(w)$ fixes the normalization.

The finite corrections are obtained by doubling over the local fields,
retaining the full scalar. Each minimum valuation is read only after an
absolute precision check. Every prime is followed through 21 doublings, even after
a zero error term. Rational reconstruction uses the bounds in the paper. All 78
nonzero corrections agree, including those at 2.

## A three-point interpolation at 83

Let $A$ be one of the tested points with lift $a$. Set
$\lambda=-2^{186}$ on the Jacobian and $\lambda=2^6$ on the elliptic
curve. The reductions of $2A$ have orders dividing 373 and 21 respectively.
Thus $2\lambda^i A$ for $i=0,1,2$ lie in a single residue disk. The script
checks the disk in the affine coordinates. For the middle Jacobian
divisor the sign is reversed. This leaves its homogeneous Kummer lift
unchanged.

Write $\Phi(a)=N^{-2}\log_p((a_N)_g)$ for the local expression in the
paper, with $p=83$. Modulo $p^2$ it scales by $\log_p c$ under
$a\mapsto ca$ and satisfies $\Phi(\delta a)=4\Phi(a)$. Indeed normalized
multiplication commutes with doubling by homogeneity and normalization
at the identity. At a formal point the nonlast coordinates, normalized
by the last coordinate, are in $p^2\mathbf Z_p$. The last coordinate
therefore changes under duplication by the fourth power modulo $p^2$.

For $i=0,1,2$ take the logarithm divided by $p$ of the first unit
coordinate of the homogeneous lift obtained by $1+186i$ or $1+6i$
successive doublings. Denote the results modulo $p$ by $z_i$.
After dividing by that unit the lift is analytic on the disk. Its
local expression $\Phi$ modulo $p^2$ is affine in the first-order
displacement, which is proportional to $\lambda^i-1$ by the formal
group law. Thus for constants $b_0,b_1$ one has

$$
z_i=4\lambda^{2i}\Phi(a)/p+b_1\lambda^i+b_0\pmod p.
$$

Eliminating the two constants gives

$$
\Phi(a)/p=\frac{z_2-(\lambda+1)z_1+\lambda z_0}
 {4\lambda(\lambda-1)^2(\lambda+1)}\pmod p.
$$

The denominators are units since $\lambda$ reduces to 18 or 64.
This evaluates the local term without computing the multiplication
ladder for $N=746$ or 42.

For the abelian logarithm, the invariant differentials on the symmetric
square in the monic basis have coordinates

$$
\frac{v\,ds+u\,dr}{B},\qquad
\frac{(ur+sv)\,ds-v\,dr}{B}.
$$

These follow by adding the two point differentials and extend across
a repeated nonbranch point. Evaluate them at $2A$ using the change of
$s,r$ from $2A$ to $2\lambda A$, and divide by $2(\lambda-1)p$. The
change of basis in the paper gives the logarithm of $A$ divided by $p$.
The elliptic calculation uses $dX/Y$.

For $D_0,D_1,D_0+D_1,D_0-D_1,P$ the resulting local terms divided by
$p$ are $28,26,70,33,59$, and the corrections give $25,26,74,23,58$.
For the local points at $x=p$ the terms are 55 and 3. Thus both local
slopes are 27. The logarithm columns are $(62,50),(34,31)$ and 39.
They yield global slopes 57 and 59, and the difference
$(57-2\cdot59)-(27-2\cdot27)=49\bmod83$.
