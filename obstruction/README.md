# A rank obstruction for four chosen entries

Let a rational Diophantine set have distinct nonzero entries and require every
off-diagonal product plus one to be a rational square. Signs are unrestricted,
and zero is a square.

**General result.** For $q>1$, if $E_q:y^2=x(x+1)(x+q^2)$ has
rank zero, then a pattern $a,a+h,a+qh,a+(q+1)h$ with $h\ne0$ cannot be part
of any sextuple. If $q$ is nonsquare it cannot even form a quadruple.
If $q=w^2$ with $w>0$, there are infinitely many quadruples. They are all
maximal if $1+q$ is nonsquare, or if $w$ is nonsquare and $E_w$ has rank
zero. See [Theorem 3](../report/diophantine-septuple-en.pdf#page=4).

**Infinite family.** [Theorem 3A](../report/diophantine-septuple-en.pdf#page=7) on pp. 7–8 treats $q=2P/Q$ with four
simultaneously prime linear forms. It gives an asymptotic in every fixed
interval strictly above one. Proposition 3B treats square ratios, e.g.
$q=(335/109)^2$. Infinitely many maximal quadruples for each admissible
ratio follow by the conic construction. Infinitude of those square ratios
uses the convex-region extension discussed by
[Achenjang and Woo, p. 38](https://arxiv.org/pdf/2611.16062v1#page=38).
This analytic input is separate from Theorem 3A.

Run `python3 obstruction/prime_patterns.py` at the repository root.
It checks both descent programs on the prime families, verifies the
local factor counts through 97, and checks the four height cutoffs
100, 1,000, 10,000 and 100,000. The expected counts for Theorem 3A are
1, 9, 198 and 7,489. The finite computations are not a proof of density.

**Finite corollary.** In any such set with at least five entries, four of its members
cannot have the form

$$
a,\quad a+h,\quad a+qh,\quad a+(q+1)h
$$

for any of the **1,146** ratios in [shapes.csv](shapes.csv). Here $a$ and
$h\ne0$ are arbitrary rationals. The list comes from all 3,043 reduced
fractions $q=m/n>1$ with $m\le100$. The test gives no exclusion for the other
1,897 ratios.

* For 1,127 listed ratios the four entries already fail to be Diophantine.
* The remaining 19 ratios occur in infinitely many genuine quadruples each.
  Every such quadruple contains a pair with product $-1$ and has no fifth entry.
* A separate test excludes any fifth entry for 136 of the first 1,000
  quadruples $\{-1,-x,x,1\}$ ordered by increasing height of $0<x<1$,
  then by numerator. The other 864 are unresolved by this test.

These are restrictions on a specific pattern. No argument here forces a septuple
to contain four members with equal outer and inner sums. For sets that do,
the test only excludes certain ratios. The [short proof](../report/prime-ratios.pdf) gives the prime family without using the tables. [Lean](../formal/Revision.lean) checks the finite binary implications. The descent and analytic argument are outside the formalization.

## Reproduce the calculations

Use Python 3.10 or later from this directory. No packages or network access
are required.

```sh
python3 check.py -v
python3 shapes.py --limit 100 > shapes.new.csv
python3 symmetric.py --count 1000 > symmetric.new.csv
cmp shapes.csv shapes.new.csv
cmp symmetric.csv symmetric.new.csv
```

The tests regenerate both tables, verify a rational example for each of the
19 square ratios, test the local calculation at 2, check a small independent
slice of the height enumeration, and retain positive-rank controls arising
from four distinct positive squares with equal outer and inner sums. The
positive controls include $1,16,49,64$, giving $q=16/5$.

## 1. A necessary condition on all 70 four-element subsets

Adjoin 0 to a hypothetical septuple to obtain an eight-element set $S$.
Any pair of distinct members still gives a square. At most one pair can have
product $-1$. Indeed, if $a<0<d$ and $ad=-1$, compatibility with both forces
every entry into $[a,d]$. Thus $a,d$ have to be the two extremes.

Choose $A=\{a,b,c,d\}\subset S$ and label it so $1+dt\ne0$ for all
$t\in S\setminus A$. Put $k=(a-d)(b-d)(c-d)$. The elliptic curve

$$
E_A:\qquad Y^2=\prod_{i\in\{a,b,c\}}\left(X+\frac{k}{i-d}\right)
$$

has three distinct rational roots. Each $t\in S\setminus A$ gives points with

$$
X=\frac{kt}{1+dt},\qquad
Y=\pm\frac{k\sqrt{\prod_{i\in A}(1+it)}}{(1+dt)^2}.
$$

For each linear factor the ratio to its value at $t=0$ is
$(1+it)/(1+dt)$, a square. The split descent map in §4 therefore puts all
the points into one coset of $2E_A(\mathbb Q)$. If one factor vanishes, its
class is still determined by the other two. The four distinct parameters
give distinct abscissas and at least seven points in that coset.

By [Mazur's torsion theorem, Theorem 24.20](https://math.mit.edu/classes/18.782/2023sp/LectureNotes24.pdf),
a rank-zero elliptic curve over $\mathbb Q$ with full rational 2-torsion has
at most 16 points, so any such coset has at most $16/4=4$ points. Hence **all
70 curves have positive rank**. They need not be pairwise nonisomorphic.
This argument also works for a sextuple, where three parameters give at least
five points. Compare the induced curves in
[Dujella and Soydan, §1](https://arxiv.org/abs/2105.07293).

## 2. A stronger test for equally spaced outer gaps

Reverse the order if necessary, so $h>0$. Write the increasing entries as
$a,b,c,d$ and define

$$
E_q:\quad y^2=x(x+1)(x+q^2),\qquad P=(q,q(q+1)).
$$

Suppose a nonzero rational $t$ gives four squares
$R_i=1+it$ for $i=a,b,c,d$. If none vanishes then

$$
x=qR_a/R_d,\qquad x+1=(q+1)R_b/R_d,\qquad
x+q^2=q(q+1)R_c/R_d .
$$

Their product is a square. The point obtained belongs to
$P+2E_q(\mathbb Q)$ by §4, and $x>0$, $x\ne q$. The duplication formula
$x(2P)=(x(P)^2-q^2)^2/(4y(P)^2)$ gives $2P=(0,0)$.
Assume $E_q$ has rank zero. Mazur's theorem now leaves the groups
$\mathbb Z/2\times\mathbb Z/4$ and $\mathbb Z/2\times\mathbb Z/8$.
In the first case the coset is $\{P,-P\}$. In the second case the group
of doubles is cyclic of order four and contains $(0,0)$. Its two generators
double to $(0,0)$, so their abscissas are $\pm q$ by duplication. Every
finite double has nonnegative abscissa, forcing both generators to have
abscissa $q$. Thus they are $P,-P$ and the coset is the group of doubles
itself. In either case the only positive abscissa in the coset is $q$,
a contradiction.

A zero can occur only at an endpoint, by monotonicity in $i$. Reading the
four values from the zero end, they are a positive multiple of
$0,1,q,1+q$. Consequently **both $q$ and $1+q$ must be squares**, and the
only possible nonzero parameters are $-1/a,-1/d$. For reduced $m/n$ this
square condition amounts to $m,n,m+n$ all being squares. Only $16/9$ among
the 1,146 certified ratios has this property. Even without the refinement
in §3, two endpoint values could never supply the three distinct additional
members of a septuple.

## 3. When are the four anchors themselves Diophantine?

Assume that all six pair conditions hold. Put
$S_0=a+d=b+c$, $L=ad$, $M=bc$, so $M-L=qh^2>0$. If an internal product
is $-1$, necessarily $L=-1$, and $(1+ab)/(1+ac)=q$ is a square. The only
possible nonzero neighbors from §2 would repeat $a$ or $d$.

Suppose instead all internal radicands are positive. Apply the
[regular fifth formulas in Dujella's survey, §5.1](https://dujella.github.io/ratio.html).
Only their four square identities are needed, so coincidences of the
constructed values with earlier entries would cause no problem.

* If $LM=1$, the formula gives $e=-1/S_0$ since
  $d(1+ab)(1+ac)=S_0(1+L)$. This denominator is nonzero and $e$ cannot
  be either endpoint parameter because $a,d$ are nonzero. For example,
  $1+ae=d/S_0=(1+ad)/((1+ab)(1+ac))$ is a square. The same calculation
  applies with each other entry in the role of $a$.
* If $LM\ne1$, the two distinct values are
  $e_\pm=2(S_0(1+L)(1+M)\pm\prod_{i<j}\sqrt{1+ij})/(LM-1)^2$,
  with the product over the six pairs in the quadruple. Writing
  $r_{ij}=\sqrt{1+ij}$, direct expansion gives
  $1+ae_\pm=(ar_{bc}r_{bd}r_{cd}\pm r_{ab}r_{ac}r_{ad})^2/(LM-1)^2$
  and the other three square identities by symmetry.
  Multiplying the two values gives $e_+e_-=-4(1+L)(1+M)/(LM-1)^2$.
  One way to check the simplification is to expand
  $(1+ab)(1+ac)(1+bd)(1+cd)=S_0^2(1+L)(1+M)+(LM-1)^2$.

Thus in the second case both values are nonzero. They have to be the two
endpoints from §2. This rules out every listed ratio except $q=16/9$.

### The exceptional ratio $16/9$

Equating their product to $1/L$ gives
$(LM+2L+1)^2=0$. Hence $-L=(1+L)/(1+M)$ is a positive rational square.
Write $L=-s^2$, $a=-s/u$, $d=su$ with $s,u>0$, and $w=4/3$ so $q=w^2$.
Since $M-L=(1/s-s)^2=qh^2$ and $s<1$, we have $wh=1/s-s$. Substitution gives

$$
\frac{1+ab}{1+L}=1+w/u,\qquad
\frac{1+bd}{1+L}=1+u/w,\qquad
\frac{1+cd}{1+L}=1+uw .
$$

All three are squares. Dividing the first two shows $w/u$ is a square.
For $x=uw$, the three numbers $x,x+1,x+w^2$ are therefore squares.
This would give a point of $2E_w(\mathbb Q)$ with $x>0$. But $E_{4/3}$
also has rank zero, by §4. From §2 the only possible positive abscissa of
a double would be $w$, which is not a square. This contradiction closes
the exception.

### Nonempty families

For each of the 19 square ratios $q=w^2$, choose $u>0$ with
$1+u^2=(1+q)v^2$. Lines through $(u,v)=(w,1)$ give infinitely many such
rational pairs by taking slopes close to the tangent slope. Exclude
$u^2=q,1/q$. Put $a=-1/u$, $d=u$, $h=(d-a)/(1+q)$, $b=a+h$, $c=a+qh$.
These are distinct and nonzero. In the order $ad,ab,ac,bd,cd,bc$, their
products plus one are

$$
0,\quad qv^2/u^2,\quad v^2/u^2,\quad v^2,\quad qv^2,\quad qh^2 .
$$

Hence each shape occurs infinitely often. Two examples are
$\{-1,-24/25,24/25,1\}$ with $q=49$, and
$\{-9/2,-5/2,-16/9,2/9\}$ with $q=49/36$.
The latter and the general rank obstruction for regular quadruples with an
antipodal pair appear in [rStation paper 153, §§2–4](https://rstation.ai/problems/diophantine_septuple/papers/153/v1).
Here the test starts with arbitrary equal outer gaps, before imposing any
internal pair conditions. The rank calculations are independent.

## 4. How the rank-zero certificates work

[descent.py](descent.py) applies split 2-descent to the integral model
$y^2=x(x+n^2)(x+m^2)$ obtained by scaling the coordinates on $E_q$ by
$n^2,n^3$. All upper bounds below are one-sided. No assumption on the
Tate–Shafarevich group or analytic rank is used.

For $f(x)=\prod_{i=1}^3(x-e_i)$ with distinct rational roots, send a point
to the three square classes of $x-e_i$. At infinity take three trivial
classes. At $x=e_i$ replace the zero by $f'(e_i)$. Their product is trivial.
This is a homomorphism. For a nonvertical line $y=\ell(x)$, evaluate the
monic cubic $f(x)-\ell(x)^2$ at each $e_i$ to see that the product of the
three intersection classes is a square. If the line goes through $(e_i,0)$,
differentiate there to obtain the prescribed replacement. Vertical lines
give the same conclusion by negation.

Its kernel is $2E(\mathbb Q)$. Indeed, in the kernel choose rational
$r_i^2=x-e_i$ with $r_1r_2r_3=-y$, and put $s_1=\sum r_i$,
$s_2=\sum_{i<j}r_ir_j$. The identity

$$
f(x+z)-(-y-s_1z)^2=z(z-s_2)^2
$$

gives a rational half-point by the chord and tangent rule. Doubles map to
the identity by the homomorphism property. Thus by the Mordell–Weil theorem
and full rational 2-torsion the image dimension over $\mathbb F_2$ equals
the rank plus two.

Use $e_1=0,e_2=-n^2,e_3=-m^2$. Only the first two classes need recording.
Their prime support lies in the divisors of $2mn(m-n)(m+n)$, together with
a sign. Indeed, at any other prime all three roots remain distinct, so at
most one integral difference can have positive valuation and that valuation
must be even. A negative valuation of $x$ is shared by the three differences
and is also even. The third difference has positive sign, including its
replacement at the smallest root.

**Odd primes.** At each odd prime $p$ in the support exactly two roots
$e_i,e_j$ coincide modulo $p$ and $e_k$ is separate. Write $v$ for parity of
the valuation and $\chi$ for the nonsquare bit of the unit part. Subscripts
refer to the three recorded classes. Always $v_k=0$. If $e_i-e_k$ is a
square modulo $p$, impose $\chi_k=0$. Otherwise impose

$$
v_i=(v_p(e_i-e_j)\bmod 2)\chi_k .
$$

To see this, away from the double residue the first two colliding
differences have the same unit class and even valuations, so the separate
class is trivial. At the double residue the separate class is the class of
$e_i-e_k$. If this is nonsquare, the two colliding differences cannot both
have valuation below $v_p(e_i-e_j)$, since their ratio would be a square.
At least one has that exact valuation, and both have the same parity.
The root cases follow by the derivative replacement.

**At 2.** Encode a square class by valuation parity and the two bits
$[u\equiv3\pmod4]$, $[u\equiv3,5\pmod8]$ of its odd part. Choose a closest
root $e_i$ and put $t=v_2(x-e_i)$. For $t<-2$ all three classes agree and
are trivial. For $t>2+\max_{j\ne i}v_2(e_i-e_j)$ the other two classes
are those at $e_i$ and determine the first. In the finite interval left
over, try $x=e_i+2^t u$ with $u=1,3,5,7$. A change by a multiple of
$2^{t+3}$ preserves all three classes since their valuations are at most
$t$. Retain the closest-root cases with trivial product, and include the
three roots and infinity separately. This proves coverage without a height
cutoff. The code imposes every linear equation annihilating the resulting
six-bit vectors.

Gaussian elimination over $\mathbb F_2$ now bounds the dimension of the
image by the nullity. Subtract two to obtain the reported rank upper bound.
Only a bound of zero certifies rank zero. For $q=16/9$ the support basis is
$-1,2,3,5,7$, giving ten variables and eight independent constraints.
For $q=4/3$ it is $-1,2,3,7$, giving eight variables and six constraints.

## 5. The symmetric sample

For $0<x<1$, the quadruple $\{-1,-x,x,1\}$ works exactly when both
$1+x$ and $1-x$ are squares, since their product is $1-x^2$.
Write $x=p/h$ in lowest terms. Then $h=k^2$, $h+p=r^2$,
$h-p=s^2$. The positive integers $r,s$ are coprime and odd, and
$((r+s)/2,(r-s)/2,k)$ is a primitive right triangle. Conversely the
classical primitive parametrization gives, for coprime $u>v>0$ of opposite
parity,

$$
k=u^2+v^2,\qquad x=4uv(u^2-v^2)/k^2,\qquad
q=(1+x)/(1-x)=r^2/s^2 .
$$

Thus [symmetric.py](symmetric.py) can exhaust every $k$ up to a chosen
cutoff, sort by $(h,p)$ and retain the first 1,000. The last retained value
is $11764680/39400729$. Here $1+q=2k^2/s^2$ is never square, so the
endpoint exception cannot occur. A zero in the last column of
[symmetric.csv](symmetric.csv) means that this computation leaves the case
open.
