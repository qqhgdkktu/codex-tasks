# Square classes of the normalized S3457 projectors

**Mikita Aharodni**

*15 December 2026 · Research note for technical review*

## 1. Data and statement

Use the seven marked fields and notation of the detection criterion, with $G=\operatorname{Gal}(E/K)$ and $S$ the same 180 rational primes. The input file `chi-m.json` contains tuples $(p,t,r,x)$. The pair $(p,t)$ specifies a split place of $K$. Write $r=(r_0,r_1,r_2,r_3)$ for the chosen roots of the four radicands. For each of four labels $i$, bit $s$ of $x_i$ records the nonsquare sign at the embedding sending $\sqrt{a_j}$ to $(-1)^{s_j}r_j$. Adding the constant one to all sixteen bits in a group does not change any comparison.

Write $e_M=\prod_{j\in M}\sqrt{a_j}$ and $\rho_M=e_M^2$. The file for $(m,i)$ contains entries $(M,N,A,B,C,D)$ defining

$$
 f=A+B e_M+(C+D e_M)e_N,\qquad a_{mi}=\prod f.
$$

Here $M\ne0$, $N\ne M$ and $A,B,C,D\in K$ are pairs of rational numbers. The case $N=0$ has $C=D=0$. There are 614 factors with $N\ne0$ and 279 with $N=0$.

**Proposition.** Every $a_{mi}$ has even valuation away from $S$. Its characters agree with the given entries on all 8,936 groups, modulo the simultaneous flip. For each label, any two such representatives differ by a class coming from $K$.

**Proof.** The checker verifies the rank conditions of the detection criterion on the actual places retained in the input, including replacements for unusable places. It checks the specified roots and every one of the 134,040 relative signs by reduction of exact coefficients. Where the numerator of a factor vanishes modulo $p$, it lifts the indicated roots and reads the first nonzero digit. The denominator contributes the same character throughout the group.

For the support assertion take $a=\rho_M$, $b=\rho_N$, $X=A+B\sqrt a$, $Y=C+D\sqrt a$ and $L=X^2-bY^2$. Ignore primes over $S$. For $z=u+v\sqrt a$ put $P(z)=(u)+(v)\sqrt{(a)}$. At a prime of $K$ the valuations of $P(z)$ and of the principal ideal of $N_{K(\sqrt a)/K}z$ give the minimum and sum of the two local valuations, counting the two conjugate embeddings also at an inert prime. A linear factor is checked by testing these ideals for $z=X$.

For a factor with $N\ne0$ the two ideals for $z=L$ are squares. In addition the following ideals are squares, where the symbol $\mathcal N$ denotes the same quadratic norm.

$$
 P(X)+\sqrt{(b)}P(Y),\qquad
 (\mathcal N X)+(b\mathcal N Y)+(AC-aBD)\sqrt{(b)}.
$$

These give the minimum and sum of the two valuations of $(X)+(Y)\sqrt{(b)}$ over the two local embeddings. For the sum take both diagonal and both cross products. When a cross product is strictly smaller than both diagonals in valuation, its conjugate has strictly larger valuation, so their half-sum suffices. Otherwise one diagonal attains the minimum. Thus the two valuations of the ideal are both even. They give the minima for $X\pm Y\sqrt b$, while the valuations of $L$ give their sums. Since 2 is a unit the same reasoning proves even valuation for $f$. All relevant radical extensions are unramified at these places.

If $z$ is the quotient of two representatives with the stated properties, then $\sigma(z)/z$ has trivial character on all the retained places above each split place for every $\sigma\in G$. Detection gives $[z]\in M_E^G$, which is the image of $M_K$. ∎

## 2. Finding the factors

At a split place, a factor in $K(e_M)$ contributes an affine binary function of the sign mask. Its linear coefficient along $s\mapsto M\cdot s$ is the nonsquare bit of its quadratic norm. A factor in $K(e_M,e_N)$ contributes a binary polynomial of degree at most two. The coefficient of $(M\cdot s)(N\cdot s)$ is the nonsquare bit of its norm to $K$, since the four evaluations occur once each. Its six quadratic coefficients in the original coordinates are therefore that bit times $M_rN_j+M_jN_r$ for $r<j$.

The search first fits the six quadratic coefficients using classes of $K$ represented simultaneously by both binary norm forms for $a=\rho_M$ and $b=\rho_N$. For a common value $t=x^2-ay^2=p^2-bq^2$ the element $x+y\sqrt a+p+q\sqrt b$ has norm $2(x+p)(x+y\sqrt a)$ over $K(\sqrt a)$ and hence norm class $[t]$ over $K$. Multiplication by factors from the quadratic subfields of this biquadratic extension preserves its norm class to $K$. Such factors repair the parity of the valuations. The search then fits the remaining linear coefficients using quadratic norms, with a final multiplication in $K$ for their parity correction. The retained coefficients make the proof independent of the search.

## 3. Direct comparison with the projector construction

For the first projector put $\mathrm{iw}(M)=1/w(M)$ with $w(0)=1$. Denote the signed geometric factors of the direct projection by $C_N$. A change of signs of the four eigenvalues by the mask $B$ gives

$$
 \mathrm{iw}_s(M)=(-1)^{B\cdot M}\mathrm{iw}_0(M),\qquad
 C_{s,N}=C_{0,N\oplus B}/C_{0,B}.
$$

The latter equality follows by composing commuting semilinear involutions. Thus $S_s(v_s)=S_0(v_0)/C_{0,B}$ for $S_s(v)=\sum_M v(M)\mathrm{iw}_s(M)$. On the other hand $S_s(1)$ is the signed sum of the original inverse weights. The marked constant $\gamma_{i,s}$ uses $P_s1$ at the fixed marked point, and the geometric factor there is a square since the half has Mumford polynomial $(X-x_0)^2$. Write $d_s=h_s t_{i,s}^2$ in the tangent identity, and put $\eta_s=(P_s v_s)(0)/(P_s1)(0)$. For the next geometric coordinate the transition is

$$
 \frac{Z_{i,s}}{Z_{i,0}}=
 \frac{d_0\eta_0\sqrt{\gamma_{i,0}}}{d_s\eta_s\sqrt{\gamma_{i,s}}}.
$$

In the second projector write $F$ for arithmetic Frobenius, $B$ for its eigenvalue signs and $T$ for its signs on the auxiliary radicals. The eigenvector recurrence gives
$F(\mathrm{iw}(M))=(-1)^{B\cdot M}\mathrm{iw}(M\oplus T)/\mathrm{iw}(T)$.
Consequently the multiplier on the projected line is
$n_F=C_B F(w(T))=(-1)^{B\cdot T} C_B\mathrm{iw}(T)$.
For the unscaled line value $g_0$, including the chosen vertical correction, the character of the descended value is $g_0^{(p-1)/2}/n_F$. Indeed a descending scalar $b$ with $F(b)=b/n_F$ gives the field element $g_0 b^2$ and $b^{p-1}=1/n_F$.

The separate direct calculation evaluates all sixteen $C_N$ in the polynomial algebra of each Mumford divisor, applies the four projectors in reverse order, and computes the trace as
$H\sum_M\kappa(M)(Pv)(M)(Pv)(15\oplus M)$
times the chosen vertical correction. This avoids evaluating the inverse weights and the Frobenius multiplier.

## 4. Reproduction and scope

With `ROOT` pointing to the project task directory, `SIGNS` containing the seven input character files, and `FACTORS` containing the 28 representative files, run the following check using Python with gmpy2.

~~~sh
python3 -B check_classes.py "$ROOT" "$SIGNS" "$FACTORS"
~~~

The following commands use the Python interpreter distributed with SageMath. The first takes two points above the first retained place of each mask. The second runs the direct calculation at all retained places. Both use the previously checked model and projector files.

~~~sh
python3 -I -B audit_signs.py "$ROOT" "$SIGNS"
python3 -I -B audit_full.py "$ROOT" "$SIGNS"
~~~

The calculation compares the specified masks and character groups. Passing from these data to a pairing also uses the geometry of the common torsor, compatibility of local evaluations and the full local sum. AI tools assisted with the calculation and exposition. There is no full Lean formalization or external peer review of this note.
