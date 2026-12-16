# A local obstruction for every cyclic line in the four-torsion

**Mikita Aharodni**

15 December 2026 · Research note for technical review

Use the S3457 Jacobian and the seven two-Selmer generators of the earlier descent. Write $T_1,\ldots,T_4$ for the branch-point basis of $J[2]$. All spaces and pairings of order two below are written additively. For any number field $L$ consider any cyclic subgroup $C$ of $J[4]$ stable under $G_L$, and any $z\in H^1(L,C)$. Let $B$ be the sum of all images of such classes under coefficient inclusion, corestriction to $\mathbb Q$, then doubling to $H^1(\mathbb Q,J[2])$.

**Proposition.** $B\cap\mathrm{Sel}_2(J)=0$.

**Proof.** Only subgroups of order four contribute. Fix a generator $P$ of $C$, put $T=2P$, and let $\chi$ be the sign character of the action on $P$. Then $\sigma P-P=\chi(\sigma)T$. Write $e_j(T)\in\mathbb F_2$ for the Weil exponent against $T_j$ and $\delta_j(T)$ for the corresponding coordinate of the Kummer class. Consequently $\delta_j(T)|_L=e_j(T)\chi$ for every $j$.

The mod-two image $x$ of $z$ is a quadratic character of $G_L$. Lifting $x$ to the integers 0 and 1 and taking its coboundary in $\mathbb Z/4(\chi)$ shows that the obstruction class is $x\cup x+\chi\cup x$. It is zero since $z$ exists. The identity $(x,x)=(x,-1)$ therefore gives
$$
 x\cup (\chi+[-1])=0.
$$
Define $r_j(T)=\delta_j(T)+e_j(T)[-1]$. Thus $x\cup\operatorname{res} r_j(T)=0$ for all $j$. By corestriction and the projection formula the rational square class $n=N_{L/\mathbb Q}(x)$ pairs trivially with every $r_j(T)$ at every place. The contribution to $B$ is $Tn$. This argument includes cyclotomic lines and arbitrary other actions by signs. It does not impose local solubility on the individual classes.

At each odd prime $p$, encode a square class by the two bits (nonsquare unit, valuation parity), in that order from the low bit. Use the same convention in each of the four torsion-basis coefficients of a local cocycle, packing the first coefficient in bits 0 and 1. Take the dot product over $\mathbb F_2$ with the following masks.

| $p$ | local mask | row on the seven Selmer generators |
|---:|---:|---:|
|5|42|108|
|53|5|10|
|67|32|63|
|71|40|27|
|101|8|87|
|107|2|99|
|113|2|9|

For every nonzero $T$ and each of the four possible local classes $n$, if all Hilbert symbols $(n,r_j(T))_p$ are trivial, the indicated dot product with $Tn$ vanishes. The check uses the Weil matrix, zero on the diagonal and one elsewhere, to convert Kummer evaluations to coefficients. The last column has binary rank seven. This proves the proposition.

Run `python3 -B cyclic_check.py /path/to/diophantine-septuple` with the original certificate tree. The program also derives the torsion rows from the quintic roots. It takes the complete seven-generator description of the two-Selmer group as input.

**Scope.** Balancing $\langle b,e_1\rangle=\langle 2b,a_1\rangle$ for $2a_1=e_1$ suggests representing a four-Selmer argument using cyclic lines. The proposition precludes this for a class with nonzero two-Selmer image. It does not address decompositions via noncyclic modules, or the possibility that the desired Tate–Shafarevich class vanishes. It gives no value of the next pairing.

AI tools assisted with the proof and its arithmetic checks. This note has not undergone external peer review.
