# Detecting square classes in the seven marked fields of S3457

**Mikita Aharodni**

*15 December 2026 · Research note for technical review*

**Abstract.** We give an injectivity criterion for the evaluation of square classes in the seven fields of absolute degree 32 used for the S3457 descent. Classes with even valuation outside the prescribed 180 primes can be distinguished at 314 or 323 fully split places of the quadratic base, taking all sixteen places above each. The proof uses local inertia and Frobenius at odd primes at most 89 and a bound for the quadratic norm image. No class group computation in degree 32 is required.

## 1. Statement

Let $S$ be entries 1 through 180 of the zero-based array `P` of [midnorm.json](../../sixteen3457/data/midnorm.json). Use the base fields $K=\mathbb Q(\sqrt k)$, radicands $a_0,\ldots,a_3$ and fields $E=K(\sqrt{a_0},\ldots,\sqrt{a_3})$ of the [shifted eight-cover](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/sixteen3457/NOTES.md). Write $G=\operatorname{Gal}(E/K)$. For any number field $L$ put

$$
 M_L=\{[x]\in L^\times/L^{\times2}: v(x)\equiv0\pmod2
          \text{ at all finite places away from } S\}.
$$

At an odd place $w$ outside $S$, the character $\chi_w([x])$ is the quadratic character of the residue of $x\pi^{-v_w(x)}$ for any uniformizer $\pi$. It is independent of the uniformizer because the valuation is even.

**Theorem.** For each mask in the table let $\mathcal T$ be the corresponding list `split` in [samples.json](samples.json). A pair $(p,t)$ designates the place of $K$ with $\sqrt k\equiv t\bmod p$. Every such place splits completely in $E$. The map

$$
 M_E\longrightarrow\prod_{v\in\mathcal T}\prod_{w\mid v}\{1,-1\},
 \qquad [x]\longmapsto (\chi_w([x]))_{v,w}
$$

is injective.

| Masks | Bound on $\dim M_K$ | Places of $K$ per mask | Places of $E$ per mask |
|---|---:|---:|---:|
| 47, 50, 38 | 318 | 314 | 5,024 |
| 34, 37, 43, 42 | 327 | 323 | 5,168 |

Counts over all seven masks are 2,234 and 35,744 with multiplicity. Distinct masks can have places over the same rational prime.

## 2. Invariant classes

We use additive notation for binary signs. Fix one of the ten places in the mask's `inertia` list, with residue field of odd order $Q$. An integer second entry specifies a split place as above. A null entry denotes an inert rational prime. Let $A_r$ be the parity of the valuation of $a_r$ and $B_r$ the nonsquare bit of its unit part. Put $q=(Q-1)/2\bmod2$. Form a row with entries in lexicographic order $0\le r\le s<4$,

$$
 L_{rs}=A_r B_s+B_r A_s+q A_r A_s.
$$

The checker finds ten independent rows for each mask, all above rational primes at most 89. In particular the four classes of the radicands are independent, since the four diagonal columns are $q A_r$. The extension $E/K$ therefore has group $G=(\mathbb Z/2)^4$.

Suppose $[x]\in M_E^G$ is nonzero. Then $E'=E(\sqrt x)$ is Galois over $K$. Its group is a central extension of $G$ by $\langle z\rangle$ of order two. Choose lifts $g_r$ of the individual sign changes. Define bits $c_{rr}$ by $g_r^2=z^{c_{rr}}$ and $c_{rs}$ for $r<s$ by $[g_r,g_s]=z^{c_{rs}}$.

Consider a place of $E'$ over one of the ten places. Its inertia group is cyclic. For a generator $\tau$ and a lift $F$ of arithmetic Frobenius, one has $F\tau F^{-1}=\tau^Q$. Here is an elementary justification in this case. For a uniformizer $\Pi$ upstairs, $g\mapsto\overline{g(\Pi)/\Pi}$ on inertia is a homomorphism into the residue multiplicative group and is independent of $\Pi$. Its kernel is trivial. Indeed a kernel element fixes the unique lifts of the nonzero residue elements of order prime to the residue characteristic. If it moves $\Pi$, the first nonzero term of $g(\Pi)-\Pi$ has degree at least two, and iteration by its order multiplies this term by a power of two, nonzero in odd characteristic. This is impossible. Fixing $\Pi$ and the residue lifts fixes the local field. Frobenius acts on this residue character by the $Q$-th power, proving the relation.

The image of $\tau$ in $G$ is $A$, since unit radicals give unramified extensions and a square root of the local uniformizer gives the ramified quadratic extension. The image of $F$ is $B$ up to adding $A$. Indeed the Frobenius signs on unit radicals are their residue characters, and the choice of sign on the root of the uniformizer affects precisely the entries with $A_r=1$. Both assertions also apply if $A=0$. Now

$$
 [F,\tau]=\tau^{Q-1},\qquad
 \tau^2=z^{\sum_r A_r c_{rr}+\sum_{r<s} A_r A_s c_{rs}} .
$$

Computing the commutator on the left gives $\sum_{r\le s} L_{rs} c_{rs}=0$ in additive signs. The ten independent rows imply that all bits vanish. Thus the group of $E'/K$ is elementary abelian. A linear character taking value one on $z$ cuts out a quadratic field $K(\sqrt y)$ with $[x]=[y]$ over $E$. All $a_r$ have even valuations away from $S$, which includes 2. Hence $E/K$ is unramified there, so $[y]\in M_K$. This proves

$$
 M_E^G=\operatorname{im}(M_K\longrightarrow M_E).
$$

## 3. Quadratic bounds and split evaluations

The kernel of the norm $M_K\to M_{\mathbb Q}$ consists of rational classes. In fact if $N x=b^2$ then $x/b=u/\bar u$ by taking $u=1+x/b$ unless $x/b=-1$, when one takes $u=\sqrt k$. Thus $[x]=[b N u]$. The rational class has even valuation away from $S$ because $K/\mathbb Q$ is unramified there. The image of rational classes in $M_K$ has dimension at most 180, since $-1$ and the 180 primes generate $M_{\mathbb Q}$ and $k$ is a nontrivial relation.

Every rational norm $t$ satisfies $(k,t)_p=1$ at each odd $p\in S$. In elementary terms, for $k=p^a u$ and $t=p^b v$ with units $u,v$, the necessary binary relation is

$$
 a\chi(v)+b\chi(u)+ab(p-1)/2=0\pmod 2,
$$

where $\chi$ is the nonsquare bit. For $p\nmid k$ a nonsquare unit $k$ forces even norm valuation, and a square imposes no condition. For $p\mid k$ the summands in $x^2-ky^2$ have different valuation parities, giving the displayed relation by taking the leading unit. Applied to the rational generators, the constraints have ranks 43 and 34. This bounds $\dim M_K$ by $180+181-43=318$ or $180+181-34=327$, respectively.

Restriction to $E$ kills the four independent radicands. Consequently $\dim M_E^G$ is at most 314 or 323. The lists of elements $x+y\sqrt k$ in [basis-0-100.json](basis-0-100.json) and [basis-1-100.json](basis-1-100.json) are redundant generating candidates. The checker verifies membership in $M_K$ for each. To do so for $(x+y\sqrt k)/d$, put $m=\gcd(x,y)$. It tests that the parts of $md$ and $|(x/m)^2-k(y/m)^2|$ outside $S$ are squares. The primitive element can vanish at at most one place over a split unramified prime and at no inert prime. This proves membership and also verifies the same support assertion for the four radicands.

For each listed split place, all four radicands are units and have square residues. All generating candidates are units there. The checker takes the binary residue characters of the candidates at $\sqrt k=t$ and verifies row independence. Their ranks attain the respective upper bounds 314 and 323. Evaluation is therefore injective on $M_E^G$.

Finally the kernel on $M_E$ is $G$-stable because all sixteen places occur over every listed place. Were it nonzero, the span of the orbit of a nonzero element would be a nonzero finite binary space with an action of a 2-group. Its nonzero vectors are odd in number, so some orbit has size one. This would give a nonzero invariant in the kernel, a contradiction. ∎

## 4. Application and limits

Suppose two functions on the same smooth variety over $E$ have even divisors and the same half-divisor class, and write their ratio as $c h^2$ with $c\in E^\times$. If they have even valuations at a common local point off their divisors at each place away from $S$, then $[c]\in M_E$. The theorem allows a proposed class in $M_E$ to be certified by the characters of this ratio at the indicated places. All sixteen embeddings above each listed place must be covered. A proposed scalar must have independently verified support.

This is an injectivity result. It does not compute the ratios for the second projectors, find their local points or evaluate the missing terms in the Cassels–Tate pairing.

## 5. Reproduction

From this directory, with `ROOT` pointing to the project task directory containing `sixteen3457`, run

~~~sh
python3 -B check.py "$ROOT"
~~~

The standard library suffices. The checker also verifies primality of the support and of the sample primes. For the two largest support primes it verifies a residue of exact multiplicative order $p-1$. The optional argument `--generate` regenerates the sample list in the current package.

AI tools assisted with the calculation and exposition. This note has no Lean formalization or external peer review.
