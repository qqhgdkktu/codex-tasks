# A quartet and quintuple restriction on marked triples

Let $T$ be a triple and $X$ the remaining entries. Count the regular four-element sets $T\cup\{x\}$, $x\in X$, and the regular five-element sets $T\cup\{x,y\}$, $x,y\in X$, $x\ne y$. Denote these counts by $q$ and $r$. The condition examined here is $q=0$, $r\le1$. The strict variant requires $q=r=0$. These computations neither prove that every septuple admits such a triple nor decide the existence of a septuple.

## Calibration

We considered each of the ten triples avoiding both endpoints of the failed pair in each of the 92 rows of the [rStation 155 supplement](https://rstation.ai/problems/diophantine_septuple/papers/155). Regularity was evaluated on all indicated subsets, including those containing the failure. The symmetric polynomial tests agree with the formulas obtained by writing $T=(a,b,c)$, $d=a+b+c+2abc$, $p=4(1+ab)(1+ac)(1+bc)$ and checking
$$
 (d-x)^2=p,\qquad (d-x-y+abcxy)^2=p(1+xy).
$$

| Count $q$ | $r=0$ | $r=1$ | $r=2$ |
|---|---:|---:|---:|
| 0 | 151 | 409 | 130 |
| 1 | 92 | 111 | 6 |
| 2 | 17 | 4 | 0 |

All 92 rows satisfy the proposed condition in at least two markings, with 560 qualifying markings in total. Exactly 80 rows satisfy the strict variant, with 151 qualifying markings. The exceptions to the strict variant are AS003, AS011, AS021, AS025, AS031, AS042, AS044, AS051, AS058, AS080, AS087 and AS089. These are almost septuples, so they cannot refute a statement restricted to genuine septuples.

For each qualifying marking we examined the three choices of anchors from $T$, using the slope parameter of the accompanying search. The largest of the row minima is 67,056 at AS002, order 135. The strict variant reaches 652,511 at AS026, order 571, over its 80 rows. AS086 admits all ten markings, six strictly. Marking 123 has $r=1$.

At the common slope bound 67,056, taking a minimizing admissible chart on each row gives 5,482 direct extenders, including each target four-set. This selection uses the targets. Adding the combinations of norm at most three on $P,S$ and the twelve least-height direct extenders (or all when fewer), then removing regular quartets, leaves 50,261 vertices, 32,847 edges, 184 triangles and 92 induced copies of $K_4$ minus one edge. Each recovers the originating row. No $K_4$ occurs. Fifteen of the chosen markings are strict.

In the earlier signed-sum experiment at slope bound 176, 1,680 of 2,760 charts qualify. Of these, 161 reproduce their own target, covering 49 rows. On 89 charts covering 34 rows every target admits a representation avoiding all four targets as summands. Only AS086/123 does this with the entire seed set disjoint from the target. For the strict variant the corresponding numbers are 453 qualifying charts, 47 recoveries across 25 rows, 26 clean recoveries across 15 rows, and no disjoint recovery.

## Additional searches

For the [4,388 sextuple census](https://rstation.ai/problems/diophantine_septuple/papers/191) use $|X|=3$. This test applies a necessary restriction to a prospective completion of that marking. Among 87,760 marked triples, 49,080 have $q=0$ and $r\le1$. Excluding all triples of the 92 rows up to global sign leaves 47,805. Removing every triple used as the lowest-height triple of any census row leaves 46,259. Each has maximum entry height at least 100. Deduplication up to global sign leaves 46,256 triples from 4,302 census rows. Ties are settled by least total regular-quintuple count, least local count, row number, then index string.

For each such $T$, keep the three known extensions. Add all other extenders found by the quartic chart search with each pair of anchors and slope height at most 256. Include combinations of coefficient norm at most three on $P,S$, the three known extension points and at most two least-height additional points, breaking ties by value. As in the other searches, the sum of coefficients away from $S$ must be odd. Check all three square conditions directly, remove every regular quartet, compute the compatibility graph and enumerate every pair of triangles sharing an edge. Count multiplicities across graphs. This restricts the coefficients, the chart search and the sampled triples. There is no asserted global height bound.

The 86,936 supplementary direct extenders and the group search give 3,316,426 retained vertices in total. Of 139,692,937 pairs, 1,772,765 are edges. Eight radicands on the links to the base triple and three on edges between extenders are zero. The 46,263 triangles include the 46,256 starting triangles. All seven additional triangles yield sextuples in the comparison data. Exactly 46,257 triangles meet the local quintuple count, 11,803 strictly. No two triangles share an edge. There is no new almost septuple or septuple in these graphs.

### Further directions on the curve

The 961 selected markings whose source sextuple has no regular quintuple were also tested at coefficient norm at most five. In 816 cases reduction modulo good primes proves independence modulo torsion of $P,S$ and the three known points. In 310 cases one more independent direction and in 127 cases two more independent directions were certified. These are lower bounds. The stored rational points and reduction primes allow replay without relying on PARI's ranks. The search used twice each new generator, with the original parity condition applying to $P$ and the three known points. After excluding regular quartets, the 961 graphs contain 715,154 vertices, 321,498 outside the initial rational span. Their 374,214,992 candidate pairs give 362,349 edges and precisely the 961 starting triangles.

For the 11,803 selected markings with no regular quintuple through $T$, we additionally tested points $R$ with $2R=W$. Here $W$ is the identity, $S$, or $A\pm B+\epsilon S$, where $A,B$ are distinct among $P$ and the three known points and $\epsilon\in\{-1,0,1\}$. This gives 37 signed expressions besides the identity, up to simultaneous sign. For finite $W=(x,y)$ write $r_i^2=x+d_i$, where $d_i$ are $ab,bc,ca$. We tested
$$
 x(R)=x+r_1r_2+r_1r_3+r_2r_3
$$
for all relative signs, and also the torsion abscissae $-d_i$. All accepted points were checked by doubling and by the three individual square tests. A separate control doubled each withheld endpoint in the bank and compared abscissae directly. Exactly 42 of 1,840 removals are recovered by this rule, including the two that require division by two in the earlier subgroup classification.

Adjoining the admissible half-points to the norm-three graph on the five visible generators alone adds 22 vertices across 14 markings. This comparison does not include the separate chart augmentation. The resulting graphs have 694,064 vertices, 20,229,662 pairs, 180,030 edges and 11,807 triangles. The four additional triangles all have two regular quintuples through $T$ and are among the earlier hits. No two triangles share an edge. Counts across the different runs overlap and must not be added as distinct candidates.

## Reproduction

Run these commands from this directory. `DATA` denotes a directory containing the byte-preserved supplements renamed `bank.csv` and `census.csv`, as described in the parent directory. `SAGE_PY` is the Sage Python executable with gmpy2 and cypari2. The searches use the curve arithmetic of the parent directory. Keep assertions enabled.

```sh
python3 calibration.py "$DATA/bank.csv"
python3 signed_overlap.py ../signed-sizes.csv
"$SAGE_PY" tight.py "$DATA" 67056
"$SAGE_PY" target.py "$DATA" 256 46256 all
python3 audit.py "$DATA"
"$SAGE_PY" extra.py "$DATA"
python3 check_extra.py "$DATA"
"$SAGE_PY" halves.py "$DATA"
python3 check_halves.py "$DATA"
```

The standard-library audit of the bank compares two polynomial evaluations. The census audit independently reconstructs input selection, checks every reported additional triangle and verifies the counts against the logs. The extra-direction audit recomputes reduction certificates from the stored rational points. It does not assume that a basis returned by an elliptic-curve package is complete. The halving control uses direct doubling. Reproducing the graphs themselves requires the search commands. The finite computations do not bound all rational points, and no Lean verification is asserted here.
