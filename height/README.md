# Finite height search over the rationals

A rational number in lowest terms, written as `a/b` with `b > 0`, has height
`max(|a|, b)`. Throughout this directory the bounds are **inclusive**. Every
entry must be nonzero. We allow both signs, opposite numbers in one set,
and the square zero. Each row represents an unordered set.

## Results and scope

The search has two parts. It first lists every six-element set of height at
most 5,000 satisfying the fifteen pair conditions. For each of those sets it
then looks for a seventh entry of height at most 1,000,000,000,000.

**No such seventh entry was found.** A septuple, if one exists, must
have at least two entries of height above 5,000 or at least one entry
of height above 1,000,000,000,000.

| Set size | All signs | All positive |
|---:|---:|---:|
| 1 | 30,401,830 | 15,200,915 |
| 2 | 1,257,985,337 | 389,923,155 |
| 3 | 297,525,570 | 67,309,702 |
| 4 | 12,480,685 | 2,281,354 |
| 5 | 71,698 | 12,261 |
| 6 | 72 | 14 |
| 7 | 0 | 0 |

These are the counts at height at most 5,000. The [complete sextuple
list](census-5000.txt) consists of 36 pairs under simultaneous negation.
Up to that symmetry there are 14 sets of sign split 6+0, two of split
5+1, 14 of split 4+2 and six of split 3+3. None has an extension in
the [larger search](extensions-1e12.txt).

There is also a stronger intersection property inside the smaller
box. Of the 2,556 unordered pairs of distinct signed sextuples, 2,554
are disjoint. The other two intersect in a single entry, respectively
`56/45` and `−56/45`. Thus any fixed pair of entries belongs to at most
one such sextuple. In particular there is no seven-element set in this
box satisfying exactly 20 of the 21 conditions. Deleting either endpoint
of the failed pair would give two sextuples with five common members.

Of the 36 sign classes, 17 have neither four entries of height below 500
nor five below 2,000. These bases fall outside both small-subset hypotheses
of [rStation paper 9, Theorems 2 and 3](https://rstation.ai/problems/diophantine_septuple/papers/9).
This comparison concerns the scope of those two statements. It makes no
priority claim for individual sextuples or searches around them.

The conclusions here are computational and finite. The implementations are
C++17 and Python. No formal verification of these two programs is claimed.
A search at fixed height cannot decide whether a septuple of unrestricted
height exists.

## Reproduction

Run these commands from the `height` directory. They require a C++17
compiler, a 64-bit machine, and Python 3.10 or later. No third-party
libraries, downloads or random seeds are needed. The long C++ run stores
one chunk of edges at a time. At height 5,000 the arrays and a chunk of
260 million edges occupy about 1.3 GB in total. The recorded peak memory
footprint was 1.73 GB. Smaller chunks trade memory for repeated edge
generation.

```sh
python3 check.py
python3 extension_tests.py
python3 check.py --reference

# Full reruns. Keep the saved outputs intact for comparison.
c++ -std=c++17 -O3 search.cpp -o /tmp/diophantine-height
/tmp/diophantine-height 5000 6 260000000 > /tmp/height-replay.txt
diff -u census-5000.txt /tmp/height-replay.txt
python3 extend.py 1000000000000 > /tmp/extension-replay.txt
diff -u extensions-1e12.txt /tmp/extension-replay.txt
```

The C++ arguments are the height bound (1 to 7,000), the smallest size to
print individually (1 to 6, default 6) and the edge capacity per chunk.
The size bound on input is an implementation limit. A diagnostic on
stderr reports progress in CPU seconds. The command
`python3 check.py --replay` also compiles and repeats the full height-5,000 search.

## How every edge is generated

Take any compatible pair. Change both signs together and order the pair as
needed. Write it as `x = a/b`, `y = ±c/d`, with all four letters positive,
and take the nonnegative square root `t/q` of `1 + xy` in lowest terms.
Since `xy` is nonzero, `t ≠ q`. The case `(t,q) = (0,1)` gives exactly the
pairs with `xy = -1`.

Set `g = gcd(a,d)`, `h = gcd(c,b)` and write

```text
a = g z,   b = h u,   c = h v,   d = g w.
```

The original fractions were reduced, and the two cross cancellations
removed all common factors between `zv` and `uw`. Since
`gcd(t² − q², q²) = 1`, we must have

```text
q² = u w,       |t² − q²| = z v,       sign(y) = sign(t − q).
```

Every factor on the right is at most the height bound H. Consequently
`1 ≤ q ≤ H` and `0 ≤ t² ≤ H² + q²`. The program loops over these roots,
factors both integers, and recovers every possibility using

```text
1 ≤ g ≤ H/max(z,w),          1 ≤ h ≤ H/max(v,u),
gcd(g, u v) = 1,            gcd(h, g z w) = 1.
```

These gcd tests and `gcd(zv,uw) = 1` give two reduced fractions, with
exactly the prescribed cancellations. The ordering `(u,z,g) ≤ (w,v,h)`
is lexicographic. It chooses one ordering because exchanging the two
absolute values exchanges these triples. Equal absolute values must
have opposite signs to be distinct. Thus the algorithm produces exactly
one edge per orbit under simultaneous negation. There is no reliance on a
database of known tuples.

## Counting cliques and signs

Each absolute value has a fixed order key consisting of its degree and
a tie-breaking index. Orient each edge toward the larger key, retaining
the sign of the product. For an edge joining `x` to `−x`, use one entry
at the key of `|x|`. Each positive root `x` now has a list of signed
neighbors. Every positive root is represented because `−1/x` has the
same height and is always a neighbor.

Within a list, recursively choose a member and retain only earlier
members compatible with it. This visits every clique containing the
chosen root once within that list. Stop at seven entries. Root lists can
be processed in independent chunks since all other edges are retested
directly.

To recover the counts for all signs, consider the smallest absolute-value
key of a set. If that absolute value occurs with only one sign, just one
of the set and its negative has the positive root. Emit both. If the set
already contains the negative of the root, emit only the current set.
This handles sets that equal their own negatives, including the example
`{−1, −24/25, 24/25, 1}`. The positive column counts sets in which every
entry is positive.

For signed inputs `a/b` and `c/d`, the direct edge test is whether
`bd(bd + ac)` is an integer square. This follows by multiplying by the
square `(bd)²`. A table of residues modulo `64·3·5·7·11` rejects some
nonsquares. An initial square-root estimate is corrected in both
directions by integer comparisons, and acceptance requires exact equality.
For H at most 7,000 the integer tested is at most `2 H⁴ < 2⁵³`.
The factors, index and gcd arguments fit in signed 32 bits because their
magnitudes are at most `2 H²` apart from small loop increments. Only prime
factors up to H are stored in the 16-bit least-factor table. Larger primes
are represented by the unmarked entry and read as the original integer.

## Extending one sextuple

Here the seventh entry is `y = n/d` in lowest terms with `d > 0` and
height at most B. The six other entries are fixed. The second program
uses arbitrary-precision integers and can also test smaller bases.

### 1. Sieve denominator classes

Write `d = D m²` uniquely with D squarefree. For a prime p dividing d
let `e = v_p(d)`. If `s = v_p(x) < e` for one of the known entries,
then `v_p(1 + xy) = s − e < 0`, which must be even. At odd p the unit
parts of all such x have the same quadratic character. Indeed the
leading unit of the product with y must be a square modulo p, and y is
common to all entries. No constraint is imposed by this argument when
`s ≥ e`, which also preserves cases with `1 + xy = 0`.

These necessary tests can use a lower bound for e of the same parity,
because that only reduces the number of applicable entries. Each p in D
must occur in the numerator or denominator of the first known entry,
otherwise `s = 0` contradicts odd e. Test possible primes of D at e = 1
and enumerate all subsets of the survivors. For each D, sieve
`m ≤ floor(sqrt(B/D))`. Test primes dividing m at e = 2 if outside D
and at e = 3 if inside D.

### 2. Use a single square equation to enumerate numerators

For each prime p outside D occurring to an odd exponent in some known
denominator, p must divide n. Otherwise the product with that entry has
negative odd valuation, since `v_p(d)` is even. Let R be the product of
these distinct primes.

Choose any known entry `a/b` and write `bD = c r²` with c squarefree.
Then `1 + ay/b` is a square precisely when, for some integer `t ≥ 0`,

```text
a n = c (t² − r² m²).
```

Indeed `(bd + an)/(bd)` is a square if and only if `c(bd + an)` is
an integer square, forcing `bd + an = c t²`. Bounds on n come from
`−B ≤ n ≤ B` and every real inequality `1 + xy ≥ 0`. These give an
integer interval for t via the displayed equation. The pivot choice
only affects the speed of enumeration.

Since R divides n, the integer
`L = R |a| / gcd(R |a|, c)` divides `(t − rm)(t + rm)`.
For each exact prime power `p^k` in L, one factor therefore has valuation
at least `ceil(k/2)`. The smaller valuation is at most `v_p(2rm)` by
taking the difference. It follows that

```text
t ≡ ±rm mod p^max(ceil(k/2), k − v_p(2rm)).
```

This includes p = 2 and does not assume the factors are coprime.

### 3. Additional residues and final checks

For selected primes p not dividing a, L or m, put `z = t/m` modulo p.
For every known `u/v`, the following expression must be a square modulo p
(including zero).

```text
v D [v D + u c (z² − r²)/a].
```

To see this, divide the integer square test for `u/v` and `n/d` by
`m⁴` and substitute the pivot equation. The program tries all residues z.
The chosen primes and their order affect runtime only.

Combine the rules by the Chinese remainder theorem. For each prime
power dividing the reduced modulus from step 2, use the multipliers
`±r`. For the additional primes, use the surviving z. Multiplying each
combined residue by m gives all required t classes, even when m is not
invertible at a prime from step 2. Enumerate t in the interval, recover
n by exact division, and check reduction, nonzero value, distinctness
and all remaining square conditions. It suffices to do this for one of
each pair of opposite sextuples, since simultaneous negation preserves
every product and every height.

## Independent checks and references

- `check.py` compares the actual sets for H = 1, 2, 3, 5, 9, 12, 17 and
  25 with a direct search over all signed pairs using Python fractions.
  It also checks outputs with edge capacity 100 against the default
  capacity. The vertex count is cross-checked with Euler’s totient sum.
  The saved sextuples are individually verified, and every
  pair sharing five members is tested for a seventh compatible member.
  A positive control is the mixed-sign sextuple
  `{15/14, −16/21, 7/6, −1680/3481, −910/1083, 624/847}` in
  [Dujella’s survey, section 5.2](https://dujella.github.io/ratio.html).
- `check.py --reference` compares the published all-sign counts for sizes
  2 through 6 and positive counts for sizes 2 through 5 in all eight rows
  of [rStation paper 9, Table 1](https://rstation.ai/problems/diophantine_septuple/papers/9).
  Its strict threshold of 2,000 corresponds to H = 1,999 here. That paper
  also reports far stronger bounds for the seventh entry of its selected
  sextuples using a logarithmic height convention. Our second search uses
  ordinary numerator and denominator bounds throughout.
- `extension_tests.py` compares 57 small bases with a direct scan of all
  signed rationals up to height 60. It checks both extensions of the
  [Gibbs quintuple listed by Dujella, section 5.2](https://dujella.github.io/ratio.html)
  at the exact boundary of 38,269. A second control from the same
  source is Rathbun’s extension `−271859133/782320900`. The test finds
  it at height 782,320,900 and excludes it one step below.
  The script also removes each entry in
  turn from every saved sextuple up to sign and recovers it from the other
  five entries.
