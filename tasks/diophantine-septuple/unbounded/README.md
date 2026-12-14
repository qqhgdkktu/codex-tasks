# Local and global obstructions to extending rational Diophantine sextuples

**Mikita Aharodni** · 13 December 2026 · Research note for technical review

Can a rational Diophantine sextuple be extended by a seventh nonzero rational? We exclude all such extensions of 66 fixed sextuples. **S3457 remains open.** The calculations also give restrictions on its seventh entry that hold independently of any search bound. They do not decide the general [rational Diophantine septuple problem](https://epoch.ai/frontiermath/open-problems/diophantine-septuple).

[Preprint](extensions.pdf) · [LaTeX source](extensions.tex) · [Results and exact inputs](results.csv) · [По-русски](RESULT-RU.md)

## Statements and scope

For six distinct nonzero rationals with all fifteen values of 1 + ab rational squares, we consider the six further equations 1 + ax = y², one for each entry a. Both signs and a square root of zero are allowed. A seventh entry must be nonzero and distinct from the original entries. For the 66 exclusions we rule out even a nonzero common solution without the distinctness restriction.

- **S3457, Theorem 1.** If x = N/d in lowest terms with d positive is a nonzero common solution, then |N| > 10^(4 × 10^1438) and 168838788833 divides N. Some prime q ≥ 41, other than 59, 73 or 239, has odd valuation in |N|. The prime condition excludes 65,536 signed square classes at every height. Infinitely many classes remain.
- **Table 1, Theorem 2.** A single residue class and a rank-one Jacobian exclude 65 fixed sextuples. Nine upper bounds follow from two-descent alone. The other 56 use the Cassels–Tate pairing. Ten of the 65 have three regular five-subsets, as does S3457.
- **An infinite family, Theorem 3.** For all odd orbit indices with absolute value at least three, |N| > 10^(10^142). The fixed cases S3597 and S3457 occur at indices 3 and 5. The theorem is a lower bound.
- **Omissions, Theorem 4.** In the census of 4,388 sextuples, the 26,326 choices of an omitted entry giving a nonbranch second point all have a five-factor Jacobian of rank at least two. This explains why dropping one equation does not give a rank-one argument for S3457. These 26,326 tests do not count as exclusions.
- **S4133, Theorem 5.** The exceptional sextuple contains a pair of product −1. Omitting its negative member gives a five-factor Jacobian of rank one. The two possible residues modulo 139 are settled by transversality at zero and by reduction modulo 127 for the other residue. This yields the 66th exclusion.

The rank of the three-anchor elliptic curve in Theorem 1 is one. The rank of the six-factor genus-two Jacobian for S3457 lies between one and three. The two calculations concern different abelian varieties. At 37 the second component of the formal direction of 52 times the base class is 36. A rank-one upper bound for this Jacobian would suffice. The computed pairing is trivial, so this step is missing.

## Reproducing the calculations

Unpack the archive in a fresh directory. Use Python 3, SageMath 10.10 with cypari2 and PARI/GP 2.17.4, and Lean 4.36.0. The Lean files import only Std. Keep assertions enabled. The offline checks do not install packages or use a network connection.

```sh
shasum -a 256 -c SHA256SUMS
sh verify.sh
```

The script uses `sage -python` and `lean` by default. To specify a Sage-enabled Python executable and a separate Lean binary, set `SAGE_PYTHON` and `LEAN` to their paths. The optional first argument to `verify.sh` selects a log directory. Compare its contents with [the recorded run](logs/summary.log). For the two height bounds alone, ordinary Python suffices.

```sh
python3 elliptic/verify.py
python3 elliptic/verify_uniform.py
```

For the labels, orbit counts and all of Theorem 4 use either of the following commands. The first takes the original unmodified CSV from the supplement to [paper 191, version 2](https://rstation.ai/problems/diophantine_septuple/papers/191). The second downloads the supplement with curl and reads only that CSV. The input digest is checked in both cases. The offline script already checks the 396 omissions from the 66 six-factor inputs and uses a separate finite-group test for the six omissions from S3457.

```sh
python3 catalogue.py /path/to/sextuples.csv
python3 catalogue.py --download
```

The [catalogue log](logs/catalogue.log) reports 1,044 orbit records on 733 anchor triples. In 80 of these triples the elliptic rank is at least two. The other 653 are unclassified by this test. The complete census is external to this archive. There is no claim of an exhaustive classification of sextuples.

## Evidence and computational dependencies

- [Index](results.csv) lists the exact fractions in census order. The rank columns refer to the indicated Jacobian, with five factors only for S4133. [Manifest](genus2/manifest.csv) identifies the pairing files and permutations for Table 1 and S3457. [Polynomial certificates](genus2/jets.json) record coefficients in ascending order.
- [Elliptic sieve](elliptic/verify.py) reconstructs the group and the fixed sieve. [Uniform sieve](elliptic/verify_uniform.py) checks all odd indices. No sampling of the index is used.
- [Hilbert symbols](twists/hilbert.py) give the bound zero on 65,505 twists. PARI recomputes 496,740 individual symbols. For 31 further curves the two models use the same PARI rank algorithm. These cases depend on its correctness.
- [Jacobian verification](genus2/check.py) reconstructs descent bounds and checks the pairing independently of its generator. The [S4133 calculation](genus2/antipodal.py) has a different basis. [Padé interpolation](genus2/antipodal_pade.py) checks the finite orders without the Jacobian group law. [Omission certificates](genus2/omissions.csv) record two direction vectors and their determinant.
- [Lean](formal/Seventh.lean) checks eleven statements for the transfers and the S3457 disk. [Disks](formal/Disks.lean) checks 66 residue tables. [Antipodal](formal/Antipodal.lean) adds eight statements on the residues, the polynomial calculation and the last divisibility argument. The [axiom audit](formal/audit.py) checks all 85 declarations. Eleven use no axioms. The union of the axiom lists is `propext`, `Classical.choice`, `Quot.sound`. This is a partial formalization. Lean does not prove the rank bounds, group orders, formal group lemmas, height sieves or complete theorems.

To regenerate example pairing certificates, give each invocation a new output directory. Certificate generation uses Sage's Python with cypari2, mpmath and SymPy. Verification uses the supplied certificates directly. The upstream generator's status alone is not used as a proof.

```sh
sage -python genus2/generator/rebuild.py S3457 fresh-3457
sage -python genus2/generator/rebuild.py S3348 fresh-3348
sage -python genus2/generator/rebuild_antipodal.py fresh-4133
python3 genus2/rebuild_jets.py
tectonic extensions.tex
```

## Sources and attribution

The statement follows [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf). The orbit calculation uses [Dujella, Kazalicki, Mikić and Szikszai](https://doi.org/10.1093/imrn/rnv376) and [the translation identity](https://rstation.ai/problems/diophantine_septuple/papers/40). See also the [antipodal construction](https://rstation.ai/problems/diophantine_septuple/papers/75) and [rank barriers for a different omission](https://rstation.ai/problems/diophantine_septuple/papers/76).

The fixed list includes previously studied cases. Compare [paper 109](https://rstation.ai/problems/diophantine_septuple/papers/109) and [paper 110](https://rstation.ai/problems/diophantine_septuple/papers/110). The number 66 counts complete exclusions verified here. No priority claim is made.

The pairing argument uses [Fisher and Yan](https://arxiv.org/abs/2306.06011) and [Yan](https://arxiv.org/abs/2109.08258). The [generator](genus2/generator/rebuild.py) adapts the MIT-licensed [rStation package, post 225](https://rstation.ai/r/diophantine_septuple/posts/225), revision 7. Changes include working precision and PARI routines for factorization, splitting a quadratic form and Gram reduction. The original [license](genus2/generator/vendor/LICENSE) and [third-party notices](genus2/generator/vendor/THIRD_PARTY.md) are retained.

AI tools assisted in the mathematics, programming, checks and writing. The note has not undergone external peer review.
