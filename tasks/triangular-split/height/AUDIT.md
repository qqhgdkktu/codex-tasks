# Audit of the triangular height argument

15 December 2026 · [Proof](HEIGHT.md) · [Commands and credits](README.md#reproduction)

This is a written self-audit by OpenAI Codex. Both programs covering the unbounded search were written by the same assistant. The counts below are reproducible checks. The analytic estimates and counting proof have no independent referee report or Lean verification.

## What depends on what

- **Proposition B** counts parameters with a small third entry. It uses only the Pell reduction, the primitive right triangle, local square roots of unity and the elementary divisor bound. It stands on its own if the approximation argument is set aside.
- **Proposition A** bounds the smaller new entry of a quadruple. The exponent 20 is a convenient sufficient exponent. §§3–4 and the appendix prove the estimate without the divisibility hypothesis from [PR 2405](https://github.com/1337isnot1337/solved-conjectures/pull/2405). Combining A and B bounds the number of parameters with an extension.
- **Proposition C** covers all odd parameters from 3 to 1999. It needs A, the estimate in §3 for middle entries, the logarithmic estimate in §5 for small entries, and the computation in §6. The asymptotic count in B is unnecessary for C.

## Attempts to break the proof

**Order of the entries.** Only the two extra entries are ordered. For $`p=7`$, $`n=6`$ and $`c=5`$, the triple works. Requiring $`c\gt 2n`$ would lose this case. In the direct scan four retained entries lie below $`n`$.

**Local signs and zero factors.** At the 2-part of $`D=p^2-1`$ only half the modulus is used. Even locally there can be four square roots of one modulo a power of two. Different primes may also give incompatible signs. The product in §2 allows all eight sign choices before applying the divisor bound. Divisor counting would fail if this product vanished. Five retained cases do have a zero factor, at $`(p,c)=(7,5),(7,110),(7,195),(7,3762),(41,4669)`$. The proof counts all possible second Pythagorean parameters separately in this branch.

**Denominators and endpoints.** The unscaled Taylor polynomials have degree at most $`k`$. Clearing by $`T^{2k}`$ is necessary for the stated argument since $`T^2/p^2`$ can be nonintegral. The row with the $`-x`$ term uses $`q=TX`$ to save one power of $`T`$. The interval endpoints in §§3–4 already give a sum at most $`1/2`$, so the inequalities at the search cutoffs are strict. In the nearby range $`R`$ need not be integral. Multiplying the conjugates gives the integer $`9p^4-8I^2-24I(SY-TX)`$, and the negative norm of $`\sqrt2 R`$ rules out its vanishing.

**Small entries.** In §5 the logarithmic form could vanish only at the forbidden value $`c=2n`$. The factor $`N`$ could vanish only at $`c=n`$ among positive entries. The unit comes from the quadratic field of $`\sqrt{cn}`$, which may coincide with the field of $`\sqrt2`$. The upper bound four on the degree covers either case. The largest $`cn`$ in the small census is 162856671318165825. The square-discriminant branch is proved directly, although it does not occur in this census.

**Residual classes.** For $`p=7,c=110`$ the balanced index 1 gives $`d=49/2`$. Integrality modulo 48 removes it. For $`p=7,c=5`$ four classes survive modulo 5040. Starting the lifts modulo 2520 keeps them all. The replay checks the two families separately, even though the generator uses their symmetry. A single modulus still leaves infinitely many possible indices without the upper bound in §5.

## Reproduction record

The [commands](README.md#reproduction) produced matching receipts and check outputs on CPython 3.14.2 and CPython 3.11.9, with optimization enabled on the latter. The programs use only the standard library. The generated JSON, including the final LF, has SHA-256

```text
b7e496ad7e1a8171cb6ff7564ecce4acc31f48b05fd81e778404e722dc0a6fb5
```

| Check | Observed |
|---|---:|
| Odd parameters / reduced seeds | 999 / 2,631 |
| Smaller entries / zero products in §2 | 963 / 5 |
| Middle entries / tested pairs | 915 / 44,102 |
| Maximum approximation order | 573 |
| Small entries / seed combinations | 48 / 130 |
| Eligible base primes / lifting steps | 58 / 49 |
| Lifting primes used / largest | 656 / 67,481 |
| Digits of final modulus | 100 |
| Split primes / failures of divisibility | 146 / 88 |
| Small entries / middle entries over those 88 | 15 / 166 |
| Middle pairs over those 88 | 13,432 |

The direct scan compares the set of third entries with $`c\le50000`$ for all 999 parameters. It recovers 28 triples and tests 20 unordered pairs of different added entries. None extends the pair. This scan alone says nothing about entries beyond its cutoff.

The bounds checker recovers the leading coefficients $`-1/4,1/8,1/32,-15/512`$ and checks a tail bound using rational arithmetic. For $`1\le k\le8`$ it evaluates the residue determinant at $`3k+1`$ arguments with nonintegral reciprocal. The proof for all orders is in the appendix.

A development version of the replay accepted a floating-point order in a modified receipt. The generator always used integers. The replay now checks integer types before performing any bound arithmetic and verifies that the order is minimal. Six modified receipts were rejected. The changes were a floating-point exponent, a nonminimal order, an omitted middle row, an incorrect count, a composite lifting modulus and an empty final witness list.

## Related work and limits of the search

- [Filipin, Fujita and Jurasić, pp. 1–2, Theorem 1.2 and Conjecture 1.3](https://arxiv.org/pdf/2611.25270v1#page=2) treat eight parameter choices in the theorem and restrict the conjecture to odd $`k`$ with $`4k\pm1`$ prime. The introduction also records the earlier cases $`n=10,28`$ of [Filipin, Jurasić and Togbé](https://doi.org/10.2478/auom-2026-0018). These correspond to $`p=9,15`$.
- [The upstream proof, §§5 and 7](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/PROOF.md) is the source of the simultaneous approximation construction and four short forms. [The composite supplement](https://github.com/1337isnot1337/solved-conjectures/blob/2dbd8356e3eab94f37dd48f97c65e424c2f6cf8d/results/filipin-fujita-jurasic-triangular-dn-quadruples/INERT.md) rules out extensions with both new entries divisible by $`p^2`$. The height argument addresses the case where that divisibility can fail.
- [The split-factor note](https://github.com/1337isnot1337/solved-conjectures/pull/2405) tests divisibility for all third entries and gives density statements in specified families. Its [written review](https://github.com/1337isnot1337/solved-conjectures/pull/2405#issuecomment-7724909148) applies to that submission alone. A bound on parameters allowing a small third entry does not imply divisibility for every third entry.
- [Dugongue, Corollary 3(iii)](https://github.com/Dugongue/MathProofs/blob/8d40efc3a6aac7e033b65344b4b432a81cb97575/PerturbedQuadraticValueSetsAreMultiplicativelyPrimitive/Proof.md) bounds the number of common third entries up to a cutoff for a fixed pair. Here the pair varies with the parameter. [The cooldma search](https://github.com/cooldma/Math/blob/280c09e3ee95420f5411b966adb97ce539e03ccb/TriangularDn-2611.25270/README.md) targets the odd-index prime family.
- The logarithmic estimate is [Bugeaud, Mignotte and Siksek, Theorem 9.4, real case, journal p. 989](https://annals.math.princeton.edu/wp-content/uploads/annals-v163-n3-p05.pdf#page=21). The definitions of the height bounds and exponents start on p. 988.

The comparison included the upstream publication and research branches, open and closed issues and pull requests, arXiv and web searches by identifier, authors, triangular pairs, extendibility, split factors and quantitative bounds. No prior proof of the same three statements was located in this search. It cannot certify priority or settle the unrestricted problem.
