# Can S3457 be extended to a rational Diophantine septuple?

**Open.** No seventh entry is exhibited or ruled out. For this fixed rational Diophantine sextuple a possible seventh entry in lowest terms would have more than $10^{10446}$ decimal digits in its numerator. That numerator would be divisible by every integer from 1 through 130,468. The proposed second marked torsion point has not been forced.

Mikita Aharodni · 14 December 2026 · Research note for technical review

[Paper](orbits.pdf) · [Русское изложение в Word](S3457-RU.docx) · [LaTeX](orbits.tex) · [Русское изложение](RESULT-RU.md) · [Exact sextuple](S3457.csv) · [Lean 4](Orbit.lean) · [Full verification log](logs/full.txt) · [Audit](AUDIT.md)

## Question and results

Do seven distinct nonzero rationals exist such that the product of every two distinct entries plus one is a rational square? This is the rational Diophantine 7-tuple or rational D(1) problem in [Dujella, Problem 3.2](https://dujella.github.io/pdf/open2.pdf#page=9) and [FrontierMath](https://epoch.ai/frontiermath/open-problems/diophantine-septuple). Both signs and a square of zero are allowed.

Here six entries $T$ are fixed. The seventh $x=N/d$ must be nonzero, distinct from all six, with $d>0$, $\gcd(N,d)=1$ and $1+tx$ a square in $\mathbb Q$ for each $t\in T$. The fixed entries are ordered as $(d_0,a,b,d_1,c,d_2)$ with $(a,b,c)=(-55/36,-27/20,5/9)$.

| Part of the paper | What is established |
|---|---|
| §§1–3 | With the three anchor tests and at least $h$ outer tests, $\lvert N\rvert>10^{10^e}$ for $e=5189,5281,10446$ when $h=1,2,3$ respectively. For a full extension, neither companion in the order-three orbit can be compatible with any of the three outer entries. |
| §4 | Among candidates passing at least two tests, exactly five values give an extra marked torsion point. Only two pass three tests. None passes a test at an outer entry. |
| §§5–6 | For a full extension, 1,518 of the 1,539 curves with an infinite-order marked point would have rational torsion exactly $(\mathbb Z/2\mathbb Z)^2$. The remaining 21 questions about additional, unmarked torsion have an explicit parametrization. |
| §§7–8 | Any three rational tests and all six tests at an arbitrary prescribed finite set of places are compatible with the absence of a second marked torsion point. All nonconstant self-maps of the smooth square-root covers with four or more factors fix the abscissa. |
| §§9–10 | The full problem reduces to a single signed residue class modulo $83^3$. For the genus-49 curve the rational rank of its Jacobian is at least 123, and its 83-adic logarithmic dimension is 48 or 49. An extension would force dimension 49. The potential missing direction lies in the genus-two quotient with all six factors. |

These statements strengthen the [previous elliptic sieve](https://github.com/qqhgdkktu/codex-tasks/tree/ca919c6c2d67300aceaaf2d32e0d038e000684c7/tasks/diophantine-septuple/unbounded) and refine the [marked point calculation](https://github.com/qqhgdkktu/codex-tasks/tree/ca919c6c2d67300aceaaf2d32e0d038e000684c7/tasks/diophantine-septuple/affine). The [separate genus-two descent](https://github.com/qqhgdkktu/codex-tasks/tree/ca919c6c2d67300aceaaf2d32e0d038e000684c7/tasks/diophantine-septuple/rank3457) bounds the rational rank of the final factor between one and three.

## Reproduction

Run in the directory containing this file. Keep assertions enabled. No network access or installation is required by the verifiers.

```sh
shasum -a 256 -c SHA256SUMS
sh verify.sh core
```

The core path uses Python 3.11 or later and C++17. It reruns the previous base calculation and the new local certificates, including a rejected control. It does not require the Sage or Lean binaries. For the complete run, put an activated SageMath environment and Lean 4.36.0 on PATH. The environment must provide Sage's supporting programs, including GAP. Set `SAGE_PYTHON` if the Sage-enabled Python is not `python3`. Set `LEAN` and `CXX` for alternate executable paths.

```sh
sh verify.sh full
```

Reference versions were SageMath 10.10, PARI/GP 2.17.4, Lean 4.36.0 and Apple Clang 21. The core verifier checks the integer height comparisons, the 12,201 prime-power requirements and the elliptic lower bounds. The slower independent replay uses a second coordinate model. Compare with [the log](logs/full.txt). The independent rank and tangent scripts are included in the full command. Recreate the Russian companion with Python, python-docx 1.2 and `python3 build_ru.py`. To rebuild the paper, run `tectonic -X compile orbits.tex` in a copy with the required TeX packages available.

## Optional regeneration

The supplied certificates suffice for verification. The following commands regenerate them in a temporary directory, using GP to find candidate periods. Every annihilation relation used for an exclusion is rechecked in the ordinary verifier.

```sh
work=$(mktemp -d)
gp -s 32000000 -f -q order.gp > "$work/orders.txt"
c++ -std=c++17 -O3 lift.cpp -o "$work/lift"
for h in 1 2 3; do
    cap=6000
    if [ "$h" = 3 ]; then cap=12000; fi
    "$work/lift" generate "$h" 2000000 "$cap" < "$work/orders.txt" > "$work/lift$h.txt"
    cmp "lift$h.txt" "$work/lift$h.txt"
done
awk '$1<=130468' "$work/orders.txt" > "$work/periods.txt"
cmp periods.txt "$work/periods.txt"
```

Each lift file begins with the number of required outer tests and the number of rows. A row is `q n p1 r1 ... pn rn`. The modulus starts at 12 and is multiplied by `q` after all its nonzero lifts have been excluded. Each `ri` annihilates the reduction of the base point at `pi` and divides the enlarged modulus. The modulus itself is reconstructed by multiplication.

The paper is AI-assisted and has had a separate computational and mathematical check. It has not been peer reviewed. The seven Lean statements are limited to the identities and finite base table specified in [the audit](AUDIT.md).
