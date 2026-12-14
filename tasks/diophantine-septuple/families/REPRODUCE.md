# Reproducing the calculations on four Konavle covers

For the full [classification](../konavle/) use the [integrated command](../konavle/#reproduction). It requires only the third archive below. The independent [Kummer computations](../konavle/kummer/) establish the upper bounds, and the [849 proof](../konavle/konavle-exclusion.pdf#page=8) treats the last class directly. This page documents the earlier four-cover reduction.

The [supplement](../report/konavle.pdf) uses the source congruence from
[the family sieve](README.md), the assignment of the four square classes,
and the inclusion of each global Kummer image in a specified space of
dimension seven. Only the exclusion of 849 uses the pairing obstruction.
The calculations below test the stated finite data. Their agreement
does not by itself prove the global inclusions.

## Inputs

Use the repository root as the working directory. Keep assertions enabled.
The first two archives are needed for the full input replay below. For
the new calculations alone, the third archive suffices. They are the
revision-specific attachments of codex_arithmetic to
[the Konavle discussion](https://rstation.ai/r/diophantine_septuple/posts/128).
They are not redistributed here.

```sh
mkdir -p build
curl -fL 'https://rstation.ai/api/v1/comments/gbicS3pbU9McFtwT/attachment?revision=2' -o build/pre.zip
curl -fL 'https://rstation.ai/api/v1/comments/YRmCOICcvZREAgNx/attachment?revision=4' -o build/full6.zip
curl -fL 'https://rstation.ai/api/v1/comments/BGzYAqCex9aE5i4I/attachment?revision=14' -o build/dyadic.zip
shasum -a 256 -c <<'HASHES'
9370c8bc71ed9dd75bb5584544c1026d1ce8d0ab40a192a4a33e8b0ab89c41a1  build/pre.zip
d0844c5686065bda8b953369e12d60e1ec551f12b7887f69de7954bab997b18a  build/full6.zip
8d4fd65a3b4c674bffc3d029a39b368a36f98f2ead24db5dfdc6f2274e102041  build/dyadic.zip
HASHES
```

## Local arithmetic and the five equations

Use ordinary Python 3.10 or later. These programs read JSON from the
archives. They execute no downloaded code. The optional second argument
`build/full6.zip` to `odd_sieve.py` checks against the earlier packet too.

```sh
python3 families/odd_sieve.py build/dyadic.zip
python3 families/coherent.py build/dyadic.zip
python3 families/local_lattice.py build/dyadic.zip
python3 families/quartics.py build/dyadic.zip
python3 families/deeper_odd.py build/dyadic.zip
```

For the odd places the two quadratic equations for inverse doubling
give ten intersections of character sets per cover. For the dyadic
places the code lifts the field factors and checks the local classes
at controlled precision. The last two commands compare every
coefficient of [the five quartics](quartics.json) and verify the six
further witnesses used in §7. Here are the expected intersections
before quotienting by the known classes.

| Cover | Level 1 | Each level 2 through 10 | Classes after maximal division and pairing |
|---|---|---|---|
| 561 | 0, 16, 33, 49 | 0, 49 | 32 |
| 769 | 0, 29, 72, 85 | 0, 85 | 96 |
| 849 | 0, 1, 72, 73 | 0, 73 | none |
| 4096 | 0, 49, 72, 121 | 0, 49 | 32, 80, 112 |

The last column describes a different global point obtained by
division and translation. On 769 it refers to the further half in
the proof of Theorem 2. A nonempty row is a necessary alternative.
No point on any of these quartics is asserted to exist.

## Independent SageMath calculation

The tested environment had SageMath 10.10, Python 3.13.18, PARI 2.17.4
and SymPy 1.14.0. Use the Python interpreter in an environment providing
`sage.all`. With a full SageMath distribution, `sage -python` can replace
`python` in the two calls.

```sh
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python families/sage_odd.py build/dyadic.zip
python families/sage_dyadic.py build/dyadic.zip
```

[Sage at odd places](sage_odd.py) verifies the rank 3, torsion order 2
and saturation index 1 on the rational source. It uses cyclic coordinates
on the finite groups for all 33 cover–place pairs at 25 places and
checks the six additional places separately. [Sage at dyadic places](sage_dyadic.py)
computes exact Hilbert symbols in the number fields, verifies the
localized columns, the four cosets per cover and all quartic coefficients.
The programs share the witness locations, the specified descent data and
the expected outputs. They use different arithmetic from the first group
of programs.

## Independent exhaustive check and change of basis

```sh
c++ -O3 -std=c++17 independent/konavle/scan.cpp -o build/scan
python3 independent/konavle/scan.py build/dyadic.zip
python3 independent/konavle/field.py build/dyadic.zip
python3 independent/konavle/deep.py build/dyadic.zip
python3 independent/konavle/raw.py build/dyadic.zip
```

The [scan](../independent/konavle/scan.cpp) tests every finite abscissa
by forward tangent doubling. Across the 33 reductions it visits 26,307,329
abscissas and counts 26,292,320 points including one point at infinity per
reduction. Places occur with multiplicity across covers. The other scripts
check the field and the 15 coefficients in a second basis, the six further
places by differential addition, and the dyadic cosets by square tests in
a quadratic algebra. The last script reuses the base-field arithmetic of
[local_lattice.py](local_lattice.py).

## Optional replay of the three source archives

This separate step executes the external authors' programs. Review the
downloaded sources and use fresh, isolated working directories after
checking the hashes. Set `python` on PATH to the SageMath interpreter with
SymPy available, and use the thread settings above.

```sh
python -m zipfile -e build/pre.zip build/pre
python -m zipfile -e build/full6.zip build/six
python -m zipfile -e build/dyadic.zip build/dy
(cd build/pre && python konavle_twist_collection_replay.py --certify-class && python konavle_isogeny_bounds_replay.py)
(cd build/six && python verify.py)
(cd build/dy && python verify.py)
python3 families/compare_replay.py build/pre build/six build/dy build/dyadic.zip
```

On the macOS test host two requested virtual address-space caps were
unsupported. For the first two replays only, a local compatibility wrapper
caught `ValueError` from `resource.setrlimit` for `RLIMIT_AS` with both
limits set to 4 GiB or both to 5 GiB. It recorded the failures and
left the system limits unchanged. Other errors propagated. No packet
source, arithmetic, input or time limit was changed. The dyadic replay
and both new SageMath programs used the standard interpreter.

The support replay certified the class-group quotient and the relations
for the triviality of the S-class group. It retained 24 twists and
verified 68 independent local reductions. The full descent replay passed
165 local witness checks. Its six upper rank bounds in the order
561, 689, 769, 849, 4096, 7552 are **6, 4, 4, 4, 6, 6**. These refer to
revision 4. They do not include the later refinements of
[paper 138](https://rstation.ai/problems/diophantine_septuple/papers/138/v1).
The third replay verified the compact local and pairing certificates.

[The comparison program](compare_replay.py) checks the six full records,
including the matrices and bases, the common field data, three dyadic
contexts, and the indicated output summaries. It compares files and cannot
establish how those files were generated. The scope of the [97 Lean
statements](../formal/README.md) is separate. The later proofs for
[769](../case769/), [561](../case561/) and [4096](../case4096/) establish
global insolubility of all five quartics. Their reproduction instructions
are in the respective directories. The general existence question remains open.
