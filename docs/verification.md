# Verification guide

| Mark | Lean coverage |
| --- | --- |
| ✅ | Lean verifies the complete stated result. |
| 🟢 | The proof relies on computer-assisted checks and has partial Lean coverage. |
| 🟡 | Lean verifies selected statements or proof steps. |
| ⬜ | No Lean formalization is available. |

Record proof scope, formalization, reproducibility, independent mathematical review, and external peer review separately. A finite check covers its documented range. A conditional Lean theorem retains its stated hypotheses.

## SubsetConnectivity

From the repository root, run `sh tasks/tree-covers/check.sh python` with Python 3.10 or later. To build the formal proofs, run `sh tasks/tree-covers/check.sh lean` with the pinned Lean toolchain. The [problem page](../tasks/tree-covers/) documents the compiler requirements and separate finite search.

The [Lean guide](../tasks/tree-covers/lean/README.md) identifies the proved upper bound and formalized lower-bound components. The [finite search](../tasks/tree-covers/search/README.md) and its [second implementation](../tasks/tree-covers/checks/independent.md) treat the nine-vertex case. The [written proof](../tasks/tree-covers/proof/proof.md) contains the general topology argument. The preprint reports AI-assisted review.

## Gyárfás–Lehel tree packing

From the repository root, run `python3 -I -B tasks/gyarfas-lehel/check_caterpillars.py`. The [reproduction guide](../tasks/gyarfas-lehel/#reproduction) includes boundary tests, a second implementation in C++20 and the separate Fishburn comparison. The C++ program checks all 682,301 eligible ordered profiles through n = 22. Both implementations come from the same Codex session.

The [written argument](../tasks/gyarfas-lehel/CATERPILLARS.md) proposes a sufficient condition for all orders. It has no Lean formalization or independent mathematical review.

## Qubit depolarizing channel (C11)

From `tasks/depolarizing-threshold/`, run `python3 audit/run_cover.py --primary` with Python 3.12 and a C++17 compiler supporting signed 128-bit integers. The [audit](../tasks/depolarizing-threshold/COVER-AUDIT.md) documents the full run, including the second implementation and rounding bounds. See the [reproduction guide](../tasks/depolarizing-threshold/README.md#reproduction) for dependencies and commands for the earlier notes.

The [Lean coverage table](../tasks/depolarizing-threshold/README.md#lean-statements-and-scope) lists the formalized statements and the arguments that remain outside Lean. The finite computations concern the three-use test. The general capacity threshold remains open. The audit documents AI-assisted review.

## Triangular pairs with split prime factors

From the repository root, run `python3 -I -B tasks/triangular-split/check_split.py` and `python3 -I -B tasks/triangular-split/check_periods.py`. Both use the Python standard library. The first checks six certificates and two exceptional triples. The second reproduces the period counts by enumerating reduced Pell representatives. Exactly 58 of the 146 split primes up to 2000 force divisibility. See the [reproduction guide](../tasks/triangular-split/#reproduction) for the separate direct tests.

The [density argument](../tasks/triangular-split/SPLIT.md) has a [written AI review](https://github.com/1337isnot1337/solved-conjectures/pull/2405#issuecomment-7724909148). Its conclusion about quadruples also uses the cited two-entry obstruction.

The [height argument](../tasks/triangular-split/height/HEIGHT.md) studies a different question. Follow the [reproduction commands](../tasks/triangular-split/height/README.md#reproduction) to generate and verify the integer receipt for all 999 odd parameters from 3 to 1999. The [audit](../tasks/triangular-split/height/AUDIT.md) separates the 915 middle cases from the 48 small cases and records both the direct scan and the failure tests. The range proof depends on the analytic bounds as well as the programs. This new argument has no independent review. Neither note has been formalized in Lean.

## Rational Diophantine septuples

From `tasks/diophantine-septuple/`, run `sh verify-s3457.sh quick` or `sh verify-s3457.sh full`. The latter requires a SageMath 10.10 Python and Lean 4.36.0. Set `SAGE_PYTHON` and `LEAN` if needed. The [height comparison](../tasks/diophantine-septuple/quadratic3457/) can be checked separately with `sh quadratic3457/verify.sh full`. See its [audit](../tasks/diophantine-septuple/quadratic3457/AUDIT.md) for shared inputs and the scope of Lean, which checks the final congruences given the numerical data. The [octic computation](../tasks/diophantine-septuple/ideals3457/) and [norm lifts](../tasks/diophantine-septuple/lift00/) are independent of this proof.

Run the following inside `tasks/diophantine-septuple/` with Python 3.10 or later and pypdf. These commands exercise the input checker and validate the publication files.

```sh
python3 -m unittest discover -s tests -v
python3 report/check_collection.py
python3 report/check_manuscripts.py
python3 report/check_extensions.py
```

For the signed coefficient table in the Konavle paper, run `python3 konavle/check_paper.py` with pypdf 6.21.4 and fonttools 4.69.1. In the migration check pypdf 6.13.2 decoded the Type 1 minus glyph as a null character, causing a failed comparison. Version 6.21.4 reproduced all 16 signed coefficients from the certificate without changing the manuscript.

For the arithmetic use SageMath 10.10 with PARI 2.17.4 and Lean 4.36.0. The [Konavle driver](../tasks/diophantine-septuple/konavle/#reproduction) also needs a C++17 compiler and a pinned external archive. Run `sh unbounded/verify.sh` and `sh rank3457/verify.sh` for the [66 exclusions](../tasks/diophantine-septuple/unbounded/VERIFICATION.md) and [S3457](../tasks/diophantine-septuple/rank3457/AUDIT.md). Each accepts an output directory. Set `SAGE_PYTHON` to a Sage-enabled Python and `LEAN` to the Lean executable when needed.

For the [S3457 working paper](../tasks/diophantine-septuple/torsion3457/orbits.pdf), enter `torsion3457/`, run `shasum -a 256 -c SHA256SUMS` and then `sh verify.sh full` with SageMath 10.10 and Lean 4.36.0 on PATH. The [full run](../tasks/diophantine-septuple/torsion3457/logs/full.txt) includes the three lifting certificates, a negative control and independent checks of the local directions. The [audit](../tasks/diophantine-septuple/torsion3457/AUDIT.md) specifies the seven Lean statements and the geometric assumptions. Use `sh verify.sh core` for Python 3.11+ and C++17 alone.

For the [eight-descent](../tasks/diophantine-septuple/mixed3457/), use `sh mixed3457/verify.sh` with a Sage-enabled Python and Lean 4.36.0. The [audit](../tasks/diophantine-septuple/mixed3457/AUDIT.md) describes the two local evaluations, support checks and six subsidiary Lean results. The [recorded run](../tasks/diophantine-septuple/mixed3457/logs/full.txt) gives global sign +1. For the [forcing-prime supplement](../tasks/diophantine-septuple/mixed3457/FORCING.md) alone use `python3 mixed3457/ceiling.py` and `python3 mixed3457/forcing_check.py` with Python 3.10 or later.

For the [orbit family](../tasks/diophantine-septuple/density3457/) run `sh density3457/verify.sh` with the same tools. The [log](../tasks/diophantine-septuple/density3457/logs/checks.txt) covers the prime cutoffs, 128 square classes, independent field checks and axiom reports for 16 auxiliary Lean statements. The density argument also uses written proofs. For the [multinorm calculation](../tasks/diophantine-septuple/higher3457/) put the SageMath bin directory first on PATH and run `sh higher3457/check.sh`. Compare the [audit log](../tasks/diophantine-septuple/higher3457/logs/audit.txt). The separate [replay](../tasks/diophantine-septuple/higher3457/#verification) regenerates the data. The [archive](../tasks/diophantine-septuple/density3457/S3457-2026-12-15.zip?raw=1) bundles both calculations with the required earlier inputs. Its SHA-256 is `9ce70ae69467e140cd77dd5fd47e00a646b012aa7292e7b2dd896fa3a930bdce`.

For [septuples through a fixed triple](../tasks/diophantine-septuple/fixed-triple/) run `sh fixed-triple/verify.sh` with Python 3.10+ and Lean 4.36.0. The [record](../tasks/diophantine-septuple/fixed-triple/logs/verification.txt) covers the earlier 1,511 lifts, eight exact duplications, the numerical inequalities and 11 subsidiary Lean results. The [surface hypothesis and height comparison](../tasks/diophantine-septuple/fixed-triple/SOURCES.md) are distinguished from the checks.

For the [shifted lift](../tasks/diophantine-septuple/sixteen3457/), use `sh sixteen3457/check.sh` with SageMath 10.10 first on PATH. The [log](../tasks/diophantine-septuple/sixteen3457/logs/check.txt) includes two evaluations at 77 places, seven model hashes, 112 conic identities, local Hilbert-symbol tests and 672 coordinate-section obstructions. The next Cassels–Tate pairing is not among the outputs. [Reproduction and model archive](../tasks/diophantine-septuple/sixteen3457/#reproduction)

For [norm lifts](../tasks/diophantine-septuple/tower3457/) and the [global pairing](../tasks/diophantine-septuple/global3457/#reproduction), run `python3 -B tower3457/verify.py`, `python3 -B tower3457/projectors/run.py`, `python3 -B global3457/table.py` and `python3 -B global3457/support.py`. With SageMath 10.10 run `python3 -B global3457/replay.py audit` and `python3 -B global3457/replay.py characters`. The [audit](../tasks/diophantine-septuple/global3457/logs/audit.txt) includes the second summation. The [Lean record](../tasks/diophantine-septuple/global3457/logs/lean.txt) covers the reduced ledger and the group argument with explicit hypotheses. It excludes the construction of the coverings and the local evaluations.

For the [relative covers](../tasks/diophantine-septuple/lift3457/) run the six commands in Section 2 of that directory with SageMath 10.10 and Lean 4.36.0. Two eliminations give dimension 155 before quotienting. The [independent evaluation at 47](../tasks/diophantine-septuple/lift3457/logs/direct47.txt) tests all 2,048 shifted embeddings. The Lean file checks only the three supplied finite kernels. Section 3 describes the longer reconstructions, which were run with the two digest-checked transition files.

For the [quadratic field and support bounds](../tasks/diophantine-septuple/divisor3457/) use SageMath 10.10 and C++17. From that directory run `sh verify.sh`, `python3 -B field_replay.py` and `lean -j1 Field.lean`. The [first run](../tasks/diophantine-septuple/divisor3457/audit.log) tests the C++ field enumeration, the four twist rows and the support ledger. The [GMP enumeration](../tasks/diophantine-septuple/divisor3457/field-replay.log) reproduces all 521 hits. Lean verifies the dyadic discriminant implication with explicit hypotheses. The longer support search was run in two parts with six selected masks repeated separately. Use `sh verify.sh full` to regenerate the complete support ledger.

The [sign computation](../tasks/diophantine-septuple/sign3457/#checking-the-calculation) uses SageMath 10.10 and Lean 4.36.0. Two runs of `replay.py`, one with `--extra 57`, give the same [record](../tasks/diophantine-septuple/sign3457/replay.log). Six original rows are evaluated directly. The two dyadic values follow from substitute rows and existence of a soluble orbit. Run `python3 -B verify_rows.py` and `lean -j1 Orbit.lean` for the ledger checks and the finite conclusions.

In [point3457](../tasks/diophantine-septuple/point3457/) run `sh verify.sh` for two arithmetic checks, positive and negative controls and Lean verification of the seven finite contradictions. In [fibres3457](../tasks/diophantine-septuple/fibres3457/) run `python3 -B middle.py` and `python3 -B targets.py` for the quadratic factors and local norm witnesses. Each directory includes SHA-256 checksums. The arithmetic geometry, local calculations and gluing argument are outside Lean. The next Cassels–Tate pairing has not been evaluated.

For the [degree-512 models](../tasks/diophantine-septuple/upper3457/#reproduction) run `sh verify.sh quick` inside `upper3457/` for the two modular obstructions, the gluing ranks and the Lean checks. Use `sh verify.sh full` with SageMath 10.10 and Lean 4.36.0 to include both exact norm calculations, the finite-field products, two passes on the selected completions, 2,112 transport identities and regeneration of the archived inputs. The [combined rows](../tasks/diophantine-septuple/upper3457/combined.log) give ranks 396 and 400. Lean checks the supplied sums of rows. The [axiom report](../tasks/diophantine-septuple/upper3457/combined-lean.log) lists only propositional extensionality.

The [formal guide](../tasks/diophantine-septuple/formal/) and [Konavle review](../tasks/diophantine-septuple/konavle/review.md) distinguish the Lean statements from geometric and computational inputs. The classification and rank bounds have AI-assisted checks. External peer review is not claimed.
