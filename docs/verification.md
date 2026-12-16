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

For the [four- and five-use preprints](../tasks/depolarizing-threshold/BLOCK-AUDIT.md), install `audit/blocks/requirements.txt` from the C11 task directory. Run `python -B audit/blocks/check.py four upper` for the two central certificates. With no arguments the checker also tests neighbourhoods, cyclic families and stored inputs, including the six-use searches. The analytic proofs remain essential. The [additional families](../tasks/depolarizing-threshold/audit/appendices/README.md) have a separate checker for macOS with Accelerate. Neither new paper is formalized in Lean.

From `tasks/depolarizing-threshold/`, run `python3 audit/run_cover.py --primary` with Python 3.12 and a C++17 compiler supporting signed 128-bit integers. The [audit](../tasks/depolarizing-threshold/COVER-AUDIT.md) documents the full run, including the second implementation and rounding bounds. See the [reproduction guide](../tasks/depolarizing-threshold/README.md#reproduction) for dependencies and commands for the earlier notes.

The [Lean coverage table](../tasks/depolarizing-threshold/README.md#lean-statements-and-scope) lists the formalized statements and the arguments that remain outside Lean. The cover calculation concerns the three-use test. The general capacity threshold remains open. The audit documents AI-assisted review.

For [Shorter Dicke Blocks](../tasks/depolarizing-threshold/DICKE-AUDIT.md), run `python audit/dicke.py`, `python audit/edge.py --case compact`, `python audit/dicke_alternative.py` and `python audit/dicke_lean.py` from the same directory. The two spectral methods rebuild the entropy interval from amplitudes using FLINT. Lean checks twelve scalar declarations including seven length and rate budgets. The channel identity, asymptotic expansion, spectra, continuity and coding arguments remain outside Lean. The [standalone archive](../tasks/depolarizing-threshold/reports/dicke-blocks-reproducible.zip?raw=true) includes sources, transcripts and checksums.

## Triangular pairs with split prime factors

From the repository root, run `python3 -I -B tasks/triangular-split/check_split.py` and `python3 -I -B tasks/triangular-split/check_periods.py`. Both use the Python standard library. The first checks six certificates and two exceptional triples. The second reproduces the period counts by enumerating reduced Pell representatives. Exactly 58 of the 146 split primes up to 2000 force divisibility. See the [reproduction guide](../tasks/triangular-split/#reproduction) for the separate direct tests.

The [density argument](../tasks/triangular-split/SPLIT.md) has no independent review or Lean formalization. The conclusion about quadruples also uses the cited two-entry obstruction.

## Rational Diophantine septuples

Run the following inside `tasks/diophantine-septuple/` with Python 3.10 or later and pypdf. These commands exercise the input checker and validate the publication files.

```sh
python3 -m unittest discover -s tests -v
python3 report/check_collection.py
python3 report/check_manuscripts.py
python3 report/check_extensions.py
```

For the signed coefficient table in the Konavle paper, run `python3 konavle/check_paper.py` with pypdf 6.21.4 and fonttools 4.69.1. In the migration check pypdf 6.13.2 decoded the Type 1 minus glyph as a null character, causing a failed comparison. Version 6.21.4 reproduced all 16 signed coefficients from the certificate without changing the manuscript.

For the arithmetic use SageMath 10.10 with PARI 2.17.4 and Lean 4.36.0. The [Konavle driver](../tasks/diophantine-septuple/konavle/#reproduction) also needs a C++17 compiler and a pinned external archive. Run `sh unbounded/verify.sh` and `sh rank3457/verify.sh` for the [66 exclusions](../tasks/diophantine-septuple/unbounded/VERIFICATION.md) and [S3457](../tasks/diophantine-septuple/rank3457/AUDIT.md). Each accepts an output directory. Set `SAGE_PYTHON` to a Sage-enabled Python and `LEAN` to the Lean executable when needed.

For [product triples, the grid bound and the 71 affine classes](../tasks/diophantine-septuple/affine/), run `sh affine/verify.sh` from `tasks/diophantine-septuple/` with the same SageMath, PARI, Lean and C++17 tools. The [optional progression calculation](../tasks/diophantine-septuple/affine/CLASSES.md#3-five-points-and-two-laws) uses two external tables.

For the [S3457 working paper](../tasks/diophantine-septuple/torsion3457/orbits.pdf), enter `torsion3457/`, run `shasum -a 256 -c SHA256SUMS` and then `sh verify.sh full` with SageMath 10.10 and Lean 4.36.0 on PATH. The [full run](../tasks/diophantine-septuple/torsion3457/logs/full.txt) includes the three lifting certificates, a negative control and independent checks of the local directions. The [audit](../tasks/diophantine-septuple/torsion3457/AUDIT.md) specifies the seven Lean statements and the geometric assumptions. Use `sh verify.sh core` for Python 3.11+ and C++17 alone.

For the [eight-descent](../tasks/diophantine-septuple/mixed3457/), use `sh mixed3457/verify.sh` with a Sage-enabled Python and Lean 4.36.0. The [audit](../tasks/diophantine-septuple/mixed3457/AUDIT.md) describes the two local evaluations, support checks and six subsidiary Lean results. The [recorded run](../tasks/diophantine-septuple/mixed3457/logs/full.txt) gives global sign +1. For the [forcing-prime supplement](../tasks/diophantine-septuple/mixed3457/FORCING.md) alone use `python3 mixed3457/ceiling.py` and `python3 mixed3457/forcing_check.py` with Python 3.10 or later.

The [formal guide](../tasks/diophantine-septuple/formal/) and [Konavle review](../tasks/diophantine-septuple/konavle/review.md) distinguish the Lean statements from geometric and computational inputs. The classification and rank bounds have AI-assisted checks. External peer review is not claimed.
