# Verifying the four-use endpoint and the five-use bound

Mikita Aharodni · 16 December 2026 · Computer-assisted preprints for technical review

| What to read | What to run | What the calculation supports |
|---|---|---|
| [Four uses, §§2–7](reports/four-use-en.pdf) · [LaTeX](paper/four-use.tex) | `four` | q₄ = q₃ for the quadratic criterion, including the singular endpoint |
| [Five uses, §§1–3](reports/five-use-en.pdf) · [LaTeX](paper/five-use.tex) | `upper` | q₅ < 110851/500000 = 0.221702 on all complex inputs |
| Five uses, §§4–7 | `phase tube` | A reduction preserving phases and an exclusion radius of 1/2300 about the specified equality family |
| Five and six uses, §8 | `phase cyclic previous` | Entire families subject to the stated weight, parity and cycle conditions |
| Individual inputs, §9 | `six previous samples5 samples6 samplesOld` | Intervals for selected inputs and a test at the q₃ enclosure for 1,330 stored vectors, including intermediate stages |
| Uniform estimate, §10 | Read the argument with §§6–7 and the [earlier classification](COVER-AUDIT.md) | The very small bound for all cuts is derived analytically |

Here q is the total probability of a nonidentity Pauli error. Each of X, Y and Z occurs with probability q/3. The test seeks a **strictly negative** expectation of the defect defined in §1 of each paper. The four-use result and the five-use upper bound refer to this test. The general [capacity problem C11](https://openquantumproblems.com/p/C11), equality q₅ = q₃, and the existence of an improvement on six uses remain open in these papers.

The [Russian technical appendices](reports/appendices-ru.pdf) have a [separate verification guide](audit/appendices/README.md). Their platform-specific covers are outside the commands below.

## Run the checks

Work in `tasks/depolarizing-threshold` at a single Git revision. Use Python 3.12 without `-O`, `-OO` or `PYTHONOPTIMIZE`. Assertions are essential. Provide `c++` on PATH with C++17 and signed 128-bit integer support. The reference environment was macOS on Apple silicon, Python 3.12.12, Apple Clang 21.0.0, NumPy 2.3.5, SciPy 1.16.3 and python-flint 0.9.0. The Python dependencies are [pinned](audit/blocks/requirements.txt). After installation the checks run locally on CPU without network access. The compiled helpers use temporary directories.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r audit/blocks/requirements.txt
shasum -a 256 -c SHA256SUMS
python -B audit/blocks/check.py records
python -B audit/blocks/budgets.py
python -B audit/blocks/check.py four upper
```

On Linux the checksum command may be replaced by `sha256sum -c SHA256SUMS`. The [entry point](audit/blocks/check.py) runs the record checks first. The `records` option alone checks consistency of files, input hashes, parameter values and sector coverage. It does **not** recompute positivity. For the other results run

```sh
python -B audit/blocks/check.py tube phase
C11_JOBS=3 python -B audit/blocks/check.py cyclic
python -B audit/blocks/check.py six previous
C11_JOBS=3 python -B audit/blocks/check.py samples5 samples6 samplesOld
```

Alternatively run `C11_JOBS=3 python -B audit/blocks/check.py` for all steps. The default is one worker. Use 1 to 32 workers for the cyclic and saved-vector batches. Reduce the count if memory is limited. The sample checks can take tens of minutes. Each subprocess buffers output until it finishes. Look for `PASS` followed by each requested step, then `Requested checks passed.` and exit status zero. A missing dependency, assertion error or interrupted check gives no certificate.

## Reconstruct the two main certificates

The [short scalar check](audit/blocks/budgets.py) needs only the Python standard library. It checks the arithmetic of the four-site error budget and the positive lower bound 0.999904596731 on the five-site stationarity multiplier. Its conclusions are conditional on the matrix estimates and the arguments in the papers.

**Four uses.** The [endpoint directory](audit/blocks/endpoint/README.txt) specifies the coordinate conventions and inputs. The checker encloses a stationary three-site zero, constructs the symmetry blocks and their forced kernels, verifies the residual and the margins, then bounds the nonzero singular values of the correction map by integer products. The endpoints of the bracket are q_A = 0.22139222157712458061741315580171 and q_A + 10⁻³². A strict violation just below the zero supplies the lower side. Read §§5–7 for the exact range argument and error budget.

The default mode prints `FINITE CHECKS FOR THE ENDPOINT PASS` and `ALL CHECKS PASS`. The [second rank test](audit/blocks/swap_rank.py) uses 21 permutation probes and a negative control that duplicates ten columns. It shares the root enclosure. The optional endpoint `--fast` mode skips the large integer products and is unsuitable for verification.

**Five uses.** The [main verifier](audit/blocks/contact/verify.py) reconstructs the polynomial with the stationarity corrections in [upper.json](audit/blocks/contact/upper.json). It checks 84 blocks through 224 pieces, the largest of order 558. Expect `PASS 110851/500000 blocks 84 pieces 224 max 558`. The [second calculation](audit/blocks/contact/alternate.py) recomputes 175,590 coefficients in a different order. Both must give the same digest

```text
ad67a89d42bddd57e4b433c86e998d0c9509237b875c93883917ddaeef0e7468
```

They share the basis and parts of the assembly. Matching the digest alone does not establish positivity. Check how stationarity at a global minimum removes the correction terms and how compactness gives a strict bound in §§1–3.

## Families and pointwise evidence

- [Phase tests](audit/blocks/phase/) check three rational certificates at q = 0.22139222. [Five-site diagnostics](audit/blocks/five/diagnostics.py) compare contractions and recompute scores. The general sign of the reduced five-dimensional matrix at q₃ is unresolved.
- [Radius checks](audit/blocks/radius/) concern the critical three-site vector tensored with any normalized two-site vector, up to local unitaries and permutations. The radius 1/2300 is measured in Euclidean norm about that family. It does not apply about every product vector.
- [Coverage](audit/blocks/cyclic/coverage.py) enumerates 75 five-site and 576 six-site character sectors. The [interval code](audit/blocks/cyclic/check.py) checks 97 files including controls at 144 bits. The stored upper triangles use units of 2⁻⁴⁰. Expect `97 cyclic certificates PASS`. The [separate check](audit/blocks/previous-six/refcheck.py) includes the zero- and one-excitation six-site cases. See §8 for the symmetry reductions and excluded sectors.
- [Six-site examples](audit/blocks/six/fixed.py) test the printed endpoints in §9, with a specific negative defect on the left and a bound for every operator on the right. Row numbers start at zero. The [older sample](audit/blocks/previous-six/every.py) concatenates 480 vectors and 35 pairs in row-major order.
- The sample steps use the binary coordinates of each stored vector, the full q₃ bracket and 160-bit complex balls. They check all operators for each of 360 five-site, 420 six-site and 550 earlier six-site records. They compare the resulting indices and hashes with the logs. Counts can include repeats. Passing at those inputs cannot exclude other entangled inputs. A small negative floating-point gap is insufficient to establish a violation.

## Optional searches

The checks above use supplied coefficients and vectors and do not require optimization. To regenerate the five-site proposal from the supplied starting iterate in a temporary directory, run `python -B audit/blocks/search/rebuild.py`. The [reference run](audit/blocks/records/rebuild.log) produced `same proposal True` and passed the integer verifier. Other libraries can change a floating-point trajectory. The exact test of the resulting coefficients is decisive.

To repeat the numerical searches without overwriting the checked data, start from the task directory and use a scratch copy.

```sh
scratch=$(mktemp -d)
cp -R audit/blocks "$scratch/blocks"
(cd "$scratch/blocks/five" && python -B assault.py 161648 120)
(cd "$scratch/blocks/six" && python -B evolve.py 161606 7 20)
(cd "$scratch/blocks/previous-six" && python -B double.py 120 161328 && python -B refine.py)
```

The searches use the supplied seeds and starting arrays. To test the outputs of a new run, execute `python -B every.py` in each relevant scratch subdirectory. A different run can have different hashes and row numbers. The [reference logs](audit/blocks/records/) document the deposited inputs. They cannot substitute for a fresh calculation.

## Verification record, 16 December 2026

The author-side, AI-assisted replay ran the groups separately. All ten groups in the main driver passed, including freshly calculated interval tests on all 1,330 stored input records. The additional swap rank test, negative control, rational budgets and optional five-site proposal reconstruction passed. The two coefficient calculations produced the digest above. The appendix replay used the parallel version for the last 18,880 supports. All 18 signed covers reproduced the recorded counts, totalling 19,773,030 leaves. The other appendix groups passed, including the 64-region batch.

In a clean Python 3.12 environment installed from the pinned requirements, the file and parameter checks, the appendix scalar checks and 48 regression tests passed. A disposable copy rejected a changed upper-bound parameter, a nonexistent step and both Python optimization modes. The full mathematical replay above used the same package versions. The clean-install test alone covers only a subset.

For the earlier work, the repeat included both implementations of the 46,051-cell three-site cover, nine parity and repetition calculations, the integer witness, the rational budgets and the audit of 72 existing Lean declarations. The logs of the first paper’s spectra and repeats were checked against their enclosures. Those historical spectra were not all recomputed in this round.

## Dependencies and review status

The fixed-block inequalities do not require the transfer to quantum capacity proposed in [Goel](https://doi.org/10.5281/zenodo.25162753) using [Yu](https://doi.org/10.5281/zenodo.25136214). Section 5 of the five-use paper discusses conditioning in connection with [Bhalerao et al., Lemma 7](https://arxiv.org/pdf/2612.22841#page=12). The [three-use argument](reports/three-use-threshold-en.pdf) and [Dicke construction](DICKE-AUDIT.md) have separate audits. See the [earlier Lean coverage](README.md#lean-statements-and-scope) and [build instructions](paper/README.md).

I used OpenAI Codex extensively in developing these arguments, writing code, checking results and preparing both papers. No external peer review or Lean formalization is claimed for the two new preprints. A finite verifier checks the computations. The analytic reductions, coverage and error estimates require review of the written proofs.
