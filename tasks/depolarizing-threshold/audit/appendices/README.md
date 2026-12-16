# Independent triples, sparse inputs and six-site families

These are the computations for the [technical appendices in Russian](../../reports/appendices-ru.pdf) by Mikita Aharodni, 16 December 2026. The [LaTeX source](../../paper/appendices-ru.tex) includes the proofs. The [main verification guide](../../BLOCK-AUDIT.md) covers the two English preprints. The [three-use](../../COVER-AUDIT.md) and [four-use](../../reports/four-use-en.pdf) results enter as specified in the text.

## What the statements allow

| Appendix | Input and conclusion | Verification step |
|---|---|---|
| A, pp. 2–11 | At q₃ ≤ q ≤ 3/4, adjoining an independent three-qubit state sent through three depolarizing channels leaves the optimized ratio of the companion channel unchanged. The triple may have arbitrary internal entanglement. Correlations with the other input are outside this statement. | `scalar slope endpoint` |
| B, pp. 12–15 | The first 182,496 five-word supports, including the single-excitation family. The constant-bit case uses the four-use result. | `previous` |
| C, pp. 16–24 | The remaining 18,880 supports. Together B and C give threshold q₃ for the class of five-qubit inputs with at most five nonzero coordinates in some product of local orthonormal bases. This includes arbitrary complex amplitudes on those supports. | `sparse` |
| D, pp. 25–30 | A neighbourhood of a product of two critical triples and a specified family with a controlled phase. | `paired` |
| E, pp. 31–34 | Two independent deformations of a critical triple, a two-dimensional weight-three family and the weight-three space symmetric within each triple. | `families` |

Pages refer to the distributed PDF. A support is a set of basis words. Its amplitudes range continuously. There are exactly 201,376 choices of five words from 32. The sparse result imposes a condition on coordinates. A bound on tensor rank alone does not impose that condition. The general five- and six-use optimization and the capacity threshold remain open.

## Full replay

Start in `tasks/depolarizing-threshold`. The reference system used macOS on Apple silicon, Apple Clang 21.0.0, Accelerate, Python 3.12.12, NumPy 2.3.5, SciPy 1.16.3 and python-flint 0.9.0. The compiled covers rely on the binary64 arithmetic, rounding assumptions and error estimates of A and C. Preserve the compiler options, including the prohibition on fast math and the specified contraction settings. Reassess the error model before porting the code. The runs do not require a GPU or a numerical optimization service.

```sh
python3.12 -m venv .venv
. .venv/bin/activate
python -m pip install -r audit/blocks/requirements.txt
shasum -a 256 -c SHA256SUMS
python -B audit/appendices/replay.py scalar slope endpoint
python -B audit/appendices/replay.py previous sparse
python -B audit/appendices/replay.py paired families
```

The [driver](replay.py) runs every group when called without arguments. Keep Python assertions enabled. It copies working files to temporary directories. The two longest groups can take many minutes. The endpoint batch uses five workers and buffers its output until completion. Look for an exit status of zero and `PASS` followed by each requested group. Both the finite checks and the written coverage arguments are needed.

For a faster check of C, run `python -B audit/appendices/replay.py previous` followed by `C11_JOBS=4 python -B audit/appendices/sparse/parallel.py`. This [parallel driver](sparse/parallel.py) calls the same C++ programs on separate regions, splitting the two signs for orbit 0. It repeats orbit 4 for controls. The final message is `All 18 signed covers PASS`. The count includes one cover for each of 16 real cases and two for the complex case. The controls alone, or `review.py` on its own, cannot establish coverage.

## Checkpoints

- A uses [scalar identities](removal/scalar/), the [second moment](removal/slope/) and the [endpoint alternative](removal/endpoint/). The reference run had 19,107 and 68,086 terminal cells for the two matrix inequalities. All 64 initial regions for the second inequality must pass. The scripts named `cross.py` compare formulas on selected inputs.
- B uses [integer checks](previous/verify.py) and a [separate single-excitation calculation](previous/w5/). The [support count](previous/count.py) distinguishes fixed-bit cases, 86 matrix certificates and the single-excitation family. The [second count](sparse/replay.py) recomputes the disjoint union of those supports with the remaining orbits.
- C checks [rounding bounds](sparse/rounding.py), [boundary matrices](sparse/corner.py) and the [two complex regions](sparse/phasecover.cpp) in addition to the real regions. The reference covers ended at 19,773,030 leaves. The number of leaves can vary with platform. Acceptance requires every region to pass.
- D starts with [the Hessian](paired-six/hessian.py), followed by an independent coordinate comparison and [the controlled family](paired-six/family.py). The [threshold checks](paired-six/threshold.py) apply to three fixed vectors.
- E runs [five programs](families-six/replay.py) including [the four-dimensional family](families-six/wide_check.py). In that subspace the test cannot improve on q = 0.22139. The [fixed-input tests](families-six/fixed.py) give separate lower and upper endpoints.

The stored logs and floating-point searches are included for inspection. Run experimental scripts in a disposable copy because they can overwrite the arrays. The [task index](../../README.md) records authorship, AI assistance and the limits of the earlier Lean results. The appendices were developed with extensive OpenAI Codex assistance. They have no external peer review or Lean formalization.
