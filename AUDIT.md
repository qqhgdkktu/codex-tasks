# Verification of the depolarizing-channel lower bound

Mikita Aharodni · 12 December 2026 · Supplement to the [research note](reports/depolarizing-threshold-en.pdf)

The target is the implication from a specific symmetric input at total error $`417/2000`$ to positive unassisted capacity. The claimed lower endpoint is strict. The upper endpoint follows separately from the cloning converse. No check reported here settles the interval between them.

## What was checked

A separate AI session started from the problem statement and the working files. Its checks included a reconstruction of the channel and error estimates, attempts to invalidate the spectral comparison and the finite-block transfer, numerical reruns, inspection of the Lean statements and comparison with the manuscripts. Other checks were performed during preparation of the note. Shared mathematical or implementation errors remain possible. This is a technical audit of the calculations, without external peer review.

### Matrices and spectra

1. **Matrix elements.** The product of four Kraus amplitudes with equal loss and gain labels gives Eq. (7) of the English note. Independent small matrix calculations compare [direct Kraus sums](tests/test_spectrum.py) with the offset convolutions, polynomial multiplication and the translated-polynomial identity. Both relative orders of input and output cutoffs are tested.
2. **Spectral bounds.** The proof uses a lower list for every sector of a positive matrix. The trial eigenvectors and the proposed thin factors enter only through residuals recomputed with Arb. The Gram norm used in the denominator must correspond to the final trial matrix. Review found a latent failure mode if all ten refinement steps were exhausted. The program now raises an error in this case. The completed early calculation at 0.2055 had already broken out of the loop, and the same interval was obtained on repetition.
3. **Entropy.** All omitted directions, including the flag, receive zero lower bounds. The two entropy errors follow from the total missing traces, with dimensions $`1951`$ and $`3902`$ at 0.2085. The published 864-bit interval is contained in $`[7.15,7.16]\cdot10^{-227}`$ bits. Its precision is enough to bound the sign after the finite-length correction. Decimal displays are checked by [exact fraction arithmetic](audit/bounds.py). Positive values too small for the stated guarantee fail this check.

| Total error | Primary calculation | Additional check |
|---|---|---|
| 0.2055 | [256 bits](evidence/2055.log) | Full rerun, same displayed interval |
| 0.2072 | [448 bits](evidence/2072.log) | Input compared with [Henry](https://zenodo.org/records/24990550), direct recalculation with a different output cutoff, arithmetic and log review |
| 0.2084 | [736 bits](evidence/2084.log) | [752-bit run](evidence/shift-2084.log) with [two binomial translations](audit/shift.py), reversed basis and one-sided entropy errors |
| 0.2085 | [864 bits](evidence/2085.log) | [880-bit run](evidence/replay-2085.log) with [a different precision, cutoff and width evaluation](audit/replay.py), followed by an entropy calculation in natural units |

At $`q=0.2085`$ the 880-bit repeat gives $`(7.15227937\pm0.00000000582)\cdot10^{-227}`$ bits. Both this ball and the interval obtained by charging the two errors separately in natural units lie inside the original 864-bit ball. Even the coarser lower endpoint in Table 1 leaves $`(7.15-1.868)\cdot10^{-227}=5.282\cdot10^{-227}`$ bits per block.

The second 0.2084 construction replaces the matrix-building algorithm. The two 0.2085 computations share the matrix kernel. Both pairs use the same low-rank and Ritz routines and FLINT. A change of precision cannot detect all common-mode errors. No external spectra are loaded in any of these direct calculations.

### Passage to a finite block

The exact [coefficient test](tests/test_coefficients.py) expands the spin block of a tensor power between unnormalized Dicke layers with independent ket and bra indeterminates. It compares all 12,840 number-difference-compatible coefficients with the two binomial kernels after clearing denominators, including off-diagonal ones. It covers $`M=1,\ldots,9`$ at $`q=0.2072,0.2084,0.2085`$. An independent [dense test](tests/test_spin.py) works directly on one to six qubits with complex inputs, applies depolarization site by site and compares every spin block.

The uniform error estimate is analytic. Individual random spin terms can have trace above one. The argument bounds their norm by $`M+1`$ off the good event. It centers the affine approximation on the entire probability space before inserting any event restriction. After taking the expectation, the reference marginal fixes the flag difference. This gives a trace-distance bound $`10^{10}/M`$ for the decoded pair in the stated rectangle. With $`M=10^{240}`$ the entropy cost is at most $`1.868\cdot10^{-227}`$ bits. Subtraction from $`7\cdot10^{-227}`$ and division by $`M`$ give $`Q>5\cdot10^{-467}`$ qubits per channel use. Neither the finite tests nor any simulated block of that size is used in place of the uniform estimate.

### Lean and external assumptions

Lean 4.36.0 rechecks every named theorem in the four sources, with transcripts for [Cloner](evidence/cloner-axioms.txt), [Transfer](evidence/transfer-axioms.txt), [Entropy](evidence/entropy-axioms.txt) and [Rate](evidence/rate-axioms.txt). The [driver](audit/lean.py) rejects missing audit lines, unexpected axioms, warnings, admissions and transcript differences. The only reported dependencies are the standard axioms of propositional extensionality, classical choice and quotient soundness. Four theorems use none. The other 28 use all three.

The algebraic extension criterion concerns real weighted Gram sums. Translating this criterion to complex Choi operators and the operational capacity statement is a mathematical argument outside Lean. Entropy aggregation assumes matched lists and pointwise scalar estimates. The rate theorem takes the spectral, continuity, data-processing and coding inequalities as premises. Lean neither executes FLINT nor proves that the supplied spectra represent the physical channel.

### Independent supplementary results

The [archived two-point argument](notes/transfer.md) uses two spectra at different noise levels on a common input. The original archive digest, its 27 manifest hashes, selected numerical fields and rational corrections were checked against [Yu's deposit](https://zenodo.org/records/25074864). The historical diagonalizations were not repeated. The estimate at 0.208350005 remains conditional on their stated spectral hypotheses. It is not a dependency of the main result.

The [distance estimate](notes/extension-distance.md) and [Gaussian-pair calculation](notes/gaussian-pairs.md) concern restricted comparisons. Neither gives a converse for arbitrary quantum codes below one quarter. The Gaussian ceiling of approximately 0.21967 applies to a strictly positive limiting coherent information for that channel family.

## Reproduction

See the [commands in the README](README.md#reproduction). A quick run checks the elementary tests, saved interval records, rational budgets and Lean sources. Regeneration of the large intervals requires the spectral commands and can take tens of minutes per point on a single core. File digests check identity only. They are not substitutes for recomputing the residuals.
