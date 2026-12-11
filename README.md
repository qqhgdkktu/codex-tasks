# What is the exact quantum capacity threshold of the qubit depolarizing channel?

**The exact threshold remains open.** The computer-assisted bound is **0.2085 < q∗ ≤ 1/4**. We study the unassisted quantum capacity of the memoryless qubit depolarizing (depolarising) channel, [Open Quantum Problems C11](https://openquantumproblems.com/p/C11). The paper gives an explicit block length for the lower bound. Lean 4 verifies the algebraic criterion behind the upper bound at one quarter.

**Mikita Aharodni** · 12 December 2026 · Research note for technical review

**Direct calculation.** At total Pauli error probability $`q=0.2085`$, an independently computed interval for decoded coherent information lies strictly above zero. The [finite-block argument](notes/finite.md) gives $`Q(D_q)>5\cdot10^{-467}`$ qubits per channel use. Here $`M=10^{240}`$ is a sufficient block length. This proves existence at a very small rate and gives no practical code specification.

[English preprint](reports/depolarizing-threshold-en.pdf) · [Preprint PDF, Russian](reports/depolarizing-threshold.pdf) · [Editable Word, Russian](reports/depolarizing-threshold.docx?raw=true) · [English proof](notes/spectrum.md) · [Lean 4](formal/Cloner.lean) · [Verification report](AUDIT.md) · [По-русски](#по-русски)

## Problem and normalization

A single use applies a random Pauli operator. The probability of any nonidentity error is $`q`$, so each of $`X,Y,Z`$ occurs with probability $`q/3`$. Neither a side channel nor prior shared entanglement is available. The [PubPhys formulation](https://pubphys.com/problems/qi-quantum-shannon-theory-depolarizing-capacity-threshold) uses $`p`$ for our $`q`$.

```math
D_q(\rho)=(1-q)\rho+\frac q3(X\rho X+Y\rho Y+Z\rho Z)
         = t\rho+(1-t)I/2,\qquad t=1-4q/3.
```

```math
q_*=\sup\{q\in[0,3/4]:Q(D_q)>0\}.
```

In plain terms, how much independent noise can quantum error correction tolerate while still transmitting at a positive rate? At $`q=1/4`$ two receivers can have identical marginal channels. A successful quantum decoder for both would violate the no-cloning bound. For $`q<1/4`$ this obstruction disappears. Its disappearance does not supply a code. A positive coherent-information witness answers the question on only one side. Positivity at a finite length persists in a neighborhood by continuity. Postprocessing supplies all smaller noise levels.

| Parameter | Meaning | At the zero-capacity upper bound |
|---|---|---:|
| $`q`$ | Total nonidentity probability | $`1/4`$ |
| $`q/3`$ | Probability of each Pauli error | $`1/12`$ |
| $`1-t`$ | Weight of replacement by the maximally mixed state | $`1/3`$ |
| $`t`$ | Bloch-vector shrinkage | $`2/3`$ |

## Main arguments and evidence

1. **[A lower spectrum and one scalar trace deficit](notes/spectrum.md).** Construct the receiver and joint states in three residue sectors. Certify lower eigenvalue lists by Gram residuals, Ritz comparison and Weyl bounds. Charge all remaining trace, including the overflow flag, to an entropy error interval. The approximate eigensolver supplies a candidate basis only.
2. **[A finite block from a limiting sign](notes/finite.md).** Project to common output levels and forget the spin label before taking entropies. Centering cancels the first-order fluctuations. This yields a trace-distance estimate $`10^{10}/M`$ in the stated parameter rectangle. The [coding theorem](https://arxiv.org/abs/quant-ph/0304127) then converts a block sign into a rate.
3. **[Two-point transfer](notes/transfer.md).** Independently of the direct runs, a monotonicity argument using a thermal bath, Chebyshev approximation and a Gauss–Radau endpoint weight gives $`q_*>0.208350005`$ **conditional on the two archived spectral inputs** of [Yu](https://zenodo.org/records/25074864). The negative control bounds the variation of one witness. It says nothing about a converse for other inputs.
4. **[Distance from channels admitting two identical outputs](notes/extension-distance.md).** A separate analysis gives the fixed-noise exponent and the transition on the $`1/\sqrt n`$ scale. The distance is not a capacity formula. [Two displaced Gaussian states](notes/gaussian-pairs.md) explains why one simpler repetition construction stops earlier.

### Interval enclosures for the decoded channel

| Total error | Decoded coherent information in bits | Evidence |
|---|---:|---|
| 0.2055 | $`(3.63553384\pm0.00000000112)\times10^{-44}`$ | [256-bit log](evidence/2055.log) |
| 0.2072 | $`(6.339168321\pm0.000000000731)\times10^{-96}`$ | [448-bit log](evidence/2072.log) |
| 0.2084 | $`(6.3757\pm0.0000336)\times10^{-189}`$ | [736-bit log](evidence/2084.log) |
| 0.2085 | $`(7.1522794\pm0.0000000518)\times10^{-227}`$ | [864-bit log](evidence/2085.log) |

Each number is for a decoded **bosonic** output. Division by an appropriate finite qubit block length comes only after a transfer with an error bound. The repeat runs at [0.2084](evidence/shift-2084.log) and [0.2085](evidence/replay-2085.log) are documented in the [verification report](AUDIT.md). Recomputing a spectrum requires running the corresponding command.

## Reproduction

Tested with Python 3.12 and Lean 4.36.0. No GPU, credentials or paid service are needed. Run the following commands at the repository root.

~~~sh
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python audit/check.py
python audit/bounds.py
python -m audit.repeats
python audit/lean.py
~~~

The [test suite](tests) includes small Kraus sums for both convolution paths, a dense one-to-six-qubit spin calculation, 12,840 exact spin coefficients up to nine sites, normalization, mutation tests and Bell projection identities. The [rational ledger](audit/check.py) runs on the Python standard library alone. Install the version of Lean in [lean-toolchain](lean-toolchain) and place its binaries on PATH. The formalization uses only the bundled standard library.

### Full spectral calculations

~~~sh
python audit/bounds.py --rerun 2055
python audit/bounds.py --rerun 2072
python audit/bounds.py --rerun 2084
python audit/bounds.py --rerun 2085
python -m audit.shift
python audit/replay.py
~~~

The smaller checks and the spectral calculations are separate. A second construction at 0.2084 uses binomial translations in [shift.py](audit/shift.py). The [880-bit repeat](audit/replay.py) at 0.2085 varies the precision, factor cutoff and entropy evaluation while keeping the channel kernel. The [driver](audit/bounds.py) calls the spectral program, then checks the entire displayed ball against the endpoints of Table 1 with exact rational arithmetic. Without the rerun flag it only checks saved logs. The spectral program also tests the sign in Arb before rounding for display. A failed Gram bound or exhausted polar refinement aborts the run. The [proof and conventions](notes/spectrum.md) give the input parameters and the role of every cutoff.

### External records used for the two-point argument

~~~sh
curl -fL 'https://zenodo.org/api/records/25074864/files/mu800_supplement.zip/content' -o mu800_supplement.zip
python audit/check.py --archive mu800_supplement.zip
~~~

This command verifies the archive digest, its manifest and the transcribed fields without executing any code from the archive. It checks the corrections and budgets with exact fractions. It does not recompute the two historical spectra. Program A has a provenance-recorded rerun at $`t=0.7222`$ only. See [Yu's supplement](https://zenodo.org/records/25074864) for the original producer commands.

### Lean statements and scope

| File | Checked in Lean | Outside Lean |
|---|---|---|
| [Cloner.lean](formal/Cloner.lean) | Two marginals, real Gram extension iff $`4q\ge1`$ for $`q\le1`$, Bell monogamy, single-site identities | Choi correspondence, coding and asymptotic arguments |
| [Transfer.lean](formal/Transfer.lean) | Normalization, simulations, scalar bounds and implication from the polynomial estimates | Analytic continuation, quadrature and the spectral inputs |
| [Entropy.lean](formal/Entropy.lean) | Aggregation of pointwise entropy errors over matched lower spectra, scalar sign at 0.2085 under explicit hypotheses | Eigenvalue matching, logarithms, numerical deficits |
| [Rate.lean](formal/Rate.lean) | Arithmetic and ordered-ring implication of supplied spectral, continuity, processing and coding inequalities | Proof of the operator and entropy hypotheses |

The [audit driver](audit/lean.py) checks the coverage of all 32 named theorems, compares kernel elaboration output to the committed transcripts and permits only the standard axioms `propext`, `Classical.choice` and `Quot.sound`. None of the Lean statements asserts the exact capacity threshold.

## Literature and attribution

* [Shor and Smolin, p. 7](https://arxiv.org/pdf/quant-ph/9604006v2#page=7) ask the threshold question in fidelity units, $`f=1-q`$.
* [Ganesan, Appendix A.1](https://arxiv.org/pdf/2610.35579v1#page=27) reports a certified per-Pauli value 0.064966, hence total error 0.194898.
* [Ahmed et al., Theorems 2 and 6](https://arxiv.org/pdf/2609.39747v3#page=4) prove the symmetric-to-Gaussian limit and report a numerical witness at 0.2029161.
* [Henry, Theorem 3.1](https://zenodo.org/records/24990550) reports the mod-3 Fock–Gaussian comb at 0.2072. Our direct calculation uses the same input with a different receiver cutoff. [Patel](https://zenodo.org/records/25025347) reports 0.20745 at a specified block length.
* [Yu's finite calculation](https://zenodo.org/records/25074176) gives the finite-spin formula. [Yu's decoded-limit calculation](https://zenodo.org/records/25074864) reports 0.20835. At $`3(1-1/\sqrt{2})/4`$ the Gaussian limiting channel itself admits a symmetric extension by the [Gaussian channel criterion](https://arxiv.org/pdf/1904.02692#page=3). That limitation applies only to positive-limit witnesses.
* [Universal cloning](https://arxiv.org/abs/quant-ph/9705038) and [antidegradable qubit channels](https://arxiv.org/abs/1712.03399) supply context for the upper bound.

Artificial intelligence assisted the derivation, implementation, checks and writing. No peer review or priority is claimed. [Audit scope](AUDIT.md) and [document build](paper/README.md) are included. See the [BibTeX entry](CITATION.bib), [citation metadata](CITATION.cff) and [file digests](SHA256SUMS). The [archived computation and preprints](https://github.com/qqhgdkktu/depolarizing-threshold/tree/ed970b2983c2821b191a800a50ff1f408cdfde5d) identify the exact revision used for the numerical results.

## По-русски

[Препринт в PDF](reports/depolarizing-threshold.pdf) и [редактируемая версия Word](reports/depolarizing-threshold.docx?raw=true) содержат постановку задачи, доказательства, численные интервалы, ограничения и библиографию. Точный порог неизвестен. Доказанная с помощью интервальных вычислений нижняя граница составляет 0,2085. При суммарной вероятности ошибки 1/4 пропускная способность уже равна нулю. Формальное доказательство в Lean охватывает критерий двух одинаковых выходов и часть оценок. Спектральные интервалы проверяются отдельной программой.
