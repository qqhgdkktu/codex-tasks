# What is the exact quantum capacity threshold of the qubit depolarizing channel?

**The quadratic test has the same threshold on four uses as on three.** For all complex inputs and operators, q₄ = q₃ ≈ 0.22139222157712458. The five-use result is **q₃ ≤ q₅ < 0.221702**. Whether five or six uses improve the test is open. Neither upper bound applies to the unrestricted quantum capacity threshold q∗.

**Mikita Aharodni** · 16 December 2026 · Research notes for technical review · [По-русски](#по-русски)

Here q is the total probability of a nonidentity Pauli error. For the unassisted quantum capacity of the memoryless qubit depolarizing (depolarising) channel, the bounds are **0.22139222157712458061741315580171 < q∗ ≤ 1/4** conditional on the transfer for the lower bound. That implication relies on [Dave Goel, §§2–3](https://github.com/david44hello/paper_depolarizing-capacity-quadratic-criterion/blob/a2293a937630467c832501e0b6d46089a644467e/paper_S013_v1.04.tex#L240-L335) and [Yi Yu, Lemma 1](https://zenodo.org/records/25136214). At 25% the capacity is zero by the cloning converse. The gap is the unresolved part of [Open Quantum Problems C11](https://openquantumproblems.com/p/C11).

The proof for three uses is independent of the Gaussian transfer. It is a computer-assisted mathematical argument with two finite calculations and a partial Lean 4 formalization. No external peer review is claimed.

| Research note | English | Русский | Verification |
|---|---|---|---|
| 16 Dec · [Four Uses Preserve the Three-Use Quadratic Threshold of the Qubit Depolarizing Channel](paper/four-use.tex) | [PDF](reports/four-use-en.pdf) | [Обзор](#по-русски) | [Proof checks](BLOCK-AUDIT.md) |
| 16 Dec · [A Five-Use Bound for the Qubit Depolarizing Channel and Tests on Six Uses](paper/five-use.tex) | [PDF](reports/five-use-en.pdf) | [Обзор](#по-русски) | [Proof checks](BLOCK-AUDIT.md) |
| 15 Dec · [Shorter Dicke Blocks for the Qubit Depolarizing Channel](paper/dicke.tex) | [PDF](reports/dicke-blocks-en.pdf) | [PDF](reports/dicke-blocks.pdf) · [Word](reports/dicke-blocks.docx?raw=true) | [Audit](DICKE-AUDIT.md) · [Lean](formal/Dicke.lean) · [ZIP](reports/dicke-blocks-reproducible.zip?raw=true) |
| 14 Dec · [The Exact Three-Use Quadratic Threshold for the Qubit Depolarizing Channel](paper/unrestricted.tex) | [PDF](reports/three-use-threshold-en.pdf) | [PDF](reports/three-use-threshold.pdf) · [Word](reports/three-use-threshold.docx?raw=true) | [Lean](formal/Cover.lean) · [Audit](COVER-AUDIT.md) |
| 14 Dec · [The Parity Threshold for Three Uses of the Qubit Depolarizing Channel](paper/parity.tex) | [PDF](reports/three-use-parity-en.pdf) | [PDF](reports/three-use-parity.pdf) · [Word](reports/three-use-parity.docx?raw=true) | [Lean](formal/Transition.lean) · [Audit](PARITY-AUDIT.md) |
| 12 Dec · [Positivity of the Quantum Capacity of the Qubit Depolarizing Channel](paper/preprint.tex) | [PDF](reports/depolarizing-threshold-en.pdf) | [PDF](reports/depolarizing-threshold.pdf) · [Word](reports/depolarizing-threshold.docx?raw=true) | [Spectral proof](notes/spectrum.md) · [Audit](AUDIT.md) |

[Technical appendices in Russian](reports/appendices-ru.pdf) · [LaTeX](paper/appendices-ru.tex) · [Appendix checks](audit/appendices/README.md)

[Reproduce the results](#reproduction) · [Source and document builds](paper/README.md) · [Lean statements](#lean-statements-and-scope) · [Citations](CITATION.bib)

## Problem and normalization

A single use applies a random Pauli operator. The probability of any nonidentity error is $`q`$, so each of $`X,Y,Z`$ occurs with probability $`q/3`$. Neither a side channel nor prior shared entanglement is available. The [PubPhys formulation](https://pubphys.com/problems/qi-quantum-shannon-theory-depolarizing-capacity-threshold) uses $`p`$ for our $`q`$.

```math
D_q(\rho)=(1-q)\rho+\frac q3(X\rho X+Y\rho Y+Z\rho Z)
         = t\rho+(1-t)I/2,\qquad t=1-4q/3.
```

```math
q_*=\sup\{q\in[0,3/4]:Q(D_q)>0\}.
```

In plain terms, how much independent noise can quantum error correction tolerate while still transmitting at a positive rate? At $`q=1/4`$ two receivers can have identical marginal channels. A successful quantum decoder for both would violate the no-cloning bound. For $`q<1/4`$ this obstruction disappears. Its disappearance does not supply a code. A positive coherent-information witness answers the question on only one side. Positivity at a finite length persists in a neighborhood by continuity. Postprocessing supplies all smaller noise levels. The full Pauli parameter also permits q between 3/4 and 1. This remaining segment is entanglement breaking. At q = 1, measuring a uniformly random Pauli axis and preparing the opposite eigenstate gives multiplier −1/3. Convex mixing with the completely mixed output at q = 3/4 covers the segment.

| Parameter | Meaning | At the zero-capacity upper bound |
|---|---|---:|
| $`q`$ | Total nonidentity probability | $`1/4`$ |
| $`q/3`$ | Probability of each Pauli error | $`1/12`$ |
| $`1-t`$ | Weight of replacement by the maximally mixed state | $`1/3`$ |
| $`t`$ | Bloch-vector shrinkage | $`2/3`$ |

## From three uses to six

The [four-use argument](reports/four-use-en.pdf) handles an exact zero by identifying 21 directions in the kernel of a correction map. An interval estimate controls the correction on the complement. This rules out a four-use improvement to the quadratic test.

The [five-use argument](reports/five-use-en.pdf) uses stationarity in both the vector and the operator. It gives the upper bound 0.221702, the reduction to a five-dimensional Hermitian matrix, and an exclusion radius of 1/2300 about the known padded critical triples. The cyclic-family proof covers arbitrary complex amplitudes in the specified sectors. On six sites the search and interval checks cover individual inputs and defined families. They leave the full space open.

The [technical appendices](reports/appendices-ru.pdf) include the independent-triple removal argument, the case of at most five nonzero coordinates in a local product basis on five sites, and additional families on six sites. The [appendix checks](audit/appendices/README.md) have separate platform requirements.

Both papers are computer-assisted preprints by Mikita Aharodni, developed with extensive OpenAI Codex assistance. Neither has been externally peer reviewed or formalized in Lean. See the [verification guide](BLOCK-AUDIT.md) and [input files](audit/blocks/).

## Exact threshold of the three-use quadratic test

Let Φ be the adjoint of three independent copies of the depolarizing channel. Define q₃ as the supremum of q at which some complex 8 by 8 output matrix L violates the operator inequality

~~~math
2\Phi(L)\Phi(L)^\dagger \preceq \Phi(LL^\dagger+L^\dagger L).
~~~

The [three-use preprint](reports/three-use-threshold-en.pdf) establishes two results at fixed length.

* **All input states.** The exact threshold q₃ equals the parity threshold computed in the [preceding note](https://github.com/qqhgdkktu/depolarizing-threshold/tree/3a7869c6a18d6b604e306536a5cefe42f381dd16). The equality ray is unique up to local unitaries, permutations and normalization. At the threshold every nonscalar equality case has a first vector proportional, in a suitable basis, to the sum of the three single-excitation words plus approximately 0.0963962977 times the all-ones word.
* **One qubit through three uses.** For q₃ ≤ q ≤ 3/4 and any deterministic qubit encoder and decoder, the entanglement fidelity at the maximally mixed input is strictly below (1 + 3/√2)/4 ≈ 0.78033009. This upper bound is not asserted to be tight. See Proposition 4 for the equality argument.
* **Scope.** The interval of width 10⁻³² and the algebraic degree concern q₃. An arbitrary transmission code may be much longer. No equality between q₃ and q∗ is known.

The proof uses a [real singular value decomposition](paper/chamber.tex) to reduce an arbitrary three-qubit ray to a point of a tetrahedron and a direction on a sphere. Near the possible equality axis, an exact block identity transfers the earlier parity result to mixed-parity rays. Away from the axis, a finite family of tangent intersections covers the curved boundary by convexity. Polarization then covers all amplitudes. Both the [integer Pauli calculation](audit/cover.cpp) and the [matrix-unit calculation](audit/alternative/basis.py) verify 180 angular nodes and 46,051 terminal tetrahedra. The [verification record](COVER-AUDIT.md) explains the analytic coverage and rounding bounds.

### The parity calculation used in the proof

For orthonormal inputs u and v, let T be three independent uses of the channel. The test seeks an output matrix Z with

~~~math
2|\operatorname{Tr}(ZC)|^2>\operatorname{Tr}[\rho(ZZ^\dagger+Z^\dagger Z)],
\quad \rho=T(uu^\dagger),\quad C=T(vu^\dagger).
~~~

The three-use test is a sufficient condition for a possibly much longer code. It gives no practical rate or block length at this endpoint. The lower witness improves the total error probability in [Goel, §6.6](https://github.com/david44hello/paper_depolarizing-capacity-quadratic-criterion/blob/a2293a937630467c832501e0b6d46089a644467e/paper_S013_v1.04.tex#L849-L886) by about 1.58 × 10⁻⁹. The optimization also establishes where this entire family stops.

~~~math
\begin{aligned}
q_A&=0.22139222157712458061741315580171,\\
q_A &< q_3 = q_{\rm par} < q_A + 10^{-32}, \qquad q_{\rm par}\leq q_*.
\end{aligned}
~~~

1. **Existence.** The [integer witness](audit/transition.py) uses two rays and an 8 by 8 matrix. The [Lean proof](formal/Transition.lean) recomputes both integer sums. The [Pauli calculation](audit/pauli.py) gives the same sign and independently reproduces Goel’s earlier tilted pair.
2. **Optimality within the class.** Local phases, flips and permutations reduce the problem to four ordered nonnegative amplitudes. Two [homogeneous determinants](audit/parity.py) exclude all but a small neighborhood. [Interval bounds on the Hessian](audit/curvature.py) prove that the three largest amplitudes coincide at the crossing.
3. **Exact value.** The [degree-87 polynomial H](evidence/H.txt) is given in ascending powers with one integer per line. Its unique root s in the corresponding squared visibility interval gives the threshold by the formula below. [Elimination](audit/algebraic.py) and an [independent determinant check](audit/orbits.py) establish the degree.
4. **Inner repetition codes.** Near this crossing the channel restricted to the two length-m repetition words is antidegradable exactly for m ≥ 13. The [rational comparisons](audit/check_repetition.py) and [extension proof](paper/repetition.tex) apply to this encoding restriction. They give no general converse for shorter blocks or other encoders.

~~~math
q_{\rm par}=\frac34(1-\sqrt{s}),\quad
H(s)=0,\quad
\left(1-\tfrac43(q_A+10^{-32})\right)^2<s<\left(1-\tfrac43q_A\right)^2.
~~~

## An explicit finite block at q = 0.2085

The [fourth preprint](reports/dicke-blocks-en.pdf) gives a Dicke input with **positive coherent information for every integer M ≥ 4.2 × 10¹³⁹** at 0 ≤ q ≤ 0.2085. At M = 8.4 × 10¹³⁹ the rate exceeds 2.9 × 10⁻²⁷⁵ qubits per use. These are sufficient lengths. The optimum is unknown.

[Yi Yu's condition C2](https://doi.org/10.5281/zenodo.25221988) uses a modified Dicke comb centered at 800. At the same limiting visibility 0.7213, a one-sided estimate gives a sufficient length of 7 × 10¹⁹⁸. Evaluating that input directly at visibility 0.722 gives 8.4 × 10¹⁹⁷. The shortest bound uses center 550 and different input and output cutoffs. The [audit](DICKE-AUDIT.md) reports both spectral methods and the scope of the twelve Lean checks. The general threshold remains open.

### Earlier finite block

The 12 December preprint gives a complementary result. A direct spectral calculation and an analytic error estimate yield a rate above 5 × 10⁻⁴⁶⁷ qubits per channel use with a sufficient block length of 10²⁴⁰. The rate estimate is evaluated at 0.2085. It extends to smaller q by adding noise at the receiver. The new lower witness uses a different proof.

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

Tested with Python 3.12, Lean 4.36.0 and Apple Clang 21. The three-use cover and its tests require a C++17 compiler supporting signed 128-bit integers (Clang or GCC). Set CXX to the compiler executable if needed. No GPU, credentials or paid service are needed. From the root of [mathematical-proofs](../../), enter the C11 directory first. Run all subsequent commands from there.

~~~sh
cd tasks/depolarizing-threshold
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest discover -s tests -v
python audit/certificate.py
python audit/run_cover.py
python audit/check.py
python audit/bounds.py
python -m audit.repeats
python audit/lean.py
~~~

For the two follow-up papers install `python -m pip install -r audit/blocks/requirements.txt` and run `python -B audit/blocks/check.py four upper`. The [block audit](BLOCK-AUDIT.md) gives the full verification procedure.

For the fourth preprint, follow the [Dicke verification guide](DICKE-AUDIT.md). Start with `python audit/dicke.py` for the exact length budgets, then run `python audit/edge.py --case compact` and `python audit/dicke_alternative.py` for the two spectral calculations.

For the proof beyond the parity class, run **python audit/run_cover.py**. The option **--primary** uses only the Python standard library and a C++ compiler. The complete run adds the alternative basis and a numerical check against Kraus operators. [Cover.lean](formal/Cover.lean) checks selected scalar and geometric arguments. The programs that construct and check all matrices run outside Lean.

For the lower sign alone run **python audit/transition.py** with the standard library. The nine calculations in **python audit/certificate.py** verify the [underlying parity and repetition results](PARITY-AUDIT.md), including two reconstructions of the determinant polynomials.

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
| [Dicke.lean](formal/Dicke.lean) | Scalar one-sided comparison, visibilities, remainder arithmetic and seven length or rate budgets | Spin decomposition, expansion, evaluation of moments and spectra, entropy and coding arguments |
| [Cover.lean](formal/Cover.lean) | Chamber inequalities, arc interpolation, bisection, polar cap identity, truncation and the conditional quadratic error bound | State reduction, actual matrix entries and residual checks, fidelity proof |
| [Transition.lean](formal/Transition.lean) | Visibility, orthogonal input rays, channel entry sums, strict transition and two rational margin bounds at the new endpoint | Channel interpretation, Gaussian extraction, parity optimum, capacity |
| [Cloner.lean](formal/Cloner.lean) | Two marginals, real Gram extension iff $`4q\ge1`$ for $`q\le1`$, Bell monogamy, single-site identities | Choi correspondence, coding and asymptotic arguments |
| [Transfer.lean](formal/Transfer.lean) | Normalization, simulations, scalar bounds and implication from the polynomial estimates | Analytic continuation, quadrature and the spectral inputs |
| [Entropy.lean](formal/Entropy.lean) | Aggregation of pointwise entropy errors over matched lower spectra, scalar sign at 0.2085 under explicit hypotheses | Eigenvalue matching, logarithms, numerical deficits |
| [Rate.lean](formal/Rate.lean) | Arithmetic and ordered-ring implication of supplied spectral, continuity, processing and coding inequalities | Proof of the operator and entropy hypotheses |

The [audit driver](audit/lean.py) checks the coverage of all 72 named theorems, compares kernel elaboration output to the committed transcripts and permits only the standard axioms `propext`, `Classical.choice` and `Quot.sound`. None of the Lean statements asserts the exact capacity threshold.

## Literature and attribution

* [Shor and Smolin, p. 7](https://arxiv.org/pdf/quant-ph/9604006v2#page=7) ask the threshold question in fidelity units, $`f=1-q`$.
* [Ganesan, Appendix A.1](https://arxiv.org/pdf/2610.35579v1#page=27) reports a certified per-Pauli value 0.064966, hence total error 0.194898.
* [Ahmed et al., Theorems 2 and 6](https://arxiv.org/pdf/2609.39747v3#page=4) prove the symmetric-to-Gaussian limit and report a numerical witness at 0.2029161.
* [Henry, Theorem 3.1](https://zenodo.org/records/24990550) reports the mod-3 Fock–Gaussian comb at 0.2072. Our direct calculation uses the same input with a different receiver cutoff. [Patel](https://zenodo.org/records/25025347) reports 0.20745 at a specified block length.
* [Yu's finite calculation](https://zenodo.org/records/25074176) gives the finite-spin formula. [Yu's decoded-limit calculation](https://zenodo.org/records/25074864) reports 0.20835. At $`3(1-1/\sqrt{2})/4`$ the Gaussian limiting channel itself admits a symmetric extension by the [Gaussian channel criterion](https://arxiv.org/pdf/1904.02692#page=3). That limitation applies only to positive-limit witnesses.
* [Yu, Lemma 1](https://zenodo.org/records/25136214) treats the Gaussian positivity problem. [Goel, §§2–3 and 6](https://zenodo.org/records/25162753) gives the quadratic criterion and a three-use witness at 0.22139222. Both are preprints. The validity of the capacity implication depends on the transfer argument.
* [Universal cloning](https://arxiv.org/abs/quant-ph/9705038) and [antidegradable qubit channels](https://arxiv.org/abs/1712.03399) supply context for the upper bound.

Artificial intelligence assisted the derivation, implementation, checks and writing. No peer review or priority is claimed. [Audit scope](AUDIT.md) and [document build](paper/README.md) are included. See the [BibTeX entry](CITATION.bib), [citation metadata](CITATION.cff) and [file digests](SHA256SUMS). The [original archived computation and preprints](https://github.com/qqhgdkktu/depolarizing-threshold/tree/ed970b2983c2821b191a800a50ff1f408cdfde5d) identify the exact revision used for the December 12 spectral results.

## По-русски

Из корня [общего репозитория](../../) перейдите в каталог проекта командой `cd tasks/depolarizing-threshold`. Команды проверки приведены в [Reproduction](#reproduction).

**Общий порог квантовой пропускной способности остаётся открытым.** Для квадратичного критерия на трёх независимых применениях канала найден точный порог без ограничений на чётность или вещественность входов. Он равен ранее найденному порогу для входов фиксированной чётности. Это алгебраическое число степени 174. В [работе о четырёх применениях](reports/four-use-en.pdf) доказано q₄ = q₃. Для улучшения результата в рамках критерия потребуется как минимум пять применений.

В [работе о пяти и шести применениях](reports/five-use-en.pdf) получена оценка **q₃ ≤ q₅ < 0,221702**. В точке q₃ исключены нарушения на расстоянии до 1/2300 от критической тройки с произвольной парой, с учётом локальных унитарных преобразований и перестановок. Проверены целые семейства с циклической симметрией и отдельные входы на пяти и шести кубитах. Равенство q₅ = q₃ и общий шестикубитный случай остаются открытыми. [Как перепроверить](BLOCK-AUDIT.md). Новые доказательства подготовлены с существенной помощью OpenAI Codex. Внешней рецензии и формализации этих работ в Lean пока нет.

В [приложениях на русском языке](reports/appendices-ru.pdf) разобраны удаление независимой тройки и все 201 376 наборов из пяти базисных слов на пяти кубитах. Ограничение относится к числу ненулевых координат в одном произведении локальных ортонормированных базисов. В приложениях D и E рассмотрены дополнительные семейства на шести кубитах. [Код и условия проверки](audit/appendices/README.md).

При суммарной вероятности ошибки Паули q = 0,22139222157712458061741315580171 проверено строгое нарушение неравенства. Вывод о положительной скорости опирается на аналитические результаты Юя и Гоэла. При q = 1/4 пропускная способность равна нулю. Точная граница для трёх применений и оценка верности передачи одного кубита доказаны отдельно от перехода к асимптотической пропускной способности.

* **Более короткие блоки Дикке.** При q ≤ 0,2085 получена положительная когерентная информация для любого целого M ≥ 4,2 × 10¹³⁹. Минимальная длина неизвестна. [Русский PDF](reports/dicke-blocks.pdf) · [Word](reports/dicke-blocks.docx?raw=true) · [Английский препринт](reports/dicke-blocks-en.pdf) · [Проверки](DICKE-AUDIT.md) · [Архив](reports/dicke-blocks-reproducible.zip?raw=true).
* **Все трёхкубитные состояния** — [русский PDF](reports/three-use-threshold.pdf), [редактируемый Word](reports/three-use-threshold.docx?raw=true), [английский препринт](reports/three-use-threshold-en.pdf), [проверки](COVER-AUDIT.md), [Lean](formal/Cover.lean).
* **Расчёт для заданной чётности** — [русский PDF](reports/three-use-parity.pdf), [Word](reports/three-use-parity.docx?raw=true), [английский препринт](reports/three-use-parity-en.pdf), [проверки](PARITY-AUDIT.md).
* **Явная оценка скорости при q = 0,2085** — [русский PDF](reports/depolarizing-threshold.pdf), [Word](reports/depolarizing-threshold.docx?raw=true), [английский препринт](reports/depolarizing-threshold-en.pdf), [версия от 12 декабря](https://github.com/qqhgdkktu/depolarizing-threshold/tree/f43a872b1b9c20f501797c670a5201db5098c95c).

Автор — Mikita Aharodni. В работе применялись инструменты ИИ. Формализация в Lean частичная. Внешнего рецензирования не было. [Команды для воспроизведения](#reproduction).
