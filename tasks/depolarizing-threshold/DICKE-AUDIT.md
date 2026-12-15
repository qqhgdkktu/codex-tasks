# Shorter Dicke blocks for the qubit depolarizing channel

Mikita Aharodni · Research note 4 · 15 December 2026 · Preprint for technical review

[English paper](reports/dicke-blocks-en.pdf) · [Русская версия](reports/dicke-blocks.pdf) · [Редактируемый Word](reports/dicke-blocks.docx) · [BibTeX](CITATION.bib) · [Reproduction archive](reports/dicke-blocks-reproducible.zip?raw=true)

For total nonidentity Pauli probability **q ≤ 0.2085**, the shifted input has positive coherent information at **every integer M ≥ 4.2 × 10¹³⁹**. The block at M = 8.4 × 10¹³⁹ gives the rate bound Q > 2.9 × 10⁻²⁷⁵ qubits per channel use. Both statements concern the unassisted memoryless channel with visibility t = 1 − 4q/3. They leave the minimum length and the full capacity threshold open. The separate three-use and four-use quadratic thresholds are outside this paper.

The comparison starts from [Yi Yu's condition (C2) and Sections 10–11](https://doi.org/10.5281/zenodo.25221988). At fixed C2 input, fixed limiting visibility 0.7213 and the same lower entropy endpoint, the sufficient length decreases from 10^199.52 to 7 × 10^198. At the target visibility 0.722 it becomes 8.4 × 10^197. The much smaller main length uses a changed center and new finite cutoffs. The C2 calculation uses fresh intervals. No Yu scripts, state data or eigenvalues are required.

## Verification record

For this catalogue revision, the exact scalar transcript matched the archived fractions. All 48 tests in the C11 directory passed, including the nine in this note. The aggregate Lean audit checked 72 declarations, including the twelve in [Dicke.lean](formal/Dicke.lean). Both main spectral programs were rerun on the candidate files. The primary and alternative enclosures both lie strictly inside (4.80420, 4.80421) × 10⁻¹³⁵ bits. The remaining rows below link to the preparation runs included in the archive.

## Review sequence

1. Read Sections 2–4 for the exact mixture, the sign of the test in Lemma 2 and the uniform remainder. The expectation of projectors dominates the outer product of the mean. Retaining this inequality is essential.
2. Run the exact scalar check for Section 5. The constants for each of the three centers use separately normalized residue classes. The estimate uses the fixed lower length in the denominator after accounting for the constant tail term.
3. Rebuild the limiting spectra in Section 6, starting with **compact**. [The spectral guide](notes/dicke-spectrum.md) describes the checks and the unsuccessful preliminary root isolation.
4. Inspect the seven strict gaps, the single-block rate deductions, and degradation to smaller noise. The spectral calculations take most of the computation time. No program constructs an array of size M.
5. Check the Lean declarations against their hypotheses. The analytic proof is needed in addition to the scripts.

## Reproduction

Run commands from `tasks/depolarizing-threshold/` or the extracted `dicke-blocks/` directory. Each directory has its own checksum manifest. Tested with Python 3.12.12, python-flint 0.9.0 (FLINT 3.6.0), NumPy 2.3.5 and Lean 4.36.0 on macOS arm64. NumPy is needed for the small dense qubit tests only. The Python scripts read no archived spectra. No network is needed once the tools are installed.

~~~sh
shasum -a 256 -c SHA256SUMS
python3 -m venv .venv
. .venv/bin/activate
python -m pip install -r requirements.txt
python audit/dicke.py
python -m unittest discover -s tests -p test_dicke.py -v
python audit/dicke_lean.py
~~~

The Lean script calls the lean executable on PATH and checks version, diagnostics and the complete printed axiom list against [the baseline](evidence/dicke-axioms.txt). With elan the supplied lean-toolchain selects the version. The [Lean source](formal/Dicke.lean) imports Std only. Its twelve statements check a scalar implication for one test, rational constants, remainder arithmetic and seven length or rate budgets. Lean does not derive the channel identity, Taylor expansion, input moments, spectra, conditional entropy continuity or coding theorem.

### Full spectral calculations

~~~sh
set -e
python audit/edge.py --case compact
python audit/dicke_alternative.py
python audit/edge.py --case compact --guard
for test_case in control wide edge direct baseline
do
  python audit/edge.py --case "$test_case"
done
~~~

The default is serial. On a POSIX system with sufficient memory, add **--jobs 3** to either spectral program to process the three residues in separate workers. They share the precomputed table via fork. The archived runs used two workers for baseline and three for the other primary cases and the alternative. Allow several minutes per large case. Exact wall times and narrow printed radii may vary. Each interval test must end with PASS and exit successfully. The control explicitly requires a negative sign.

| Case | t | Center | N, D | Required open interval in bits | Evidence |
| --- | ---: | ---: | --- | --- | --- |
| compact | 0.722 | 550 | 1350, 1155 | (4.80420, 4.80421) × 10⁻¹³⁵ | [primary](evidence/dicke-compact.log) · [guard](evidence/dicke-guard.log) · [second method](evidence/dicke-alternative.log) |
| wide | 0.722 | 550 | 1900, 1629 | (4.80420, 4.80421) × 10⁻¹³⁵ | [log](evidence/dicke-wide.log) |
| control | 0.722 | 500 | 1350, 1155 | (−4.53, −4.51) × 10⁻¹²³ | [log](evidence/dicke-control.log) |
| direct | 0.722 | 800 | 1900, 1629 | (4.88319, 4.88320) × 10⁻¹⁹³ | [log](evidence/dicke-direct.log) |
| edge | 0.7213 | 800 | 1900, 1629 | (5.98573, 5.98574) × 10⁻¹⁹⁴ | [log](evidence/dicke-edge.log) |
| baseline | 0.722 | 960 | 2100, 1950 | (7.15227, 7.15229) × 10⁻²²⁷ | [log](evidence/dicke-baseline.log) |

The [rational transcript](evidence/dicke.log) gives the coefficients, moment bounds and exact ratios of available to claimed gaps. The [nine regression tests](tests/test_dicke.py) cover exact polynomial factors, normalization, direct dense qubit calculations, raw Kraus sums, two input-weight calculations, spectral residuals, consistency of spectral and length parameters, and rejection of invalid premises. See [test output](evidence/dicke-tests.log). Tests supplement the proof.

## Rebuilding the papers

The English entry point is [paper/dicke.tex](paper/dicke.tex) with [its opening section](paper/dicke-results.tex). The companion is built from [Russian Markdown](paper/dicke-ru.md) using [the Word generator](paper/dicke_ru.py). Tested with Tectonic 0.17.0, Pandoc 3.8.3, python-docx 1.2.0 and LibreOfficeDev 26.8.0.0.alpha0. Word uses native equations, tables, page fields and footnotes.

~~~sh
mkdir -p build
tectonic --outdir build paper/dicke.tex
python -m pip install python-docx==1.2.0
python paper/dicke_ru.py
soffice --headless --convert-to pdf --outdir build reports/dicke-blocks.docx
~~~

The English engine writes build/dicke.pdf. The Russian PDF is a render of the supplied Word file. Rebuilding the Word file overwrites reports/dicke-blocks.docx, so check the supplied hashes first. Document timestamps and font substitution can change hashes and pagination. The supplied PDFs have eight and ten A4 pages respectively.

## Provenance and review status

The author is Mikita Aharodni. The modified comb and C2 data come from Yi Yu. The [first research note](https://github.com/qqhgdkktu/depolarizing-threshold/blob/c396ef6f771e432eb99e3e8458dbebfa7a4c610d/paper/preprint.tex#L157-L241) provides the earlier finite-input comparison. OpenAI Codex assisted with the derivation, parameter search, software, checks and writing. The two spectral paths share FLINT. No independent peer review is claimed.
