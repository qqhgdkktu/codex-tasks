# S3457 and the next Cassels–Tate pairing

**Mikita Aharodni**

15 December 2026 · Research note for technical review

**Can the next pairing prove rank one?** A nonzero value would do so. The value is still unknown. This calculation constructs a compatible shifted eight-cover, seven marked models and 28 quartic elements which meet the next three local norm conditions. The existence of norm preimages modulo squares follows from a separate argument. Explicit preimages in the degree-32 fields and the pairing evaluation remain open.

[Mathematical argument](NOTES.md) · [Verification log](logs/check.txt) · [Earlier multinorm reduction](../higher3457/NOTES.md) · [По-русски](#по-русски)

## Reproduction

Use SageMath 10.10 with PARI 2.17.4 and its Python environment. Keep this directory alongside `higher3457`, `mixed3457`, `rank3457` and `unbounded`. The commands below start in `sixteen3457`. Keep Python assertions enabled.

1. Ordinary Python 3.10 or later suffices for the 112 conic identities and the 672 local obstructions to setting a coordinate to zero.

   ~~~sh
   python3 -B simpleconics.py ..
   python3 -B sections.py
   python3 -B compare.py
   ~~~

2. For the stored inputs, first run `shasum -a 256 -c SHA256SUMS`. For all retained certificates, use Sage's Python as `python` on PATH. The checker uses a temporary directory. This step tests the eight shifted constants on a second set of points at all 77 places and regenerates the seven models for comparison by digest and specialization. It also checks the 28 intermediate norms and all 28 corrected quartic representatives.

   ~~~sh
   sh check.sh
   ~~~

3. To retain the seven models as JSON, specify a new directory. For a separate verification of only the norm calculations use the second command.

   ~~~sh
   sh check.sh --models /tmp/s3457-models
   sh check.sh --norms-only
   ~~~

4. To repeat the searches, including the auxiliary prime selection, rational norm decompositions and the 112 conics, use a fresh directory. Equivalent witnesses can differ if PARI selects another point on a conic. The search validates the generated witnesses by their identities.

   ~~~sh
   sh check.sh --generate /tmp/s3457-search
   ~~~

If the task root is elsewhere, pass its absolute path through `--root`. The two search and export directories must be new. No external service is needed.

The [initial run in stages](logs/regenerated.txt) and the [fresh generation log](logs/regenerate.txt) record separate computations. For the fresh run the seven model digests and 28 quadratic elements matched. Only 16 of the 112 conic representatives were identical. The new conic identities and corrected quartic representatives passed their own checks. Proposition 3 refers to the distributed conics. Its 672 certificates use primes at most 79. The regenerated witnesses need their own tests. In the fresh run the same search used primes up to 101. The [comparison program](compare.py) rechecks both sets of conic identities and the two lists of sections. [Comparison log](logs/comparison.txt) · [Second set](data/second-run.zip?raw=1).

## Reading the data

Indices in the JSON start at zero. The math in the [note](NOTES.md) numbers the four coordinates from one.

| File | Meaning |
| --- | --- |
| [factors.json](data/factors.json) | Rational norm factors and scales for mask 32 and each marked chart. |
| [solution.json](data/solution.json) | Eight rational factors for the shifted lift. The other factors are in [the earlier correction table](../higher3457/norm.json). |
| [aligned.json](data/aligned.json) | Multipliers for the seven charts and their ratios to the shifted lift. |
| [specialization.json](data/specialization.json) | Split prime, residue of the base generator and four nonsquare bits. Each chart gives a rank-four matrix. |
| [Seven explicit models](data/models.zip?raw=1) | One unmodified JSON file per mask. Compare the SHA-256 digest of each member with the next row. |
| [model-hashes.json](data/model-hashes.json) | SHA-256 of each generated model. Each file has four rows, each indexed by the 16 radical masks. A pair denotes the coefficients of 1 and the base square root. |
| [midnorm.json](data/midnorm.json) | Quadratic elements and their factorizations for the support test. |
| [conics.json](data/conics.json) | Solutions of the individual norm equations. The key is the chart mask followed by the target index and radicand index. |
| [sections.json](data/sections.json) | Keys give the mask, target index, radicand index and sign. Each coordinate has a split prime and the residue of the selected square root. |
| [quartic.json](data/quartic.json) | Primitive lattice witnesses for the first correction and the factors in the second correction. [checkquartic.py](checkquartic.py) reconstructs the quartic elements. |

The retained data concern the genus-two Jacobian of the rational Diophantine sextuple S3457. They establish no conclusion for the unrestricted rational Diophantine septuple problem. AI tools assisted with the mathematics, implementation and exposition. The new descent is not formalized in Lean and has not undergone external peer review.

## По-русски

Для сдвинутого накрытия построен согласованный подъём на семи картах. Найдены 28 элементов полей степени четыре. Для каждого проверены три оставшихся локальных условия нормы. Доказано существование прообразов по норме из полей степени 32 с точностью до квадратов. Для 168 конкретных квадрик исключены все 672 подстановки, при которых одна координата равна нулю. Сами квадрики разрешимы. Вычислить сами прообразы и спаривание Касселса — Тейта пока не удалось. Вывод о ранге 1 или невозможности продолжения S3457 отсюда не следует.
