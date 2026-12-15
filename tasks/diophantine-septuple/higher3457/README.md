# Explicit lifts and a multinorm reduction for S3457

**Does this determine the next Cassels–Tate pairing?** The value remains unknown. For the shifted covering, seven of the 64 specified fields suffice for the four norm conditions, and six cannot suffice. This minimum applies only to the listed family of fields.

Mikita Aharodni, 15 December 2026. Working note for technical review.

[Mathematical argument](NOTES.md) · [Earlier eight-descent](../mixed3457/mixed.pdf) · [Four-descent](../rank3457/descent.pdf) · [Independent checks](logs/audit.txt) · [Replay log](logs/full.txt) · [По-русски](RESULT-RU.md)

## Two different coverings

For the original covering, the linear system has 776 equations, 632 variables and rank 617. The [solution](solution.json) determines local constants on two charts, with the geometric interpretation supplied by the earlier eight-descent. The [fiber models](models.json) represent the data over two degree-32 fields. Among the prescribed norm sources for this covering no nonzero Selmer vector survives.

After translation by the first residual class, the only nonzero candidate is mask 112. Its four coordinates can be represented modulo squares by products of norms from [seven fields](optimum.json). The [lower-bound certificate](audit/minimum.py) uses eight primes. The passage from local to global representation uses a written duality argument. The models on the original covering cannot be substituted for a lift on the shifted covering. The [subsequent calculation](../sixteen3457/) constructs a compatible shifted lift and intermediate norm representatives. Explicit norm preimages in degree 32 are still missing.

The rank of the genus-two Jacobian remains between one and three. The dimension in the [earlier calculation of logarithmic directions](../torsion3457/orbits.pdf) is still 48 or 49. The argument does not decide the existence of a seventh entry.

## Verification

Run the following inside this directory with the SageMath 10.10 bin directory first on PATH. Both `python` and `python3` must resolve to the intended interpreters. The driver prints the SageMath and PARI versions.

~~~sh
shasum -a 256 -c SHA256SUMS
sh check.sh
~~~

The read-only audit checks the retained data, including the 77 input places, 100 further split controls and 256 comparisons of the two fibers. To reproduce the lower bound alone, use ordinary Python.

~~~sh
python3 -B audit/minimum.py ..
~~~

In a **separate working copy**, regenerate the JSON files and audit the new output.

~~~sh
R="$(cd .. && pwd)" sh replay.sh
sh check.sh
~~~

The conic solver may return other valid constants. A replay writes its own files and may change their checksums. The supplied checksums cover the retained copy. AI tools assisted with the mathematics, programs and checks. The higher descent is not formalized in Lean and has not been externally peer-reviewed.
