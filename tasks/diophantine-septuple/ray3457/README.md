# Successive norm lifts for S3457

**Mikita Aharodni** · 16 December 2026 · Research note for technical review

[Six-page note](ray.pdf) · [LaTeX](ray.tex) · [Finite calculation](raycheck.py) · [Transcript](raycheck.log)

Assume the local input of the [corrected octic calculation](../ideals3457/README.md). Given a solution of the initial quadratic norm equation, a ray class argument bounds the number of additional prime ideals needed to correct it. Proposition 2 permits four inert primes. Proposition 3 gives a bound of three when a split auxiliary prime is allowed. The support of the initial solution and the sizes of these primes are unrestricted.

The finite calculation covers 256 affine pairs with 1,024 target vectors each. It checks the required independence assertions in the indicated models. The existence argument uses weak approximation, reciprocity and Chebotarev. The finite calculation alone does not establish those steps.

Use Python 3.11 or later with assertions enabled in this directory.

~~~sh
python3 -B raycheck.py .. | cmp raycheck.log -
~~~

The parent directory supplies the earlier model files under `upper3457`, `fibres3457` and `unbounded`. Sections 5 and 6 give the two elements of degree 16 and test both degree-32 candidates. The [worked example](../lift00/README.md) records two explicit lifts and their local obstructions. These results leave the next global Cassels–Tate pairing unevaluated. The [quadratic height argument](../quadratic3457/README.md) is independent of these norms.

AI tools assisted with this note and its checks. It has not been externally reviewed.
