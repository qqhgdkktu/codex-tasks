# Verification of the descent on S3457

**Mikita Aharodni · 13 December 2026**

This record accompanies [the preprint](descent.pdf). It describes arithmetic checks of a computer-assisted argument. The existence of a seventh entry, the exact rank over the rationals and the value of the mixed Cassels–Tate pairing in §10 remain open in this work.

## Inputs and dependence

The calculations use the [six fractions](../unbounded/S3457.csv), the [elliptic sieve](../unbounded/elliptic/) and the [two-Selmer certificate](../unbounded/genus2/certificates/fast_cert.json) of the [preceding paper](../unbounded/extensions.pdf). Run the two [verification commands](README.md#reproduction-from-a-clone) in sequence. The second command reuses the elliptic sieve and the genus-two data. Running it alone does not establish all the premises of the first paper. Both calculations assume the geometric statements cited in the papers and the correctness of the arithmetic libraries.

## Arithmetic checks

| Test | Result and comparison |
|---|---|
| Good reduction | At 139 and 149 the possible classes of a half lie in the known subspace. At 4799, 111821 and 172969 the group orders are 22937600, 12500303872 and 29934682112. The [direct computation](logs/powers.log) and [SageMath divisor arithmetic](logs/crosscheck.log) agree. |
| Four-descent | Each residual system ([first](logs/affine1.log), [second](logs/affine2.log)) has 358 equations in 360 variables. The ordinary and augmented ranks are both 353. The minimum precision margins are 65 and 61. The 128 solutions per marked model give eight lifts after the marking is forgotten. The real condition is justified by reciprocity in §6. |
| Inconsistent system | In the [S3348 control](logs/control.log) the ranks are 77 and 78 for 82 equations in 84 variables. The same procedure detects the obstruction. |
| Surjectivity | Two implementations check all 127 nonzero classes at the eight specified primes. The [binary calculation](check_binary.py) uses the same Selmer inputs. The conclusion about isogenies uses the argument in §7. |
| Quadratic divisors | The [enumeration](logs/divisors39.log) visits 1,194 lattices, with 66,194 final tests and nine surviving primitive supports. None gives a rational lift. All 13 [positive controls](logs/controls.log) pass the modular sieves. The height is that of a primitive quadratic polynomial. |
| Quadratic fields | [SageMath](crosscheck.py) and [binary elimination](check_binary.py) check the norm conditions. The [twist table](twists.csv) gives seven rank-one twists. Independence over the compositum does not establish a second independent class over the rationals. |

The [two quadratic models](quadratic/quadratic-descent.md) and eight norm identities supply inputs to a further pairing calculation. The required global functions and their local evaluations have not been computed. The [search on 96 coverings](cover-search/) tests specified projective coordinates at finite heights and plays no role in the rank bound. An additional run reproduced all 14 search and control logs byte for byte, including the 263 local subspace checks.

## Formal verification and review

The [Lean file](formal/Masks.lean) checks four finite tests and an order factorization statement. Four declarations use only `propext` and the fifth uses no axioms, as recorded in the [axiom report](logs/lean.log). The identification of the tables with the geometric problem, local solubility, global descent, the height argument and the Cassels–Tate theory are outside these declarations.

The [run record](logs/summary.log) reports exact tests of the supplied data. Independent arithmetic checks share the sextuple and some witnesses. AI tools assisted the derivation, implementation and an additional review of the proofs. No external peer review is claimed.
