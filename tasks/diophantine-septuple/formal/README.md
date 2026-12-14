# Formal statements in Lean 4.36.0

Run `python3 formal/audit.py` from the repository root with the pinned
`lean` on PATH. Only the Lean standard library is needed. The
[recorded output](axioms.txt) includes the host platform in its first line.

The [definition](Septuple.lean) `Septuple.OpenProblem` asks for a list of
length seven with nonzero, distinct entries and `Pairwise Edge`.
An edge is an existential statement over `Rat`, so a zero root is allowed.
No theorem asserts or negates `OpenProblem`.

## Statements and hypotheses

| Name in [Septuple.lean](Septuple.lean) | What the kernel checks |
|---|---|
| `row_sound`, `certificate_sound` | Successful Boolean checks of supplied rational roots imply the corresponding edges. The certificate alone does not assert distinctness or exclude zero entries. |
| `six_with_zero` | The explicit list has length six and is a valid tuple. One designated radicand vanishes. |
| `twenty_edges` | The seven listed entries of Gibbs are distinct and nonzero. The two six-element lists obtained by deleting entry 6 or 7 are valid. |
| `no_residue_five`, `missing_edge`, `gibbs_not_tuple` | An integer square cannot be 5 modulo 13. The reduced numerator for the remaining pair has this residue. The given seven entries fail. |
| `cross_identity`, `unique_zero_pair` | If $uv=wt=-1$, the product of the four cross radicands is a negative square or zero. If $u\ne w$ and $v\ne w$, the four cross edges are impossible. |
| `regular_unique`, `irregular_required` | For $x\ne\pm1$ and fixed $y$, at most one $z$ satisfies $x+y+z+xyz=0$. Among two distinct choices at least one fails. |

| Name in [Konavle.lean](Konavle.lean) | What the kernel checks |
|---|---|
| `norm_identity` | A polynomial identity for every rational $t$ in the notation of the [family calculation](../families/README.md#1-a-necessary-square). |
| `norm_pair` | Given $d^2=F(u^2)$ and the two displayed undivided equations for $x,y$ in the theorem statement, their product satisfies the norm equation. |
| `last_square` | With the same hypotheses, $n(u^2)\ne0$ and $1+xy=r^2$ imply $\Psi(u^2)=(p(u^2)n(u^2)r)^2$. This gives a necessary square. |

Here `d` is the affine parameter denoted by $w$ in the Russian preprint.
The last three results do not assert that all seven entries are defined,
nonzero or distinct.

| Name in [Revision.lean](Revision.lean) | What the kernel checks |
|---|---|
| `four_primes`, `norm_prime` | Two implications between binary equations used in Theorem 3A and Proposition 3B. Derivation of the equations from the local arithmetic is external. |
| `all_abscissas`, `odd_character`, `nonsquares` | The projective doubling test for all 283 finite abscissas and the two Euler-criterion calculations for 50 and 229. |
| `torsion_preimage` | The preimage of the 16 local torsion words among 128 given words consists of 0, 1, 72 and 73. |
| `functional_agrees`, `local_parity` | The 283 character computed from the eight residues agrees with the sum of three local bits. The local word has parity equal to the difference of the two signs. |
| `reduced_bit`, `signs_agree` | For an eligible reduced abscissa or infinity, compatibility of the supplied local and character data implies that the first two signs agree. |

The supplied binary columns and the interpretation of the reduction as a
Kummer character are hypotheses of the mathematical argument. No theorem
constructs the Selmer group or proves the external dyadic disk estimates.

### Supplement on four Konavle covers

| File and number of theorems | Scope |
|---|---|
| [Division.lean](Division.lean) (13) | `saturated` and `four_torsion` control the ambiguity when taking halves twice. `two_divisions` retains the local torsion term. |
| [Odd.lean](Odd.lean) (31) | Under the reduction tests, `global_2048` proves divisibility by 2,048 up to one sign. `local_agreement` uses the obstruction to divisibility of twice the control point. `coefficient_congruence` also assumes the specified global two-torsion. |
| [Residual.lean](Residual.lean) (29) | `no_ninth` uses the local index and depth hypotheses. `four_cosets` checks the four preimage tables. `maximal_division`, `residual_class` and `filtered_class` pass to a global class under the stated map, disk and pairing hypotheses. |

The list in `filtered_class` is empty on 849 and contains 32 on 561,
96 on 769 and 32, 80, 112 on 4096. The condition `filter849` imposes
a pairing hypothesis only on 849. These theorems concern abstract
abelian groups and given finite data. The arithmetic realization of the
maps, the quartic equations and the last six places in §7 of the
[supplement](../report/konavle.pdf) are outside the formal proof.
See [arithmetic checks](../families/REPRODUCE.md) for the corresponding
computations.

The script compiles all six files, checks coverage by `#print axioms` and
rejects dependencies outside propositional extensionality (`propext`),
quotient soundness (`Quot.sound`) and classical choice (`Classical.choice`).
It also checks the present source files for placeholders and unexpected
diagnostics. The [large enumerations and rank and height arguments](../AUDIT.md)
are outside these 97 theorems.

### Supplement on 769

Run `python3 case769/check_lean.py` at the repository root. It recompiles
[Residual.lean](Residual.lean) and [Obstruction.lean](../case769/Obstruction.lean).
The [second audit](../case769/lean-audit.txt) repeats 29 statements and
adds 14. At this stage there are 111 distinct statements in seven files. The theorem
`exclude769` assumes `represents` and the reciprocity input in `LocalData`.
The theorem `remaining_cases` also assumes `filter849`. Neither result
formalizes the construction of the auxiliary curve or the computation of
Hilbert symbols. See [the note](../case769/konavle-769.pdf) for those steps.

### Supplement on 561

Run `python3 case561/check_lean.py` from the repository root. The
[third audit](../case561/lean-audit.txt) checks the two preceding
files and [Cover561.lean](../case561/Cover561.lean). It repeats 43
statements and adds 11, for a total of 122 distinct statements across
the eight files. The new results include the residue computation at 17,
the parity test and the conditional implication `only4096`. The latter
assumes the arithmetic interpretation and reciprocity for both covers
and the filter on 849. The [note on 561](../case561/konavle-561.pdf)
supplies the geometric argument. The finite computations take place in
[SageMath](../case561/AUDIT.md).

### Supplement on 4096

Run `python3 case4096/check_lean.py` and `python3 case4096/compare_tables.py`
from the repository root. The [fourth audit](../case4096/lean-audit.txt)
repeats 54 statements and adds 38 in [Cover4096.lean](../case4096/Cover4096.lean).
The total across nine files is 160 distinct statements. The checks cover
finite residue norms, dyadic congruences, the two rows of signs and the
conditional counting argument for the rank bound. The theorem `only849`
leaves word 32 on 849 under the stated assumptions. The theorem
`four_covers` requires the additional hypothesis `filter849`. The
[norm implication](../case4096/konavle-4096.pdf) and the identification
of the finite tables with the number-field data are [external inputs](../case4096/AUDIT.md).

### Direct obstruction on 849 and the four-cover implication

Run `python3 konavle/check_lean.py` from the repository root. The [fifth audit](../konavle/lean-audit.txt) covers 104 declarations, including 12 added in [Cover849.lean](../konavle/Cover849.lean). The combined total is 172 distinct statements in ten files. The new checks include the selector, three dyadic conic identities, the odd residues, the local parity and the implication `Cover849.all_four`. The latter requires the abstract group and localization data, initial divisibility, local division and the arithmetic interpretation of all four obstructions. It has no separate pairing filter on 849. The [proof over the number fields](../konavle/) and the [formal assumptions](../konavle/review.md#5-formal-scope-and-reproduction) should be read together.
