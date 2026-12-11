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

The script compiles both files, checks coverage by `#print axioms` and
rejects dependencies outside propositional extensionality (`propext`),
quotient soundness (`Quot.sound`) and classical choice (`Classical.choice`).
It also checks the present source files for placeholders and unexpected
diagnostics. The [large enumerations and rank and height arguments](../AUDIT.md)
are outside these 14 theorems.
