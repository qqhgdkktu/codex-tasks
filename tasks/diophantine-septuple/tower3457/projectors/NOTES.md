# Norm factors for a second descent projector on S3457

**Mikita Aharodni**

15 December 2026 · Research note for technical review

**Abstract.** We give explicit norm factors for all four divisor labels on each of seven marked fields of degree 32. The 112 scale identities define 28 rank-one projectors. For their vertical corrections see the [ideal calculation](CORRECTIONS.md). Section 8 of the [research note](../norms.pdf) evaluates the local products at 44 primes. The global Cassels–Tate value remains open.

## 1. Statement

Use the notation of the [shifted eight-cover](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/sixteen3457/NOTES.md) and Sections 2–3 of the [mixed pairing](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/mixed3457/mixed.pdf). Indices in this note and the files start at zero. Put $K=\mathbb Q(\sqrt k)$, with $k$ from the indicated quadratic chart. Write $a_r=\alpha_{lr}\delta_{mr}$, $0\le r<4$, with the signed representatives from the earlier descent, and put $E=K(\sqrt{a_0},\ldots,\sqrt{a_3})$. For a four-bit mask $M$ put $\rho_M=\prod_{r\in M}a_r$ and $e_M=\prod_{r\in M}\sqrt{a_r}$. Both empty products are one. Coefficients in $K$ use the basis $1,\sqrt k$.

The entries $\gamma_0,\ldots,\gamma_3$ of the earlier [model archive](../../sixteen3457/data/models.zip) are indexed by the basis $e_M$ of $E$. Set $\gamma_4=\prod_{r<4}\gamma_r$. Fix $i<4$, list $j\ne i$ in increasing order and put $d_j=w_i-w_j$. A mask $N$ indexes positions in this list. Write $D_N=\prod_{j\in N}d_j$. In the étale algebra
$$
\mathcal U=E[R_j:j\ne i]/(R_j^2-d_j)
$$
write $R_N=\prod_{j\in N}R_j$.

**Proposition.** For each mask in $47,50,38,34,37,43,42$ and each $0\le i<4$, the file named by the mask and index gives nonzero norm factors and four nonzero scales satisfying the identity below. For $m=47$ and $i=0$ the [certificate](47-0.zip) specifies 141 nonzero norm factors $\lambda_f$ and four nonzero elements $s_j$ of $E$ such that
$$
s_j^2=\gamma_i\gamma_j\prod_{f:\,j\in N_f}\lambda_f.
$$
In this example the four products contain 54, 51, 47 and 44 factors, respectively, including repeated masks.

**Proof.** Each entry of the array `factors` is a tuple $(M,N,P,A,B,C,D)$ with $A,B,C,D\in K$ and $N\ne0$. Let
$$
L_f=(A+B e_M)+(C+D e_M)e_P R_N,\qquad
\lambda_f=(A+B e_M)^2-D_N\rho_P(C+D e_M)^2.
$$
The indices $M$ and $P$ may be zero. In the case $M=0$ both $B$ and $D$ are zero in the certificate. Negating $R_j$ for $j\in N$ and multiplying by $L_f$ yields $\lambda_f$. Here a single coordinate is negated. In particular every $L_f$ is invertible when $\lambda_f$ is nonzero.

The independent checker [check.py](check.py) forms these two-term expressions in $E$, verifies nonvanishing and multiplies the indicated factors. It reads the four elements $s_j$ from `roots` and verifies the displayed identities coefficient by coefficient. It uses the multiplication rule $e_M e_P=\rho_{M\cap P}e_{M\triangle P}$, with common denominators cleared. The calculation uses integer and rational arithmetic throughout. No rank computation, local norm criterion or choice of signs at test primes is required by this proof. ∎

## 2. Consequence for the functions

Put $\Lambda_j=\prod_{f:\,j\in N_f}\lambda_f$ and $s'_j=s_j/\Lambda_j$. Let $\sigma_j$ change the sign of $R_j$ alone. The certificate gives
$$
B_j=s'_j\prod_{f:\,j\in N_f}L_f,\qquad
X_j=B_j\sigma_j,\qquad X_j^2=\gamma_i\gamma_j.
$$
These operators commute. A shared factor and its sign conjugate contribute the same $\lambda_f$ in either order. Multiplication by $R_j$ anticommutes with $X_j$ and commutes with the other three operators. Thus after adjoining square roots $\mu_j$ of $\gamma_i\gamma_j$, the projector
$$
\mathcal P_i=\frac1{16}\prod_{j\ne i}(1+X_j/\mu_j)
$$
has rank one. Multiplication by the four invertible $R_j$ permutes the simultaneous eigenspaces transitively, and their dimensions add to 16. With $\kappa=\prod_{|N_f|\text{ even}}L_f^{-1}$ and $\sigma_*=\prod_j\sigma_j$, the form $\operatorname{Tr}_{\mathcal U/E}(\kappa u\sigma_*v)$ makes these projectors orthogonal as in the mixed pairing. Under the geometric hypotheses of that argument, its descended function has an even divisor with half-divisor label $T_i$.

The certificate fixes the coefficients of this construction. An evaluation of the global sum requires control of both the constant normalization and the actual degree-32 weights. A pairing calculation further requires compatible local points, evaluation at every relevant completion and the corestriction sum. No new rank bound or value of the Cassels–Tate pairing is asserted here.

## 3. Search and verification

The search used a binary system over the quadratic field $K$ to select candidate classes simultaneously represented as norms from $K(\sqrt{\rho_M})$ and $K(\sqrt{D_N\rho_P})$. Multiplication of a radicand by $\rho_P$ is harmless over $E$, since $e_P^2=\rho_P$. For a common norm $t=x^2-\rho_M y^2=p^2-D_N\rho_P q^2$ the elementary identity
$$
N\bigl(x+y\sqrt{\rho_M}+p+q\sqrt{D_N\rho_P}\bigr)
=2(x+p)(x+y\sqrt{\rho_M})
$$
uses conjugation on the last radical only. Dividing by further binary norm witnesses adjusted the scalar. Fully split specializations suggested the remaining factors over $K$. The check uses the final squared equalities in $E$, so this heuristic stage has no bearing on the validity of the certificate.

From the directory containing the archive, run the following command using Python with gmpy2. Set `ROOT` to the directory containing `unbounded`, `rank3457` and `sixteen3457`.

```sh
python3 -B check.py "$ROOT" 47-0.zip
python3 -B run.py
```

The checker reads the earlier quintic roots and Selmer basis in `unbounded/genus2/certificates/fast_cert.json`, the marked quadratic constants in `rank3457/quadratic/twistpt.json`, and the corresponding entry of `sixteen3457/data/models.zip`. The second command checks the full list and recomputes the two local normalizations. Assertions must be enabled.

AI tools assisted with the calculation and exposition. The exact coefficient identities are checked computationally. This argument has no full Lean formalization or external peer review.
