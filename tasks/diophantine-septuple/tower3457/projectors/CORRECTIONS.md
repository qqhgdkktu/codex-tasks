# Vertical parity of the second projectors on S3457

**Mikita Aharodni**

15 December 2026 · Research note for technical review

**Abstract.** The coefficients below give a scalar normalization of the [second projectors](NOTES.md). For each supplied pair of files the normalization has even vertical valuation outside 180 rational primes. The verification takes place in the quadratic base field and its quadratic extensions.

## 1. Normalization

Let $S$ consist of entries 1 through 180 of the zero-based array `P` in [midnorm.json](../../sixteen3457/data/midnorm.json). It contains the original support, the ramified primes of the two base fields and the first 100 auxiliary primes. All ideal equalities and parities below are understood away from $S$. Use the notation $K,E,a_r,\rho_M,e_M,D_N$ of the second projector. All $a_r$ have even valuations away from $S$ and $2$ belongs to $S$. Consequently all the radical extensions under consideration are unramified there.

For a factor with masks $(M,N,P)$ write $F=K(e_M)$, $b=D_N\rho_P$, $X=A+B e_M$ and $Y=C+D e_M$. Its quadratic norm is $\lambda=X^2-bY^2$. Put
$$
I=(X)+(Y)\sqrt{(b)},\qquad H=\sqrt{(\lambda)},\qquad \epsilon=|N|\bmod 2.
$$
Here square roots of ideals are defined by halving valuations, and their existence is part of the certificate. If $M=0$, take $F=K$ and $e_M=1$. The correction file gives one $\mu_f=u_f+v_f e_M$ in $F^\times$ for each entry of the projector, in the same order. Each coefficient of $K$ is given in the basis $1,\sqrt k$.

**Proposition.** For every checked entry, $(\mu_f) I H^{-\epsilon}$ is a square ideal away from $S$. Under the geometric hypotheses of Section 7 of the [mixed pairing](https://github.com/qqhgdkktu/mathematical-proofs/blob/24ad11de5917a7e237f37554c3928a46cb1dc12d/tasks/diophantine-septuple/mixed3457/mixed.pdf), the product $\prod_f\mu_f$ times the function from the corresponding projector, with all additional denominator constants equal to one, has even vertical valuations outside $S$.

**Proof.** Write $v$ for a valuation of $F$ away from $S$. At a place where $b$ splits, the smaller of the two valuations of $X\pm Y\sqrt b$ is $v(I)$ since 2 is a unit. Their sum is even, so either sign gives this parity. At a nonsplit place the two valuations are equal and again have this parity. The vertical formula of the mixed pairing therefore assigns the contribution $\epsilon v(H)-v(I)$ to this factor. Adding $v(\mu_f)$ makes it even. More explicitly, $\epsilon v(H)-v(I)+v(\mu_f)$ differs from $v((\mu_f)IH^{-\epsilon})$ by an even integer. The scalar does not change the half-divisor label.

For the ideal assertion suppose first that $M\ne0$. At an unramified prime of $K$ put
$$
P(s+t e_M)=(s)+(t)\sqrt{(\rho_M)}.
$$
Its valuation is the minimum over the two local embeddings, counting both conjugates also at a nonsplit place. The valuation of the norm is the sum over the two embeddings. Thus the valuations of $\lambda$ are even if $P(\lambda)$ and $(N_{F/K}\lambda)$ are square ideals. For $I$ the norm ideal is
$$
I_0=(N_{F/K}X)+(b N_{F/K}Y)+(AC-\rho_M BD)\sqrt{(b)}.
$$
Indeed the product of the two coordinate minima is represented by the two diagonal products and the two cross products. If a cross product has strictly smaller valuation than both diagonal products, the other cross product has strictly larger valuation, since the products of the two pairs coincide. Their half-sum therefore attains the smaller valuation. In all other cases one of the diagonal products suffices. This proves the formula in additive valuation notation.

The checker verifies that
$$
(N_{F/K}\mu_f) I_0 (\sqrt{(N_{F/K}\lambda)})^{\epsilon}
$$
is a square. Writing $T=\mu_f^2\lambda^{\epsilon}$, it also verifies that
$$
P(TX^2)+(b)P(TY^2)
$$
is a fourth power. These are precisely the parity check on the sum and twice the parity check on the minimum for $(\mu_f)I H^\epsilon$. Replacing $H^\epsilon$ by $H^{-\epsilon}$ changes valuations by even integers. For $M=0$ the ideal check takes place directly in $K$. This proves the assertion. ∎

## 2. Verification and scope

The checker represents a fractional $K$-ideal by $m(n,f+\sqrt k)$, with positive rational $m$ and positive integer $n$. After the denominators are cleared the gcd of the second coordinates gives the content and the gcd of the two-row minors gives the index. The Bézout combination for the second coordinates determines $f$. After removing $S$ from both $m$ and $n$, the ideal is a square if and only if $m$ and $n$ are squares. Indeed the primitive factor is supported at at most one of the two places at each split prime and at no inert prime. Its square root is represented by replacing $n$ with its square root and retaining $f$.

Run the exact projector check first, then the vertical check. For instance, from this directory, with `ROOT` pointing to the root task directory, use Python with gmpy2.

```sh
python3 -B check.py "$ROOT" 47-0.zip
python3 -B check_vertical.py "$ROOT" 47-0.zip corrections/47-0.json
```

Even vertical valuation eliminates a local odd-prime Hilbert symbol when its other argument also has even valuation. The degree-32 weights actually have odd valuations at some places outside $S$. The [three-prime calculation](three_primes.py) proves a restriction on changing them, stated in Section 9 of the [research note](../norms.pdf). The result therefore does not determine the omitted-place sum or the Cassels–Tate value. AI tools assisted with derivation, implementation and exposition. There is no full Lean formalization or external peer review of this note.
