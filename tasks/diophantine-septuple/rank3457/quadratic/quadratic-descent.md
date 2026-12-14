# Two quadratic fields for the next descent on S3457

**Scope.** The calculations below give explicit inputs for a mixed Cassels–Tate pairing. They do not evaluate it. In particular they do not prove that the Mordell–Weil rank is one.

## The two marked points

Use the sextuple $a_i$ and basis $T_1,\ldots,T_4,D_0,\epsilon_1,\epsilon_2$ in the S3457 fast certificate. Set $X=-1/x$, $Y=X^3y$, so the curve is $Y^2=F(X)=\prod_i(X-a_i)$. Here $T_i=[(a_i,0)-(a_6,0)]$. Use $U=A X^2+B X+C$ from the data files, and let $\theta$ be a root. The two quadratic fields are $L_r=\mathbf Q(\sqrt r)$ with

$$
d=1098436142069635981366428916787371,\qquad
e=89952294226155368346789222741307353694.
$$

For each indicated pair the check finds a linear $g$ such that $F(\theta)=r g(\theta)^2$ in $\mathbf Q[\theta]$. Thus the two geometric points cut out by $U=0$, $Y=\sqrt r g(X)$ give an $L_r$-rational divisor of degree two. Subtract twice $(a_6,0)$. Its five Kummer coordinates are $U(a_i)/U(a_6)$ modulo squares. Indeed the monic quintic coordinate has the form $W=B_0+A_0a_6 X/(X-a_6)$. The product of $W(\theta)-W(a_i)$ over the two roots gives the asserted ratio times a nonzero rational square. All $U(a_i)$ are nonzero.

In **tiny.json** the ratios match the rational representatives of masks 64 and 65 modulo rational squares. Consequently the two divisors represent $\epsilon_2$ and $\epsilon_2+\delta_2(T_1)$ over the respective fields. Subtracting $T_1$ from the second divisor removes the shift. In **aligned.json** the second quadratic is replaced by the residual intersection upon adding $T_1$. Explicitly take $P=(X-a_1)(X-a_6)$, interpolate $V=P(g/P\bmod U)$, and use $(F-eV^2)/(UP)$ up to a scalar. The verifier checks the new quadratic independently. Both classes now equal $\epsilon_2$ over their indicated fields, with the second set of ratios allowed to differ by $e$ times a rational square. Thus the marked two-covering $Z$ of class $\epsilon_2$ has points over both fields. This does not imply a rational point on $Z$.

## Points in the supplied covering model

The optional **twistpt.py** constructs coordinates in the actual second certificate. Put $M=GH$, take eigenvectors $r_i$ with eigenvalues $s_i=-1/a_i$, and write

$$
c_i=(r_i^tG r_i)\prod_{k\ne i}(s_i-s_k),\qquad
p(s)=A-Bs+Cs^2,\qquad b_i^2=p(s_i)c_6/(c_i p(s_6)).
$$

For $v=\sum_i b_i r_i$, the span of $v,Mv$ is totally $G$-isotropic. This follows by Lagrange interpolation of $p(s)s^j$ for $0\le j\le 2$, all of degree at most four. The program solves $L(q)Gv=L(q)GMv=0$ in the certificate's ruling. Independently of this search heuristic it confirms exactly the equations $F_{\rm Kum}(q)=0$ and $y y^t=N(q)$ with a nonzero odd pivot. In **twistpt.json** every field element is written as two rational coefficients in the basis $1,\sqrt r$.

Assume that the level-four lift $V_4\to Z$ has been certified adelically soluble and is defined by square roots of $f_j/h_j$, as in the second certificate and e2.json. The computed values $\alpha_j=f_j(q,y)/h_j$ are nonzero. After identifying $Z_{L_r}$ with $J_{L_r}$ using this point as origin, the fiber there determines the ordinary two-covering class of $V_{4,L_r}$. Its four square classes are these $\alpha_j$, subject to the same Weil-pairing convention as in the defining functions. These values do not themselves give points on $V_4$.

## Norm identities and the remaining pairing

For each of the four characters of $\epsilon_1$ the witness is $(a,b,(x,y,z,g),(x',y',z',g'))$ and satisfies

$$
x^2-dy^2=ab(z/g)^2,\qquad x'^2-ey'^2=b(z'/g')^2.
$$

Thus $a=N_{L_d/\mathbf Q}(u)N_{L_e/\mathbf Q}(v)$ modulo squares for $u=x+y\sqrt d$ and $v=x'+y'\sqrt e$. At odd primes outside $de$ and the original support, odd ideal valuations are possible only over the additional primes 887, 433, 317, 353 respectively. Indeed both pairs are primitive, so two primes over a split prime cannot both divide the corresponding element. An inert prime cannot divide it either. The four further identities for coordinates are cross-checks, not additional summands. For the basis $T_i$ the Weil matrix in additive notation is zero on the diagonal and one elsewhere, its own inverse. Thus the coefficient characters needed below are the products of the other three Kummer entries among the first four, as in the certificate.

For each field one must **still construct** global functions $g_{j,r}$ on $V_{4,L_r}$ with $\operatorname{div}g_{j,r}=2D_{j,r}$ and $[D_{j,r}]=T_j$. Existence follows from local solubility, injectivity of $\operatorname{Br} L_r\to\operatorname{Br} V_{4,L_r}$ by the local-global theorem for Brauer groups, and the Picard exact sequence. Once constructed, the algebraic Brauer class

$$
\mathcal B=\sum_j\bigl(\operatorname{Cor}_{L_d/\mathbf Q}(g_{j,d},u_j)
+\operatorname{Cor}_{L_e/\mathbf Q}(g_{j,e},v_j)\bigr)
$$

has edge image the image of $\epsilon_1$ in $H^1(\mathbf Q,\operatorname{Pic}\bar V_4)$. This uses the divisor formula for a cyclic algebra and the compatibility of Kummer corestriction with norm. The sum of its local invariants at one adelic point is $-\langle[V_4],[\epsilon_1]\rangle_{\rm CT}$ by [Creutz–Viray, Theorem 6.1](https://www.math.canterbury.ac.nz/~b.creutz/Papers/CreutzViray_Curves.pdf#page=20). This identity requires no finiteness hypothesis on the Tate–Shafarevich group.

The two field contributions need not individually be locally constant. The remaining work includes transporting the **same** local point of $V_4$ to both models, controlling all local evaluations and proving the omitted places contribute zero. The small-prime statement about the norm inputs alone gives no such support bound for the functions. No product of local signs is asserted here. If the pairing is nonzero, the two extra classes are independent in $\mathrm{Sha}(J)[2]$. Indeed if $[\epsilon_2]=0$, then $[V_4]\in\mathrm{Sha}(J)[2]$ and the ordinary pairing is zero. If $[\epsilon_1]=[\epsilon_2]$, antisymmetry gives $\langle[V_4],2[V_4]\rangle=0$. Nonzero pairing would therefore force rank one given the previous Selmer and torsion calculations. Zero pairing would not prove rank three.

## Replay

From this directory run the following commands. The first two need only Python. The third uses Sage's Python, the local geometry module and the second covering certificate from the adjacent certificates directory.

~~~sh
python3 checktiny.py ../../unbounded/genus2/certificates/fast_cert.json
python3 checkaligned.py ../../unbounded/genus2/certificates/fast_cert.json
sage -python twistpt.py
~~~
