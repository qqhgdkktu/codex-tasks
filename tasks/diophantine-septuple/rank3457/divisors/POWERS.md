# A divisibility condition in the six-factor Jacobian

Use the notation and certified Selmer basis of DIVISORS.md. Write J for the genus-two Jacobian, E for the three-anchor elliptic curve, and z for a common solution of all six square conditions of S3457. Let Q be a point of the six-factor curve over z, in the original coordinate.

**Claim.** With either initial choice of Q,

    [Q−O] ≡ ±D₀   modulo 4096 J(Q).

Here O is the sixth branch point and D₀=[P₀−O]. Equivalently, one can choose the sign so that [Q−P₀] belongs to 4096 J(Q). This does not imply equality of the two points or lower the rank bound.

## Inputs and reduction

The fixed elliptic sieve gives z=X(mP)/1485 with m ≡ 1 modulo its final modulus M. This is the conclusion of elliptic/verify.py and its associated argument. For each of the five primes below, the verifier checks directly that r divides M, that rP reduces to zero in E and that the curve and the coordinates used have good reduction. Thus z reduces to zero, since X(P)=0. The reduction of [Q−O] is D₀ or −D₀. All six factors of the original equation are nonzero, since z = −1/aᵢ cannot have this reduction. The case z=0 itself satisfies the claim.

The other input is the certified seven-dimensional two-Selmer basis in genus2/certificates/fast_cert.json. At these good odd primes the Kummer map commutes with reduction. Indeed multiplication by 2 is étale on the good model, so reduction identifies the Kummer classes over the local field with those over the residue field for rational points. The square-class coordinates are units, and we evaluate their Legendre symbols. A column encodes the five bits, first coordinate least significant, with one denoting a nonsquare. The order of the seven columns is T₁,T₂,T₃,T₄,D₀,ε₁,ε₂.

## The first two powers

The image of [Q−P₀] is trivial since its five ratios are (1+aᵢz)/(1+a₆z). Here one can replace −P₀ by +P₀ in the mod-2 calculation. Write [Q−P₀]=2R. At a test prime the reduction of R belongs either to J[2] or to −D₀+J[2]. The full two-torsion is rational.

| p | r | Seven columns |
|---:|---:|---|
| 139 | 24 | 9,29,5,12,0,27,17 |
| 149 | 78 | 18,17,12,12,17,12,20 |

Membership in the local span of the first five columns excludes the ε₁ coefficient at 139 and the ε₂ coefficient at 149. Hence R=T+eD₀+2R′ with T∈J[2] and e∈{0,1}. Therefore [Q−O]≡±D₀ mod 4J(Q). Replace Q by its hyperelliptic conjugate if necessary and keep that orientation throughout.

## Lifting from 4 to 4096

| p | r | #J(Fₚ) | B | Seven columns | Row on D₀,ε₁,ε₂ |
|---:|---:|---:|---:|---|---|
| 4799 | 268 | 22937600 | 14 | 5,15,12,9,18,6,5 | 1,0,0 |
| 111821 | 9328 | 12500303872 | 12 | 29,0,17,9,3,0,18 | 1,0,1 |
| 172969 | 43326 | 29934682112 | 13 | 30,5,27,29,17,18,3 | 1,1,0 |

In each case the four-dimensional group J(Fₚ)/2J(Fₚ) contains a three-dimensional image of J[2], as shown by the first four columns. The 2-primary subgroup has four cyclic factors, precisely three of which have order two. It is consequently isomorphic to Z/2ᴮ × (Z/2)³, where B=v₂(#J)−3. The fifth column lies outside the two-torsion image, so D₀ has odd coordinate in the long cyclic factor.

Suppose [Q−P₀]=2ᵏR for 2≤k≤11. Reduction to −2D₀ is impossible, since −2D₀ is not divisible by 4 in the long cyclic factor. Thus the reduction of R is killed by 2ᵏ. As k<B, its long coordinate is even, so its Kummer image belongs to the span of the first four columns. The last column of the table gives the three linear conditions on the remaining coefficients. These rows have rank three over F₂. It follows that R=T+2R′ with T∈J[2], proving divisibility by 2^(k+1). The induction yields the claim.

## Verifying the orders

Let C₁ and C₂ count the points of the monic sextic over Fₚ and Fₚ², respectively. Then N=#J(Fₚ)=(C₁²+C₂)/2−p by counting effective divisors of degree two. Compute C₁ directly. To compute C₂ modulo p set g=F^((p−1)/2) in Fₚ[X] and write u,v,w,t for its coefficients at p−1,p−2,2p−2,2p−1, respectively. Summing g(X)g(X)ᵖ over Fₚ² gives minus the sum of its coefficients at j(p²−1) for j=1,2,3. Their sum is u²+w²+2vt+1. Adding the two points at infinity gives

    C₂ ≡ 1−u²−w²−2vt  (mod p).

The first two coefficients follow from Fg′=((p−1)/2)F′g in degrees below p, starting with the constant term. Reversing the sextic supplies the other two. Weil's bound |C₂−p²−1|≤4p leaves an interval of width 4p for N. Together with 16 dividing N from split two-torsion, the residue modulo p determines N uniquely modulo 16p and hence in that interval.

Run python3 powers.py next to divisors.py after verifying the two inputs. The script cross-checks the accelerated count by a full count over Fₚ² for five smaller primes. The inference uses ordinary good reduction, split two-descent and the Weil bound. It assumes no finiteness of the Tate–Shafarevich group.
