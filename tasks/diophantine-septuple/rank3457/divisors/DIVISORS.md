# Degree-two divisors on the six-factor curve for S3457

Let the six entries of S3457 in the supplied order be aᵢ = nᵢ/dᵢ, with dᵢ positive. Put X = −1/x, Y = X³ y. The resulting equation is

    C : Y² = F(X) = ∏ (X − aᵢ).

Let Wᵢ be the branch point at X = aᵢ, O = W₆, and P₀ the point above X = ∞ corresponding to (x,y) = (0,1). Use the already certified split two-descent on J = Jac(C). In the indicated order, the seven Selmer basis vectors have binary weights 1, 2, 4, 8, 16, 32, 64. The first four are the images of Tᵢ = [Wᵢ − O] for i = 1,…,4, followed by D₀ = [P₀ − O], ε₁ and ε₂. Write V for the span of the first five. A mask k stands for the sum indicated by the bits of k. Thus membership outside V means 32 ≤ k ≤ 127.

**Conclusions.** Without a height bound, all images [Q − O] of rational points belong to the seven known classes 0, T₁,…,T₄, T₁+⋯+T₄, D₀ modulo 2J. This assertion concerns images, not equality of points. Every rational divisor class with image outside V has a unique effective representative of degree two after adding 2O. It consists of a conjugate pair with distinct finite X-coordinates. If its primitive support polynomial is U = A X² + B X + C₀, then

    H(U) = max(|A|, |B|, |C₀|) > 10³⁹.

For each such class some translate by J[2] requires H(U) > 3·10⁵³. Neither bound is a bound for the numerator of an extender or for the canonical height. The results leave the rank interval [1,3] unchanged. An independent point in the Mordell–Weil group can have mod-2 image inside V. If the rank exceeds one, however, some class has image outside V.

## The descent coordinates

The first five coordinates of the odd-degree split model evaluate the functions w − Wᵢ′, where w has a simple pole as a function of X at a₆. Thus w − Wᵢ′ = cᵢ (X−aᵢ)/(X−a₆) with cᵢ nonzero rational. For an effective pair minus 2O, avoiding branch points, the two copies of cᵢ contribute a square. The five square classes are therefore given by U(aᵢ)/U(a₆), using a binary support form if needed. The rule follows from the usual odd-degree descent map, for instance [Schaefer, 1995](https://www.sciencedirect.com/science/article/pii/S0022314X8571044X). The verifier takes the basis from the repository's certified fast_cert.json. The proof of the Selmer upper bound is separate.

## Rational points and branch support

For finite nonbranch Q with X=r/s reduced, apply the rule to [Q+P₀−2O]. Let δᵢ be its candidate square classes and append δ₆=1. The parity vector of the six integers r dᵢ − s nᵢ is the parity vector of dᵢ δᵢ at p, up to simultaneous complementation. All entries of odd valuation must have the same projective residue (nᵢ:dᵢ) mod p, since (r:s) is primitive.

At p = 2,3,5,43,47,53,67 the successive surviving counts from 128 masks are 96,60,45,34,27,16,12. At 29 and 31 the aᵢ are finite and distinct and the δᵢ are units. Test a common sign for the nonzero Legendre symbols of (X−aᵢ)δᵢ at each finite residue, treating X ≡ ∞ by requiring all the δᵢ to have the same symbol. The survivors are 0,16,17,18,20,24,31. Subtracting D₀ translates these masks by XOR with 16 and gives the seven classes in the conclusion. The branch points and the two points at infinity have those images by definition and by the principal divisor relations on C.

Riemann–Roch in genus two makes every degree-two class effective. Nonuniqueness occurs only for the canonical class, represented by 2O. Any effective pair defined over Q that contains a rational point consists entirely of rational points with multiplicity. A pair with equal X is either a double rational point or a hyperelliptic fibre. All these cases give images inside V. Thus outside V the support polynomial is irreducible of degree two with no branching. The code also checks every permutation of the branch points by cross ratios. Their projective stabilizer is trivial, so no additional base involution preserves the branch locus.

## Lattice enumeration

Orient U by U(a₆)>0 and put Lᵢ = A nᵢ² + B nᵢ dᵢ + C₀ dᵢ². At each prime the parities cᵢ of vₚ(Lᵢ) agree with those of the target δᵢ up to simultaneous complementation. Away from the 72 supplied primes, all branch residues are distinct and the δᵢ have even valuation, checked by exact division. The option with all six odd is impossible since a primitive binary quadratic cannot vanish at six distinct projective points modulo p.

At each supplied p try both options. Write eᵢⱼ=vₚ(nᵢdⱼ−nⱼdᵢ). If cᵢ≠cⱼ then both evaluations have valuation at least eᵢⱼ. Indeed the two primitive arguments are congruent up to a unit modulo p raised to that exponent, so any smaller valuation would be shared. Let hᵢₚ be the least integer of parity cᵢ that is nonnegative and at least eᵢⱼ for every opposite-parity j. If positive hᵢₚ require three distinct projective roots, discard the option. Otherwise impose all linear conditions

    Lᵢ ≡ 0 modulo p^(hᵢₚ).

Each is imposed on the current three-row lattice basis by removing the common p-power of the three evaluations, then solving against a unit pivot. The solver checks the index at every step. Shortening uses only integer row additions and permutations. Discard a lattice divisible by p. There are 1194 remaining cases across the 96 masks. With hᵢ = sign(δᵢ) ∏ p^(hᵢₚ), all six Lᵢ/hᵢ must be strictly positive integer squares.

For a basis with rows b₁,b₂,b₃ write (A,B,C₀)=∑ rᵢ bᵢ. Cramer's rule gives

    |rᵢ| ≤ H(U) · ‖bⱼ × bₖ‖₁ / |det(b₁,b₂,b₃)|,

where {i,j,k}={1,2,3}. The verifier enumerates the resulting boxes. It first removes impossible residues of the six squares and vectors divisible by a test prime. A bit at the third coordinate survives only if all modular tests pass there. On long intervals the progressions modulo 64 and 11 are combined by the Chinese remainder theorem before the remaining tests. The last steps check integer squares, primitivity and the height exactly.

At H ≤ 10³⁹, 991 cases vanish by the determinant bound, 97 more by modular tests. Nine primitive supports meet the square-class constraints, one each for masks 64,65,68,70,71,73,74,76,79. At 10³⁸ only 64,65,71,74 occur. At 10³⁷ only 64 occurs.

The translation claim needs only the determinant test. For each of the six blocks of 16 masks, moving by a two-torsion point permits any mask of that block. In block order starting with 32, take masks 35,60,69,90,106,118. The respective strict lower bounds are 4·10⁵⁶, 10⁵⁹, 2·10⁵⁴, 10⁵⁴, 3·10⁵³ and 2·10⁵⁴. Allowing an additional translation by D₀ permits choosing between adjacent blocks in pairs, hence a bound above 2·10⁵⁴ for some such translate.

## The obstruction to lifting

Let θ be a root of U, W=F(θ), and h the positive square root of Norm(W) = ∏ U(aᵢ)/A⁶. A conjugate pair on C giving a rational divisor requires W to be a square in Q(θ). If W=L² there, at least one of

    Tr(W)+2h,    Tr(W)−2h

equals Tr(L)². Neither is square for any of the nine supports. Thus they yield no rational divisor of the indicated kind.

The additional file examples.json contains thirteen supports found from short lattice vectors, including the nine above. For each, the two nonsquare expressions have classes d₊ and d₋ recorded in that file. Direct verification in the quadratic algebra gives

    W = d · ((W+q)/(d r))²,    q = ±h,    r² = (Tr(W)+2q)/d.

All 26 quadratic fields Q(√d) are distinct. Over each corresponding field the pair lifts and its Kummer coordinates are the restricted classes for that mask. This constructs no additional rational generator. For the mask 64 example, d₊ = 1098436142069635981366428916787371 and d₋ = 9695780611985342584852043596778519.

## Verification

Use this directory in the distributed tree. The inputs are in ../../unbounded. Run with ordinary Python 3.10 or later and assertions enabled after verifying the supplied Selmer basis.

    python3 divisors.py 39

Use 38 for the shorter calculation. All bounds and comparisons use integers and rational arithmetic.
