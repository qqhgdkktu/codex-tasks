import Cover561

/-! The three terminal classes on the Konavle cover 4096.

The tables encode supplied local symbols, with one for a negative sign.
The arithmetic groups, descent, geometric realization of the constants,
local symbols and reciprocity remain external inputs. -/
namespace Cover4096
open Lean.Grind Residual
set_option maxHeartbeats 3000000
set_option maxRecDepth 8192

-- The two columns of the local test that do not contain a half of Q₀.
theorem finite_preimage : ∀ w : Fin 128,
    (hit .m4096 false false w.val = true ↔ w.val ∈ [0,17,32,49,72,89,104,121]) ∧
    (hit .m4096 false true w.val = true ↔ w.val ∈ [9,24,41,56,65,80,97,112]) ∧
    hit .m4096 true false w.val = false ∧ hit .m4096 true true w.val = false := by
  decide +kernel

inductive Target where
  | t80 | t32 | t112
  deriving DecidableEq

inductive Aux where
  | A | B
  deriving DecidableEq

open Target Aux

def index : Target → Nat
  | t80 => 80
  | t32 => 32
  | t112 => 112

def selector : Target → Nat
  | t80 => 3904
  | t32 => 132224
  | t112 => 134080

def label : Target → Nat
  | t80 => 12
  | t32 => 16
  | t112 => 28

theorem packed (t : Target) :
    correction .m4096 (index t) = selector t ∧
    code .m4096 (index t) = label t ∧
    word (index t) (coordinates .m4096) = selector t * 256 ∧
    word (index t) (coordinates .m4096) = word (label t) universal := by
  cases t <;> decide +kernel

theorem packets_unique : ∀ w : Fin 128,
    (word w.val (coordinates .m4096) = selector t80 * 256 ↔ w.val = 80) ∧
    (word w.val (coordinates .m4096) = selector t32 * 256 ↔ w.val = 32) ∧
    (word w.val (coordinates .m4096) = selector t112 * 256 ↔ w.val = 112) := by
  decide +kernel

theorem correction_bits :
    selector t80 = 2^6 + 2^8 + 2^9 + 2^10 + 2^11 ∧
    selector t32 = 2^7 + 2^10 + 2^17 ∧
    selector t112 = 2^6 + 2^7 + 2^8 + 2^9 + 2^11 + 2^17 ∧
    (selector t80 ^^^ selector t32) = selector t112 ∧
    (index t80 ^^^ index t32) = index t112 ∧
    (label t80 ^^^ label t32) = label t112 := by
  decide +kernel

section Identities
variable {R : Type} [CommRing R]

-- Exact representatives differ by the square of the shared generator.
theorem coefficient_product (g₆ g₇ g₈ g₉ g₁₀ g₁₁ g₁₇ : R) :
    (g₆*g₈*g₉*g₁₀*g₁₁) * (g₇*g₁₀*g₁₇) =
    (g₆*g₇*g₈*g₉*g₁₁*g₁₇) * g₁₀^2 := by
  grind

theorem discriminant_factor (β D : R) :
    (-48*(β+2)*D)^2 - 4*(16*(3*(129*β^2+48*β+48))*D^2) = -39*(24*β*D)^2 := by
  grind

-- Splitting the quadrics in the two coordinates U ± γV.
theorem split_identity (b₀ b₁ γ U V : R) :
    (b₀ + b₁*γ)*(U+γ*V)^2 =
      (b₀*(U^2+γ^2*V^2)+2*γ^2*b₁*U*V) + γ*(b₁*(U^2+γ^2*V^2)+2*b₀*U*V) := by
  grind

theorem split_coordinates (r s γ i j : R) (hi : 2*i = 1) (hj : γ*j = 1) :
    (r+s)*i + γ*((r-s)*i*j) = r ∧ (r+s)*i - γ*((r-s)*i*j) = s := by
  grind

-- The two square roots reconstruct a point on the intersection.
-- The two inverse conditions express invertibility of 2 and of γ.
theorem reconstruct (b₀ b₁ γ U V d W Z A a i j : R)
    (hi : 2*i = 1) (hj : γ*j = 1)
    (hp : (b₀ + b₁*γ)*(U+γ*V)^2 = d*W^2-(A+a*γ)*Z^2)
    (hm : (b₀ - b₁*γ)*(U-γ*V)^2 = d*W^2-(A-a*γ)*Z^2) :
    b₀*(U^2+γ^2*V^2)+2*γ^2*b₁*U*V = d*W^2-A*Z^2 ∧
    b₁*(U^2+γ^2*V^2)+2*b₀*U*V = -a*Z^2 := by
  have hs : 2*(b₀*(U^2+γ^2*V^2)+2*γ^2*b₁*U*V) = 2*(d*W^2-A*Z^2) := by grind
  have hd : 2*γ*(b₁*(U^2+γ^2*V^2)+2*b₀*U*V) = 2*γ*(-a*Z^2) := by grind
  have cancel (t z x y : R) (h : t*z = 1) (hmul : t*x = t*y) : x = y := by
    calc x = z*(t*x) := by grind
         _ = z*(t*y) := by rw [hmul]
         _ = y := by grind
  exact ⟨cancel 2 i _ _ hi hs, cancel (2*γ) (i*j) _ _ (by grind) hd⟩

-- Remainder of the degree-four factor at 5 modulo X²+uX+v.
theorem quartic_remainder (t u v : R) (h : t^2+u*t+v = 0) :
    t^4+t^3+3*t^2+4*t+4 =
      (2*u*v-u^3+u^2-v-3*u+4)*t + (v^2-u^2*v+u*v-3*v+4) := by
  grind
end Identities

/- Reduction of the three c's at 5. Work with integer tuples, reducing
   coefficients mod 5 after Horner evaluation. The norm is the determinant
   of multiplication in the basis 1, θ or 1, θ, θ², θ³. -/
namespace Five
inductive Factor where
  | f₂ | g₂ | f₄
  deriving DecidableEq
open Factor

-- X²+2X+4, X²+2 and X⁴+X³+3X²+4X+4, respectively.
theorem irreducibility_tests :
    (∀ x : Fin 5, (x.val^2+2*x.val+4)%5 ≠ 0 ∧ (x.val^2+2)%5 ≠ 0 ∧
      (x.val^4+x.val^3+3*x.val^2+4*x.val+4)%5 ≠ 0) ∧
    (∀ x y : Fin 5, let u : Int := x.val; let v : Int := y.val
      (2*u*v-u^3+u^2-v-3*u+4)%5 ≠ 0 ∨ (v^2-u^2*v+u*v-3*v+4)%5 ≠ 0) := by
  decide +kernel

structure Vec where
  a : Int
  b : Int
  c : Int
  d : Int
  deriving DecidableEq

def shift (i : Factor) (x : Vec) : Vec :=
  match i with
  | f₂ => ⟨-4*x.b,x.a-2*x.b,0,0⟩
  | g₂ => ⟨-2*x.b,x.a,0,0⟩
  | f₄ => ⟨-4*x.d,x.a-4*x.d,x.b-3*x.d,x.c-x.d⟩

def scale (k : Int) (x : Vec) : Vec :=
  ⟨(k*x.a)%5,(k*x.b)%5,(k*x.c)%5,(k*x.d)%5⟩

def eval (i : Factor) (p : List Int) : Vec :=
  p.foldr (fun a z => let y := shift i z; {y with a := y.a+a}) ⟨0,0,0,0⟩

theorem factors :
    scale 1 (eval f₂ Cover561.fieldPoly) = ⟨0,0,0,0⟩ ∧
    scale 1 (eval g₂ Cover561.fieldPoly) = ⟨0,0,0,0⟩ ∧
    scale 1 (eval f₄ Cover561.fieldPoly) = ⟨0,0,0,0⟩ := by
  decide +kernel

def det3 (a b c d e f g h i : Int) : Int :=
  a*(e*i-f*h) - b*(d*i-f*g) + c*(d*h-e*g)

def norm (i : Factor) (x : Vec) : Int :=
  let y := shift i x
  let z := shift i y
  let w := shift i z
  match i with
  | f₂ | g₂ => (x.a*y.b-x.b*y.a)%5
  | f₄ =>
    (x.a*det3 y.b y.c y.d z.b z.c z.d w.b w.c w.d -
     x.b*det3 y.a y.c y.d z.a z.c z.d w.a w.c w.d +
     x.c*det3 y.a y.b y.d z.a z.b z.d w.a w.b w.d -
     x.d*det3 y.a y.b y.c z.a z.b z.c w.a w.b w.c)%5

def numerator : Target → List Int
  | t80 => Cover561.cNum
  | t32 => [-26570538995405492664,3362940129275157780,3846814069456839732,
            -736151169751408824,-1534100029729132,10944392027524437,
            -3839218914038502,118908696185219]
  | t112 => [-3589477554481524936,-760476116089449324,252939784434353064,
             8633565522466812,8183248980514994,1987407485319255,
             59710585297404,33463154387681]

theorem denominators :
    (53600952*3)%5 = 1 ∧ (321605712*3)%5 = 1 ∧ (4529280444*4)%5 = 1 := by
  decide +kernel

def normC (i : Factor) (t : Target) : Int := norm i (scale 3 (eval i (numerator t)))

def targets := [t80,t32,t112]

theorem norms :
    targets.map (normC f₂) = [3,2,1] ∧
    targets.map (normC g₂) = [4,3,3] ∧
    targets.map (normC f₄) = [3,4,3] := by
  decide +kernel

-- At θ²+2=0 the residue of β is a+bθ. Substitute in 3(129β²+48β+48).
def hResidue : Vec :=
  let v := scale 4 (eval g₂ Cover561.betaNum)
  scale 3 ⟨129*(v.a^2-2*v.b^2)+48*v.a+48,258*v.a*v.b+48*v.b,0,0⟩

theorem norm_tests :
    norm g₂ hResidue = 4 ∧
    (∀ u : Fin 5, (u.val^2 : Int)%5 ≠ norm g₂ hResidue * normC g₂ t32 % 5 ∧
                   (u.val^2 : Int)%5 ≠ norm g₂ hResidue * normC g₂ t112 % 5) ∧
    (∀ u : Fin 5, (u.val^2 : Int)%5 ≠ normC f₂ t80 ∧
                   (u.val^2 : Int)%5 ≠ normC f₂ t32 ∧ (u.val^2 : Int)%5 ≠ normC f₄ t112) := by
  decide +kernel
end Five

/- π-adic arithmetic using the binary digits of representatives. The
   congruences for the parameters, 2, the normalized function and c are
   arithmetic inputs. The following tests do the polynomial multiplications
   and all carries modulo π^(2e+3), with no division in a residue field. -/
namespace Two

def digits (n code : Nat) : List Int :=
  (List.range n).map (fun i => Int.ofNat ((code / 2^i) % 2))

def axpy (a : Int) (x y : List Int) : List Int :=
  List.zipWith (fun u v => a*u+v) x y

def mul (x y : List Int) : List Int :=
  x.foldr (fun a z => axpy a y (0 :: z)) (List.replicate y.length 0)

-- If 2 ≡ π · r(π), replace an even constant term b by π · (b/2) · r(π)
-- and divide by π. The list shortens by one coefficient.
def vanishes (r : List Int) : Nat → List Int → Bool
  | 0, _ => true
  | _+1, [] => false
  | k+1, b :: bs => (b % 2 == 0) && vanishes r k (axpy (b/2) r bs)

structure Sample where
  e : Nat
  two : Nat
  unit : Nat
  c : Nat
  x : Nat
  y : Nat
  z : Nat

def samples (i : Aux) (t : Target) : List Sample :=
  match i, t with
  | A, t80  => [⟨2,28,39,13,2,1,17⟩,⟨2,100,77,25,1,0,3⟩,⟨4,336,1555,1439,3,1,20⟩]
  | A, t32  => [⟨2,28,39,67,1,1,4⟩,⟨2,100,77,101,1,0,3⟩,⟨4,336,1555,2031,7,1,36⟩]
  | A, t112 => [⟨2,28,39,83,1,1,8⟩,⟨2,100,77,29,1,0,3⟩,⟨4,336,1555,1893,0,1,43⟩]
  | B, t80  => [⟨2,28,55,13,2,1,1⟩,⟨2,100,9,25,1,2,11⟩,⟨4,336,59,1439,9,1,6⟩]
  | B, t32  => [⟨2,28,55,67,1,1,8⟩,⟨2,100,9,101,1,3,2⟩,⟨4,336,59,2031,1,5,22⟩]
  | B, t112 => [⟨2,28,55,83,1,1,12⟩,⟨2,100,9,29,1,1,0⟩,⟨4,336,59,1893,0,1,43⟩]

def check (s : Sample) : Bool :=
  let n := 2*s.e+3
  let sq := fun z => mul (digits n z) (digits n z)
  let x := mul (digits n s.unit) (sq s.x)
  let y := mul (digits n s.c) (sq s.y)
  let err := axpy (-1) y (axpy (-1) x (sq s.z))
  (s.two % 2 == 0) && (s.unit % 2 == 1) && (s.c % 2 == 1) &&
    ((s.x % 2 == 1) || (s.y % 2 == 1)) &&
    vanishes (digits n s.two).tail n err

theorem dyadic_congruences (i : Aux) (t : Target) :
    (samples i t).length = 3 ∧ (samples i t).all check = true := by
  cases i <;> cases t <;> decide +kernel

theorem precision (e : Nat) : 2*e+3 > 2*(e+1) := by omega
end Two

/- At order 1 of c (the two nonunit cases over 645529), the sampled
   function is a unit. Check both its square root and its Euler power. -/
def residue : Aux → Nat
  | A => 143130
  | B => 246108

def root : Aux → Nat
  | A => 260683
  | B => 272856

theorem square_witness (i : Aux) :
    (root i)^2 % 645529 = residue i ∧ 0 < residue i ∧ residue i < 645529 := by
  cases i <;> decide +kernel

theorem euler_residue (i : Aux) :
    (residue i) ^ ((645529-1)/2 : Nat) % 645529 = 1 := by
  have hex : (645529-1)/2 = Cover769.exponent Cover769.binary322764 := by decide +kernel
  rw [hex, Cover769.binary_power]
  cases i <;> decide +kernel

theorem auxiliary_words :
    word 2 (coordinates .m4096) = 436743374 ∧ 436743374 % 256 = 206 ∧
    word 4 (coordinates .m4096) = 463471648 ∧ 463471648 % 256 = 32 := by
  decide +kernel

-- Orders of the tangent product in certificate order. At 3 and 13
-- the only odd orders have norm residues equal to squares.
def orders : Aux → List Int
  | A => [24,8,20,5,8,2,1,0,0,0,0,0,0,0,0,2,0,0,0,0,0]
  | B => [16,10,30,6,6,3,-2,-2,-1,0,1,0,4,0,2,0,0,0]

def large : Aux → Nat
  | A => 18
  | B => 16

def oddNorm (i : Aux) (t : Target) (j : Nat) : Nat × Nat :=
  match i, j with
  | A, 3 | B, 5 => (3,1)
  | A, 6 => (5,(Five.normC .f₂ t).toNat)
  | B, 8 => (5,(Five.normC .f₄ t).toNat)
  | B, 10 => (13,if t = t112 then 10 else 3)
  | _, _ => (0,0)

def power (p r : Nat) := r^((p-1)/2) % p

theorem odd_powers :
    Five.targets.map (fun t => power 5 (Five.normC .f₂ t).toNat) = [4,4,1] ∧
    Five.targets.map (fun t => power 5 (Five.normC .f₄ t).toNat) = [4,1,4] ∧
    power 3 1 = 1 ∧ power 13 3 = 1 ∧ power 13 10 = 1 := by
  decide +kernel

-- Return 2 for an unsupported test or failed witness. The table theorem
-- verifies every entry to be 0 (+1) or 1 (-1), never 2.
def test (i : Aux) (t : Target) (j : Nat) (v : Int) : Nat :=
  if j < 3 then
    if (Two.samples i t).all Two.check && v.natAbs % 2 == 0 then 0 else 2
  else if j = large i then
    if v = 0 ∧ (root i)^2 % 645529 = residue i then 0 else 2
  else if v.natAbs % 2 = 0 then 0
  else
    let (p,r) := oddNorm i t j
    if p = 0 then 2 else
      if power p r = 1 then 0 else if power p r = p-1 then 1 else 2

def row (i : Aux) (t : Target) : List Nat :=
  (orders i).mapIdx (test i t)

theorem local_table (t : Target) :
    row A t = List.replicate 6 0 ++ [if t = t112 then 0 else 1] ++ List.replicate 14 0 ∧
    row B t = List.replicate 8 0 ++ [if t = t32 then 0 else 1] ++ List.replicate 9 0 := by
  cases t <;> decide +kernel

def parity (i : Aux) (t : Target) := (row i t).sum % 2

theorem products :
    Five.targets.map (parity A) = [1,1,0] ∧
    Five.targets.map (parity B) = [1,0,1] := by
  simp only [Five.targets, List.map_cons, List.map_nil, parity,
             (local_table _).1, (local_table _).2]
  decide +kernel

theorem detected (t : Target) : ∃ i : Aux, parity i t = 1 := by
  cases t with
  | t80 | t32 =>
    refine ⟨A, ?_⟩
    unfold parity
    rw [(local_table _).1]
    decide +kernel
  | t112 =>
    refine ⟨B, ?_⟩
    unfold parity
    rw [(local_table _).2]
    decide +kernel

/- Global constants for a fixed class may depend on the auxiliary curve.
   LocalData.reciprocity asserts even parity for each global constant
   for which the factors outside the displayed set are trivial. -/
variable {K : Type}

abbrev Symbols (K : Type) := Aux → Target → Cover769.LocalData K

def admits (L : Symbols K) (t : Target) : Prop :=
  ∀ i, ∃ k, (L i t).outside k ∧ (L i t).row k = row i t

theorem no_constants (L : Symbols K) (t : Target) : ¬ admits L t := by
  intro h
  obtain ⟨i,odd⟩ := detected t
  obtain ⟨k,out,eq⟩ := h i
  have even := (L i t).reciprocity k out
  rw [eq] at even
  unfold parity at odd
  omega

-- This implication can also be used independently of the descent data.
theorem no_global_points (L : Symbols K) (HasPoint : Target → Prop)
    (norm_argument : ∀ t, HasPoint t → admits L t) :
    ∀ t, ¬ HasPoint t := by
  exact fun t pt => no_constants L t (norm_argument t pt)

variable {A₀ G : Type} [IntModule A₀] [IntModule G]

-- The transition from an actual class to the two global constants
-- is the mathematical input from the geometry and local calculations.
def represents (P : Data A₀ G) (L : Symbols K) : Prop :=
  P.mask = .m4096 → ∀ X t,
    word (P.κ X).val (coordinates .m4096) = selector t * 256 → admits L t

theorem no_target (P : Data A₀ G) (L : Symbols K)
    (mask : P.mask = .m4096) (geo : represents P L) (X : A₀) (t : Target) :
    (P.κ X).val ≠ index t := by
  intro eq
  apply no_constants L t
  apply geo mask X t
  rw [eq, (packed t).2.2.1]

theorem no_extra (P : Data A₀ G) (L : Symbols K)
    (mask : P.mask = .m4096) (geo : represents P L) (X : A₀) :
    (P.κ X).val ∉ extras .m4096 := by
  intro hx
  simp only [extras, List.mem_cons, List.not_mem_nil, or_false] at hx
  rcases hx with h | h | h
  · exact no_target P L mask geo X t32 h
  · exact no_target P L mask geo X t80 h
  · exact no_target P L mask geo X t112 h

-- A quotient map by the plane generated by words 80 and 32. The
-- low four bits are unchanged. The high bit is bit 4 XOR bit 6.
def projection (w : Fin 128) : Nat :=
  w.val % 16 + 16 * (((w.val/16)%2) ^^^ (w.val/64))

def plane : List Nat := [0,32,80,112]

theorem projection_check : ∀ x : Fin 128,
    projection x < 32 ∧ (x.val ^^^ projection x) ∈ plane := by
  decide +kernel

theorem plane_sum (u v : Nat) (hu : u ∈ plane) (hv : v ∈ plane) :
    u = v ∨ (u ^^^ v) ∈ extras .m4096 := by
  simp [plane] at hu hv
  rcases hu with rfl | rfl | rfl | rfl <;>
    rcases hv with rfl | rfl | rfl | rfl <;> decide +kernel

theorem same_fibre (x y : Fin 128) (h : projection x = projection y) :
    x = y ∨ (x.val ^^^ y.val) ∈ extras .m4096 := by
  have hx := (projection_check x).2
  rw [h] at hx
  have hy := (projection_check y).2
  rcases plane_sum _ _ hx hy with he | he
  · have eq := congrArg (· ^^^ projection y) he
    rw [Nat.xor_assoc, Nat.xor_self, Nat.xor_zero, Nat.xor_assoc,
        Nat.xor_self, Nat.xor_zero] at eq
    exact Or.inl (Fin.ext eq)
  · rw [Nat.xor_comm y.val, ← Nat.xor_assoc, Nat.xor_assoc x.val,
        Nat.xor_self, Nat.xor_zero] at he
    exact Or.inr he

-- Pure counting, without local data. Distinct listed words may not
-- differ by any nonzero word of the plane.
theorem coset_bound (xs : List (Fin 128)) (distinct : xs.Nodup)
    (avoid : ∀ x ∈ xs, ∀ y ∈ xs, (x.val ^^^ y.val) ∉ extras .m4096) :
    xs.length ≤ 32 := by
  have nd : (xs.map projection).Nodup := by
    unfold List.Nodup
    rw [List.pairwise_map]
    refine List.Pairwise.imp_of_mem ?_ distinct
    intro x y hx hy ne eq
    exact avoid x hx y hy ((same_fibre x y eq).resolve_left ne)
  have subset : xs.map projection ⊆ List.range 32 := by
    intro b hb
    obtain ⟨x, _, rfl⟩ := List.mem_map.mp hb
    exact List.mem_range.mpr (projection_check x).1
  simpa using nd.length_le_of_subset subset

-- In a subspace, avoidance of the three words implies the pairwise condition.
theorem subspace_bound (xs : List (Fin 128)) (distinct : xs.Nodup)
    (closed : ∀ x ∈ xs, ∀ y ∈ xs, ∃ z ∈ xs, z.val = x.val ^^^ y.val)
    (excluded : ∀ x ∈ xs, x.val ∉ extras .m4096) : xs.length ≤ 32 := by
  apply coset_bound xs distinct
  intro x hx y hy
  obtain ⟨z,hz,eq⟩ := closed x hx y hy
  rw [← eq]
  exact excluded z hz

theorem image_bound (P : Data A₀ G) (L : Symbols K)
    (mask : P.mask = .m4096) (geo : represents P L)
    (xs : List (Fin 128)) (distinct : xs.Nodup)
    (realized : ∀ x ∈ xs, ∃ X, P.κ X = x) : xs.length ≤ 32 := by
  apply coset_bound xs distinct
  intro x hx y hy
  obtain ⟨X,rfl⟩ := realized x hx
  obtain ⟨Y,rfl⟩ := realized y hy
  rw [← P.kAdd]
  exact no_extra P L mask geo (X+Y)

-- The size hypothesis is the separate Mordell-Weil and Kummer input.
theorem rank_bound (xs : List (Fin 128)) (distinct : xs.Nodup)
    (closed : ∀ x ∈ xs, ∀ y ∈ xs, ∃ z ∈ xs, z.val = x.val ^^^ y.val)
    (excluded : ∀ x ∈ xs, x.val ∉ extras .m4096)
    (r : Nat) (size : xs.length = 2^(r+1)) : r ≤ 4 := by
  have bound := subspace_bound xs distinct closed excluded
  by_cases h : r ≤ 4
  · exact h
  have ge : 2^6 ≤ 2^(r+1) := Nat.pow_le_pow_right (by decide) (by omega)
  omega

theorem exclude4096 (P : Data A₀ G) (L : Symbols K) {I : A₀} {s n : Nat}
    (mask : P.mask = .m4096) (pos : 1 ≤ s) (start : divides s I)
    (disk : P.f I = (2^n : Nat) • P.R) (geo : represents P L) : False := by
  obtain ⟨X,hX⟩ := residual_class P pos start disk
  rw [mask] at hX
  exact no_extra P L mask geo X hX

variable {J M : Type}

-- Without the separate hypothesis for 849, only that label remains.
theorem only849 (P : Data A₀ G) (L : Symbols K) (U : Cover769.LocalData J)
    (V : Cover769.LocalData M) {I : A₀} {s n : Nat}
    (pos : 1 ≤ s) (start : divides s I) (disk : P.f I = (2^n : Nat) • P.R)
    (geo4096 : represents P L) (geo561 : Cover561.represents P U)
    (geo769 : Cover769.represents P V) :
    P.mask = .m849 ∧ ∃ X, (P.κ X).val = 32 := by
  cases h : P.mask with
  | m561 => exact False.elim (Cover561.exclude561 P U h pos start disk geo561)
  | m769 => exact False.elim (Cover769.exclude769 P V h pos start disk geo769)
  | m4096 => exact False.elim (exclude4096 P L h pos start disk geo4096)
  | m849 =>
    obtain ⟨X,hX⟩ := residual_class P pos start disk
    exact ⟨rfl,X,by simpa [h,extras] using hX⟩

theorem four_covers (P : Data A₀ G) (L : Symbols K) (U : Cover769.LocalData J)
    (V : Cover769.LocalData M) {I : A₀} {s n : Nat}
    (pos : 1 ≤ s) (start : divides s I) (disk : P.f I = (2^n : Nat) • P.R)
    (geo4096 : represents P L) (geo561 : Cover561.represents P U)
    (geo769 : Cover769.represents P V) (pair849 : filter849 P) : False := by
  obtain ⟨mask,X,hX⟩ := Cover561.only4096 P U V pos start disk geo561 geo769 pair849
  exact no_extra P L mask geo4096 X hX

#print axioms finite_preimage
#print axioms packed
#print axioms packets_unique
#print axioms correction_bits
#print axioms coefficient_product
#print axioms discriminant_factor
#print axioms split_identity
#print axioms split_coordinates
#print axioms reconstruct
#print axioms quartic_remainder
#print axioms Five.irreducibility_tests
#print axioms Five.factors
#print axioms Five.denominators
#print axioms Five.norms
#print axioms Five.norm_tests
#print axioms Two.dyadic_congruences
#print axioms Two.precision
#print axioms square_witness
#print axioms euler_residue
#print axioms auxiliary_words
#print axioms odd_powers
#print axioms local_table
#print axioms products
#print axioms detected
#print axioms no_constants
#print axioms no_global_points
#print axioms no_target
#print axioms no_extra
#print axioms projection_check
#print axioms plane_sum
#print axioms same_fibre
#print axioms coset_bound
#print axioms subspace_bound
#print axioms image_bound
#print axioms rank_bound
#print axioms exclude4096
#print axioms only849
#print axioms four_covers
end Cover4096
