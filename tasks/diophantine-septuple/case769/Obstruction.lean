import Residual

/-! Arithmetic and conditional implications for cover 769.
The geometric descent, algebraic number field and local-symbol computations
are external.  No assumption about mask 849 is needed for exclude769. -/
namespace Cover769
open Lean.Grind Residual
set_option maxHeartbeats 1500000

theorem word96 :
    word 96 (coordinates .m769) = 134528 * 256 ∧
    word 96 (coordinates .m769) = word 24 universal ∧
    word 24 pairing = 0 ∧
    134528 = 2^7 + 2^8 + 2^10 + 2^11 + 2^17 := by
  decide +kernel

-- Least significant bit first.  Never reduce a six-million-bit power.
def exponent : List Bool → Nat
  | [] => 0
  | b :: bs => (exponent bs + exponent bs) + (if b then 1 else 0)

def powResidue (a n : Nat) : List Bool → Nat
  | [] => 1 % n
  | b :: bs =>
    let t := powResidue a n bs
    ((t * t % n) * (a ^ (if b then 1 else 0) % n)) % n

theorem binary_power (a n : Nat) (bits : List Bool) :
    a ^ exponent bits % n = powResidue a n bits := by
  induction bits with
  | nil => simp [exponent, powResidue]
  | cons b bs ih =>
    rw [exponent, Nat.pow_add, Nat.pow_add, Nat.mul_mod, Nat.mul_mod (a ^ exponent bs),
        ih, powResidue]

def binary322764 : List Bool :=
  [false,false,true,true,false,false,true,true,false,false,true,true,false,true,true,true,false,false,true]

theorem euler_residue :
    368530 ^ ((645529 - 1) / 2 : Nat) % 645529 = 645528 := by
  have hex : (645529 - 1) / 2 = exponent binary322764 := by decide +kernel
  rw [hex, binary_power]
  decide +kernel

section Identities
variable {R : Type} [CommRing R]

-- Affine chart Y = 1 of the original quartic.
theorem quartic_map (c A b t z : R)
    (eq : z^2 = c*t^4 + A*t^2 + b) :
    (c*t*z)^2 = (c*t^2)*((c*t^2)^2 + A*(c*t^2) + c*b) := by
  grind

-- Norm and trace of u, with r = y / s.
theorem coordinates_R (x A B r : R) (h : r^2 = x^2 + A*x + B) :
    (2*x+A+2*r)*(2*x+A-2*r) = A^2-4*B ∧
    (2*x+A+2*r)+(2*x+A-2*r) = 4*x+2*A := by
  grind

theorem on_isogenous_curve (s u w A B' : R)
    (hn : u*w = B') (ht : u+w = 4*s^2+2*A) :
    (2*s*u)^2 = u*(u^2-2*A*u+B') := by
  grind

-- x and x' below are the two preimages under the degree-two map.
theorem preimage (x x' r A B : R)
    (ht : x + x' = r^2 - A) (hn : x*x' = B) :
    (r*x)^2 = x*(x^2 + A*x + B) := by
  grind

theorem second_coordinate (x x' r A D γ : R)
    (ht : x + x' = r^2 - A) (hn : x*x' = 16*γ^2*D^2) :
    x*(r^2 - (A+8*D*γ)) = (x-4*D*γ)^2 := by
  grind

theorem common_factor (d h b₀ b₁ H U V W Z A a : R)
    (norm : b₀^2-H*b₁^2 = d*h^2)
    (q₁ : b₀*(U^2+H*V^2)+2*H*b₁*U*V = d*W^2-A*Z^2)
    (q₂ : b₁*(U^2+H*V^2)+2*b₀*U*V = -a*Z^2) :
    (d*h*W*(U^2-H*V^2))^2 =
      d*W^2*((d*W^2-A*Z^2)^2-H*a^2*Z^4) := by
  have g : (d*W^2-A*Z^2)^2-H*a^2*Z^4 =
      (b₀^2-H*b₁^2)*(U^2-H*V^2)^2 := by
    rw [← q₁, show H*a^2*Z^4 = H*(-a*Z^2)^2 by grind, ← q₂]
    grind
  rw [g, norm]
  grind
end Identities

-- Divisor identity when σ² = 1, σ B = B and (g) = B - (σ M - M).
theorem divisor_norm {D : Type} [IntModule D] (σ : D → D)
    (sub : ∀ X Y, σ (X-Y) = σ X - σ Y)
    (B M g : D) (fixed : σ B = B) (invol : σ (σ M) = M)
    (hg : g = B - (σ M - M)) : g + σ g = 2 • B := by
  rw [hg, sub, sub, invol, fixed]
  grind

-- 0 encodes +1 and 1 encodes -1. The last entry is over 645529.
def bits : List Nat := [0,0,0,0,0,0,0,0,0,0,0,0,0,1]

theorem odd_product : bits.length = 14 ∧ bits.sum % 2 = 1 := by
  decide +kernel

/-- K indexes global constants.  A row records the local symbols at S.
The last argument to reciprocity records vanishing outside S. -/
structure LocalData (K : Type) where
  row : K → List Nat
  outside : K → Prop
  reciprocity : ∀ k, outside k → (row k).sum % 2 = 0

theorem no_constant {K : Type} (L : LocalData K) :
    ¬ ∃ k, L.outside k ∧ L.row k = bits := by
  rintro ⟨k, out, heq⟩
  have h := L.reciprocity k out
  rw [heq, odd_product.2] at h
  contradiction

variable {A G K : Type} [IntModule A] [IntModule G]

-- This hypothesis packages the separate geometry and finite arithmetic.
def represents (P : Data A G) (L : LocalData K) : Prop :=
  P.mask = .m769 → ∀ X, word (P.κ X).val (coordinates .m769) = 134528 * 256 →
    ∃ k, L.outside k ∧ L.row k = bits

theorem exclude769 (P : Data A G) (L : LocalData K) {I : A} {s n : Nat}
    (mask : P.mask = .m769) (pos : 1 ≤ s) (start : divides s I)
    (disk : P.f I = (2^n : Nat) • P.R) (geo : represents P L) : False := by
  obtain ⟨X,hX⟩ := residual_class P pos start disk
  rw [mask] at hX
  have hw : (P.κ X).val = 96 := by simpa [extras] using hX
  exact no_constant L (geo mask X (by rw [hw]; exact word96.1))

theorem remaining_cases (P : Data A G) (L : LocalData K) {I : A} {s n : Nat}
    (pos : 1 ≤ s) (start : divides s I) (disk : P.f I = (2^n : Nat) • P.R)
    (geo : represents P L) (pair849 : filter849 P) :
    (P.mask = .m561 ∧ ∃ X, (P.κ X).val = 32) ∨
    (P.mask = .m4096 ∧ ∃ X, (P.κ X).val ∈ [32,80,112]) := by
  obtain ⟨X,hX⟩ := filtered_class P pos start disk pair849
  cases mask : P.mask with
  | m769 => exact False.elim (exclude769 P L mask pos start disk geo)
  | m849 => simp [mask, remaining] at hX
  | m561 => exact Or.inl ⟨rfl,X,by simpa [mask, remaining, extras] using hX⟩
  | m4096 => exact Or.inr ⟨rfl,X,by simpa [mask, remaining, extras] using hX⟩

#print axioms word96
#print axioms binary_power
#print axioms euler_residue
#print axioms quartic_map
#print axioms coordinates_R
#print axioms on_isogenous_curve
#print axioms preimage
#print axioms second_coordinate
#print axioms common_factor
#print axioms divisor_norm
#print axioms odd_product
#print axioms no_constant
#print axioms exclude769
#print axioms remaining_cases
end Cover769
