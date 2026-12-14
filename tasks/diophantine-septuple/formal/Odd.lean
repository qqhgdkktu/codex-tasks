import Std
/-! Divisibility from the odd-place tests on the four Konavle covers.
    This file takes the arithmetic implications of the finite lists as inputs.
    The group-level deductions work in any additive abelian group. -/
namespace Odd
open Lean.Grind
set_option maxHeartbeats 3000000

variable {A G : Type} [IntModule A] [IntModule G]

inductive Mask where
  | m561 | m769 | m849 | m4096

def qWord : Mask → Nat
  | .m561 => 16
  | _ => 72

def tWord : Mask → Nat
  | .m561 | .m4096 => 49
  | .m769 => 85
  | .m849 => 73

def first : Mask → List Nat
  | .m561 => [0,16,33,49]
  | .m769 => [0,29,72,85]
  | .m849 => [0,1,72,73]
  | .m4096 => [0,49,72,121]

def later : Mask → List Nat
  | .m561 | .m4096 => [0,49]
  | .m769 => [0,85]
  | .m849 => [0,73]

theorem first_words (m : Mask) : ∀ w : Fin 128, w.val ∈ first m →
    w.val = 0 ∨ w.val = tWord m ∨ w.val = qWord m ∨ w.val = qWord m ^^^ tWord m := by
  cases m <;> decide +kernel

theorem later_words (m : Mask) : ∀ w : Fin 128, w.val ∈ later m →
    w.val = 0 ∨ w.val = tWord m := by
  cases m <;> decide +kernel

theorem independent (m : Mask) :
    qWord m ≠ 0 ∧ qWord m ≠ tWord m ∧ tWord m ≠ 0 := by
  cases m <;> decide

/-- S = Q(u), Q = Q₀, T = T′. The ordered seven-bit Kummer coordinates
    are additive and equal coordinates imply equality modulo doubles. -/
structure Data (A : Type) [IntModule A] where
  mask : Mask
  S : A
  Q : A
  T : A
  κ : A → Fin 128
  kAdd : ∀ x y, (κ (x + y)).val = (κ x).val ^^^ (κ y).val
  lift : ∀ x y, κ x = κ y → ∃ z, x = y + 2 • z
  source : κ S = κ Q
  q : (κ Q).val = qWord mask
  t : (κ T).val = tWord mask
  twoT : 2 • T = 0

/-- Each kernel is the kernel of reduction at one of the selected places.
    Only closure under negation and the two possible source reductions
    are required. The choice of reduction sign may depend on the place. -/
structure Reductions (P : Data A) where
  Place : Type
  ker : Place → A → Prop
  neg : ∀ p x, ker p x → ker p (-x)
  source : ∀ p, ker p (P.S - P.Q) ∨ ker p (P.S + P.Q)

/-- X reduces at every place either to zero or to -2Q. -/
def passes {P : Data A} (R : Reductions P) (X : A) : Prop :=
  ∀ p, R.ker p X ∨ R.ker p (X + 2 • P.Q)

/-- These two implications are the arithmetic input from the odd-place lists.
    The second one is required for every k from 2 through 10, inclusive. -/
structure Tests {P : Data A} (R : Reductions P) : Prop where
  one : ∀ D, passes R (2 • D) → (P.κ D).val ∈ first P.mask
  higher : ∀ k : Nat, 2 ≤ k → k ≤ 10 → ∀ D,
    passes R ((2^k : Nat) • D) → (P.κ D).val ∈ later P.mask

def signed (b : Bool) (x : A) : A := if b then -x else x

def multiple (k : Nat) (x : A) : Prop := ∃ y, x = (2^k : Nat) • y

theorem both_signs {P : Data A} (R : Reductions P) (b : Bool) :
    passes R (signed b P.S - P.Q) := by
  intro p
  cases b
  · change R.ker p (P.S - P.Q) ∨ R.ker p (P.S - P.Q + 2 • P.Q)
    rw [show P.S - P.Q + 2 • P.Q = P.S + P.Q by grind]
    exact R.source p
  · change R.ker p (-P.S - P.Q) ∨ R.ker p (-P.S - P.Q + 2 • P.Q)
    rcases R.source p with h | h
    · right
      rw [show -P.S - P.Q + 2 • P.Q = -(P.S - P.Q) by grind]
      exact R.neg _ _ h
    · left
      rw [show -P.S - P.Q = -(P.S + P.Q) by grind]
      exact R.neg _ _ h

theorem zero_word (P : Data A) : (P.κ 0).val = 0 := by
  have h := P.kAdd 0 0
  rwa [AddCommMonoid.add_zero, Nat.xor_self] at h

theorem double_word (P : Data A) (X : A) : (P.κ (2 • X)).val = 0 := by
  rw [show 2 • X = X + X by grind, P.kAdd, Nat.xor_self]

/-- At the first step, the Q component fixes a single orientation of S. -/
theorem choose_sign {P : Data A} {R : Reductions P} (F : Tests R) :
    ∃ b : Bool, multiple 2 (signed b P.S - P.Q) := by
  obtain ⟨D,hD⟩ := P.lift _ _ P.source
  have hpass : passes R (2 • D) := by
    rw [show 2 • D = signed false P.S - P.Q by change 2 • D = P.S - P.Q; grind]
    exact both_signs _ _
  have candidates := first_words _ _ (F.one D hpass)
  have ht := P.twoT
  rcases candidates with h | h | h | h
  · obtain ⟨C,hC⟩ := P.lift D 0 (Fin.ext (h.trans (zero_word P).symm))
    exact ⟨false,C,by change P.S - P.Q = 4 • C; grind⟩
  · obtain ⟨C,hC⟩ := P.lift D P.T (Fin.ext (h.trans P.t.symm))
    refine ⟨false,C,?_⟩
    change P.S - P.Q = 4 • C
    rw [hD,hC,NatModule.nsmul_add,ht]
    grind
  · obtain ⟨C,hC⟩ := P.lift D P.Q (Fin.ext (h.trans P.q.symm))
    exact ⟨true,-C-P.Q,by change -P.S - P.Q = 4 • (-C - P.Q); grind⟩
  · have eq : P.κ D = P.κ (P.Q + P.T) := Fin.ext (by rw [h, P.kAdd, P.q, P.t])
    obtain ⟨C,hC⟩ := P.lift _ _ eq
    refine ⟨true,-C-P.Q,?_⟩
    change -P.S - P.Q = 4 • (-C - P.Q)
    rw [hD,hC,NatModule.nsmul_add,NatModule.nsmul_add,ht]
    grind

theorem pow_succ (k : Nat) (X : A) :
    (2^(k + 1) : Nat) • X = (2^k : Nat) • (2 • X) := by
  rw [Nat.pow_succ, NatModule.mul_nsmul]

theorem torsion_killed (P : Data A) (k : Nat) (hk : 1 ≤ k) :
    (2^k : Nat) • P.T = 0 := by
  cases k with
  | zero => omega
  | succ n => rw [pow_succ, P.twoT, NatModule.nsmul_zero]

theorem step {P : Data A} {R : Reductions P} (F : Tests R)
    (b : Bool) (k : Nat) (hk : 2 ≤ k) (hm : k ≤ 10)
    (h : multiple k (signed b P.S - P.Q)) :
    multiple (k+1) (signed b P.S - P.Q) := by
  obtain ⟨D,hD⟩ := h
  have hpass : passes R ((2^k : Nat) • D) := hD ▸ both_signs R b
  rcases later_words _ _ (F.higher k hk hm D hpass) with w | w
  · obtain ⟨C,hC⟩ := P.lift D 0 (Fin.ext (w.trans (zero_word P).symm))
    exact ⟨C, by rw [hD, hC, AddCommMonoid.zero_add, pow_succ]⟩
  · obtain ⟨C,hC⟩ := P.lift D P.T (Fin.ext (w.trans P.t.symm))
    exact ⟨C, by rw [hD, hC, NatModule.nsmul_add, torsion_killed P k (by omega),
      AddCommMonoid.zero_add, pow_succ]⟩

theorem iterate {P : Data A} {R : Reductions P} (F : Tests R) (b : Bool)
    (h : multiple 2 (signed b P.S - P.Q)) (k : Nat) (hk : 2 ≤ k) (hm : k ≤ 11) :
    multiple k (signed b P.S - P.Q) := by
  induction k with
  | zero => omega
  | succ k ih =>
    by_cases h2 : k = 1
    · subst k; exact h
    · exact step F b k (by omega) (by omega) (ih (by omega) (by omega))

/-- The same sign works at all stages. No assumption on the full
    two-primary torsion subgroup is needed for this existence result. -/
theorem global_2048 {P : Data A} {R : Reductions P} (F : Tests R) :
    ∃ (b : Bool) (C : A), P.S - signed b P.Q = 2048 • C := by
  obtain ⟨b,h⟩ := choose_sign F
  obtain ⟨C,hC⟩ := iterate F b h 11 (by decide) (by decide)
  cases b
  · change P.S - P.Q = 2048 • C at hC
    exact ⟨false,C,hC⟩
  · change -P.S - P.Q = 2048 • C at hC
    exact ⟨true,-C,by change P.S - -P.Q = 2048 • -C; grind⟩

theorem lower {x : A} {m n : Nat} (h : multiple n x) (le : m ≤ n) :
    multiple m x := by
  obtain ⟨y,hy⟩ := h
  refine ⟨(2^(n-m) : Nat) • y, ?_⟩
  rw [← NatModule.mul_nsmul, ← Nat.pow_add, Nat.add_sub_of_le le, hy]

theorem all_levels {P : Data A} {R : Reductions P} (F : Tests R) :
    ∃ b : Bool, ∀ k : Nat, k ≤ 11 → multiple k (P.S - signed b P.Q) := by
  obtain ⟨b,C,hC⟩ := global_2048 F
  have h : multiple 11 (P.S - signed b P.Q) := ⟨C,hC⟩
  exact ⟨b,fun _ le => lower h le⟩

theorem scale_sub (n : Nat) (x y : A) :
    n • (x - y) = n • x - n • y := by
  rw [← IntModule.zsmul_natCast_eq_nsmul, IntModule.zsmul_sub,
      IntModule.zsmul_natCast_eq_nsmul, IntModule.zsmul_natCast_eq_nsmul]

theorem subtract {x y : A} {n : Nat} (hx : multiple n x) (hy : multiple n y) :
    multiple n (x - y) := by
  obtain ⟨u,hu⟩ := hx
  obtain ⟨v,hv⟩ := hy
  exact ⟨u - v, by rw [scale_sub, hu, hv]⟩

/-- An opposite local sign forces divisibility of twice the control point. -/
theorem opposite {S Q : G} {b c : Bool} {m n : Nat}
    (h : multiple m (S - signed b Q)) (g : multiple n (S - signed c Q))
    (hne : b ≠ c) : multiple (min m n) (2 • Q) := by
  have x := lower h (Nat.min_le_left m n)
  have y := lower g (Nat.min_le_right m n)
  cases b <;> cases c
  · exact False.elim (hne rfl)
  · change multiple _ (S - Q) at x
    change multiple _ (S - -Q) at y
    rw [show 2 • Q = (S - -Q) - (S - Q) by grind]
    exact subtract y x
  · change multiple _ (S - -Q) at x
    change multiple _ (S - Q) at y
    rw [show 2 • Q = (S - -Q) - (S - Q) by grind]
    exact subtract x y
  · exact False.elim (hne rfl)

theorem map_multiple (f : A → G) (add : ∀ x y, f (x + y) = f x + f y)
    (n : Nat) (x : A) : f (n • x) = n • f x := by
  induction n with
  | zero =>
    have h := add 0 0
    rw [AddCommMonoid.add_zero] at h
    rw [NatModule.zero_nsmul, NatModule.zero_nsmul]
    grind
  | succ n ih =>
    rw [NatModule.add_one_nsmul, add, ih, NatModule.add_one_nsmul]

theorem localize (f : A → G) (add : ∀ x y, f (x + y) = f x + f y)
    {S Q : A} {b : Bool} {m : Nat} (h : multiple m (S - signed b Q)) :
    multiple m (f S - signed b (f Q)) := by
  obtain ⟨C,hC⟩ := h
  refine ⟨f C, ?_⟩
  have h0 := add 0 0
  rw [AddCommMonoid.add_zero] at h0
  have hm := add (-Q) Q
  rw [AddCommGroup.neg_add_cancel] at hm
  have hb : f (signed b Q) = signed b (f Q) := by
    cases b
    · rfl
    · change f (-Q) = -f Q
      grind
  have e := congrArg f (AddCommGroup.sub_eq_iff.mp hC)
  rw [add, hb, map_multiple f add] at e
  exact AddCommGroup.sub_eq_iff.mpr e

/-- Once b is fixed globally, every local sign c agrees with b at places
    where the stated divisibility of 2Q is ruled out. -/
theorem local_agreement (f : A → G) (add : ∀ x y, f (x + y) = f x + f y)
    {S Q : A} {b c : Bool} {s : Nat} (global : multiple 11 (S - signed b Q))
    (disk : multiple s (f S - signed c (f Q)))
    (obstruction : ¬multiple (min s 11) (2 • f Q)) : c = b := by
  exact Decidable.byContradiction fun h => obstruction (opposite disk (localize f add global) h)

/-- The extra global torsion input is needed only below. -/
def fullTwo (P : Data A) : Prop := ∀ X, 2 • X = 0 → X = 0 ∨ X = P.T

theorem no_double_torsion {P : Data A} (ht : fullTwo P) (X : A)
    (hx : 2 • (2 • X) = 0) : 2 • X = 0 := by
  rcases ht _ hx with h | h
  · exact h
  · have eq := double_word P X
    rw [h, P.t] at eq
    exact False.elim ((independent _).2.2 eq)

theorem power_torsion {P : Data A} (ht : fullTwo P) (n : Nat) (X : A)
    (h : (2^n : Nat) • X = 0) : 2 • X = 0 := by
  induction n generalizing X with
  | zero =>
    rw [Nat.pow_zero, NatModule.one_nsmul] at h
    rw [h, NatModule.nsmul_zero]
  | succ n ih =>
    rw [pow_succ] at h
    exact no_double_torsion ht X (ih _ h)

theorem control_obstruction {P : Data A} (ht : fullTwo P) :
    ¬ multiple 2 (2 • P.Q) := by
  rintro ⟨C,h⟩
  change 2 • P.Q = 4 • C at h
  have two : 2 • (P.Q - 2 • C) = 0 := by grind
  have hw : (P.κ P.Q).val = (P.κ (P.Q - 2 • C)).val := by
    have e := P.kAdd (P.Q - 2 • C) (2 • C)
    rwa [AddCommGroup.sub_add_cancel, double_word, Nat.xor_zero] at e
  rw [P.q] at hw
  rcases ht _ two with z | t
  · rw [z, zero_word] at hw
    exact (independent _).1 hw
  · rw [t, P.t] at hw
    exact (independent _).2.1 hw

theorem unique_sign {P : Data A} (ht : fullTwo P) {b c : Bool}
    (h : multiple 11 (P.S - signed b P.Q)) (g : multiple 11 (P.S - signed c P.Q)) :
    b = c := by
  exact Decidable.byContradiction fun hn =>
    control_obstruction ht (lower (opposite h g hn) (by decide))

def sign (b : Bool) : Int := if b then -1 else 1

theorem sign_action (b : Bool) (x : A) : sign b • x = signed b x := by
  cases b
  · exact IntModule.one_zsmul _
  · change (-1 : Int) • x = -x
    rw [IntModule.neg_zsmul, IntModule.one_zsmul]

theorem twice_int (a : Int) (X : A) : (2*a) • X = 2 • (a • X) := by
  rw [IntModule.mul_zsmul]
  exact IntModule.zsmul_natCast_eq_nsmul 2 _

theorem int_word (P : Data A) (a : Int) :
    (P.κ (a • P.Q)).val = if a % 2 = 1 then qWord P.mask else 0 := by
  by_cases odd : a % 2 = 1
  · have eq : a = 2 * (a / 2) + 1 := by omega
    rw [ite_eq_left odd]
    conv => lhs; rw [eq, IntModule.add_zsmul, twice_int, IntModule.one_zsmul]
    rw [P.kAdd, double_word, Nat.zero_xor, P.q]
  · have eq : a = 2 * (a / 2) := by omega
    rw [ite_eq_right odd, eq, twice_int, double_word]

/-- Dividing a relation by 2 is legitimate up to a possibly nonzero
    two-torsion point. The coefficient of Q must nevertheless be even. -/
theorem halve_coefficient {P : Data A} (ht : fullTwo P) (a : Int) (C : A)
    (h : 2 • (a • P.Q - 2 • C) = 0) :
    ∃ b : Int, a = 2 * b ∧ 2 • (b • P.Q - C) = 0 := by
  have hw := P.kAdd (a • P.Q - 2 • C) (2 • C)
  rw [AddCommGroup.sub_add_cancel, double_word, Nat.xor_zero, int_word] at hw
  have even : a % 2 ≠ 1 := by
    intro odd
    rw [ite_eq_left odd] at hw
    rcases ht _ h with hz | hz
    · rw [hz, zero_word] at hw
      exact (independent _).1 hw
    · rw [hz, P.t] at hw
      exact (independent _).2.1 hw
  have eq : a = 2 * (a / 2) := by omega
  refine ⟨a / 2, eq, no_double_torsion ht _ ?_⟩
  rw [eq, twice_int, ← scale_sub] at h
  exact h

theorem factor_coefficient {P : Data A} (ht : fullTwo P) (k : Nat) (a : Int)
    (D : A) (h : 2 • (a • P.Q - (2^k : Nat) • D) = 0) :
    ∃ b : Int, a = (2^k : Int) * b := by
  induction k generalizing a with
  | zero => exact ⟨a, by simp⟩
  | succ k ih =>
    rw [Nat.pow_succ, Nat.mul_comm, NatModule.mul_nsmul] at h
    obtain ⟨t,e,ht'⟩ := halve_coefficient ht a _ h
    obtain ⟨b,hb⟩ := ih t ht'
    exact ⟨b, by rw [e, hb, Int.pow_succ, Int.mul_comm _ 2, Int.mul_assoc]⟩

theorem quotient_word {P : Data A} (ht : fullTwo P) (k : Nat) (hk : k ≤ 10)
    (D : A) (b : Int) (h : multiple 11 ((2^k : Nat) • (D - b • P.Q))) :
    let v := if b % 2 = 1 then qWord P.mask else 0
    (P.κ D).val = v ∨ (P.κ D).val = v ^^^ tWord P.mask := by
  obtain ⟨C,hC⟩ := lower h (show k + 1 ≤ 11 by omega)
  have hz : (2^k : Nat) • (D - b • P.Q - 2 • C) = 0 := by
    rw [scale_sub, ← pow_succ, hC, AddCommGroup.sub_self]
  have two := power_torsion ht k _ hz
  have hw : (P.κ D).val = (P.κ (b • P.Q)).val ^^^
      (P.κ (D - b • P.Q - 2 • C)).val := by
    have e := P.kAdd (b • P.Q) ((D - b • P.Q - 2 • C) + 2 • C)
    rw [show b • P.Q + (D - b • P.Q - 2 • C + 2 • C) = D by grind,
        P.kAdd, double_word, Nat.xor_zero] at e
    exact e
  rw [int_word] at hw
  rcases ht _ two with z | t
  · rw [z, zero_word, Nat.xor_zero] at hw
    exact Or.inl hw
  · rw [t, P.t] at hw
    exact Or.inr hw

/-- For any integer a and k ≤ 11, the coefficient of a second division
    agrees with the global sign modulo 2^k. For k ≤ 10 the quotient
    also determines the word of D up to the torsion word. -/
theorem coefficient_congruence {P : Data A} (ht : fullTwo P)
    {e : Bool} (global : multiple 11 (P.S - signed e P.Q))
    (k : Nat) (hk : k ≤ 11) (a : Int) (D : A)
    (hd : P.S - a • P.Q = (2^k : Nat) • D) :
    ∃ b : Int, sign e - a = (2^k : Int) * b ∧
      (k ≤ 10 →
        let v := if b % 2 = 1 then qWord P.mask else 0
        (P.κ D).val = v ∨ (P.κ D).val = v ^^^ tWord P.mask) := by
  obtain ⟨C,hC⟩ := lower global hk
  have eq : (sign e - a) • P.Q = (2^k : Nat) • (D - C) := by
    rw [IntModule.sub_zsmul, sign_action, scale_sub, ← hd, ← hC]
    grind
  have he : 2 • ((sign e - a) • P.Q - (2^k : Nat) • (D - C)) = 0 := by
    rw [eq, AddCommGroup.sub_self, NatModule.nsmul_zero]
  obtain ⟨b,hb⟩ := factor_coefficient ht k _ _ he
  refine ⟨b,hb,?_⟩
  intro small
  apply quotient_word ht k small D b
  have hscale : (sign e - a) • P.Q = (2^k : Nat) • (b • P.Q) := by
    rw [hb, IntModule.mul_zsmul, ← IntModule.zsmul_natCast_eq_nsmul, Int.natCast_pow]
    rfl
  rw [scale_sub, ← hscale, IntModule.sub_zsmul, sign_action, ← hd,
    show P.S - a • P.Q - (signed e P.Q - a • P.Q) = P.S - signed e P.Q by grind]
  exact global

#print axioms first_words
#print axioms later_words
#print axioms independent
#print axioms both_signs
#print axioms zero_word
#print axioms double_word
#print axioms choose_sign
#print axioms pow_succ
#print axioms torsion_killed
#print axioms step
#print axioms iterate
#print axioms global_2048
#print axioms lower
#print axioms all_levels
#print axioms scale_sub
#print axioms subtract
#print axioms opposite
#print axioms map_multiple
#print axioms localize
#print axioms local_agreement
#print axioms no_double_torsion
#print axioms power_torsion
#print axioms control_obstruction
#print axioms unique_sign
#print axioms sign_action
#print axioms twice_int
#print axioms int_word
#print axioms halve_coefficient
#print axioms factor_coefficient
#print axioms quotient_word
#print axioms coefficient_congruence
end Odd
