import Std
/-! Two divisions on the mask 849 cover, Section 6.3.
The groups, localization, Kummer maps and local expansion are parameters.
Lean.Grind.IntModule is the standard library's additive abelian group
with its integer and natural scalar actions. Neither division step assumes a unique quotient. -/
namespace Division
open Lean.Grind
set_option maxHeartbeats 3000000

variable {A G : Type} [IntModule A] [IntModule G]

def pick (b : Bool) (x : G) : G := if b then x else 0

def word : Nat → List Nat → Nat
  | _, [] => 0
  | n, c :: cs => (if n % 2 = 1 then c else 0) ^^^ word (n/2) cs

def signature (w : Nat) : Nat :=
  word w [1048576,53756362752,37650276810,148176372480,
          166431032064,148176371712,148176372480]

def torsion (w : Nat) : Nat :=
  word w [39627,1048576,99589554176,245685551104]

def localWord (t : Nat) (a b e : Bool) : Nat :=
  torsion t ^^^ (if a ^^ e then 14529 else 0) ^^^ (if b ^^ e then 3211264 else 0)

theorem independent : ∀ i : Fin 16, torsion i.val = 0 → i = 0 := by
  decide +kernel

theorem preimage :
    ((List.range 128).filter fun w =>
      ((List.range 16).map torsion).contains (signature w)) = [0,1,72,73] := by
  decide +kernel

/-- R lists the sixteen subset sums of the generators of W, modulo 2W.
    The spanning hypothesis makes no assertion of injectivity in G/2G. -/
structure LocalData (G : Type) [IntModule G] where
  χ : G → Nat
  add : ∀ x y, χ (x + y) = χ x ^^^ χ y
  W : G → Prop
  closed : ∀ x y, W x → W y → W (x + y)
  two : ∀ x, 2 • x = 0 → W x
  R : Fin 16 → G
  empty : R 0 = 0
  columns : ∀ i, χ (R i) = torsion i.val
  span : ∀ w, W w → ∃ z, W z ∧ ∃ i, w = 2 • z + R i

theorem double_zero (L : LocalData G) (x : G) : L.χ (2 • x) = 0 := by
  rw [show 2 • x = x + x by grind, L.add, Nat.xor_self]

theorem in_span (L : LocalData G) (x : G) (hx : L.W x) :
    ∃ i : Fin 16, L.χ x = torsion i.val := by
  obtain ⟨z, _, i, rfl⟩ := L.span x hx
  exact ⟨i, by rw [L.add, double_zero, Nat.zero_xor, L.columns]⟩

/-- Saturation at 2 follows from the four independent signatures and G[2] ⊆ W. -/
theorem saturated (L : LocalData G) (x : G) (hx : L.W (2 • x)) : L.W x := by
  obtain ⟨z, hz, i, hi⟩ := L.span _ hx
  have h := congrArg L.χ hi
  rw [double_zero, L.add, double_zero, Nat.zero_xor, L.columns] at h
  rw [independent i h.symm, L.empty, AddCommMonoid.add_zero] at hi
  have k := L.two (x - z) (by grind)
  simpa only [AddCommGroup.sub_add_cancel] using L.closed _ _ k hz

theorem four_torsion (L : LocalData G) (x : G) (hx : 4 • x = 0) : L.W x :=
  saturated L x (L.two _ (by grind))

/-- The arithmetic content of the maps is an input. κ is a binary word
    in the seven-dimensional upper space. Equal words lift modulo 2A. -/
structure Data (A G : Type) [IntModule A] [IntModule G] extends LocalData G where
  loc : A → G
  locAdd : ∀ x y, loc (x + y) = loc x + loc y
  κ : A → Fin 128
  kAdd : ∀ x y, (κ (x + y)).val = (κ x).val ^^^ (κ y).val
  lift : ∀ x y, κ x = κ y → ∃ z, x = y + 2 • z
  compatible : ∀ x, χ (loc x) = signature (κ x).val
  Q : A
  T : A
  Qword : (κ Q).val = 72
  Tword : (κ T).val = 73
  twoT : 2 • T = 0
  J₀ : G
  J₁ : G
  J₂ : G
  half : loc Q = 2 • (J₀ + J₁ + J₂)
  h₀ : χ J₀ = 14529
  h₁ : χ J₁ = 3211264
  h₂ : χ J₂ = 0

theorem first_division (P : Data A G) (S : A) (hs : P.κ S = P.κ P.Q) :
    ∃ B, S - P.Q = 2 • B := by
  obtain ⟨B,h⟩ := P.lift _ _ hs
  exact ⟨B, by grind⟩

theorem loc_double (P : Data A G) (x : A) : P.loc (2 • x) = 2 • P.loc x := by
  rw [show 2 • x = x + x by grind, P.locAdd]
  grind

/-- The initial local expansion makes loc B a double modulo G[2]. -/
theorem first_ambiguity (P : Data A G) (B : A) (H J : G)
    (h : P.loc (2 • B) = 32 • H - 4 • J) :
    ∃ i : Fin 16, signature (P.κ B).val = torsion i.val := by
  rw [loc_double] at h
  let z := 8 • H - J
  have hz : 2 • (P.loc B - 2 • z) = 0 := by unfold z; grind
  obtain ⟨i, hi⟩ := in_span _ _ (P.two _ hz)
  refine ⟨i, ?_⟩
  rw [← P.compatible, ← hi]
  have eq := P.add (P.loc B - 2 • z) (2 • z)
  rw [AddCommGroup.sub_add_cancel, double_zero, Nat.xor_zero] at eq
  exact eq

theorem second_division (P : Data A G) (B : A)
    (hi : ∃ i : Fin 16, signature (P.κ B).val = torsion i.val) :
    ∃ (e t : Bool) (D : A), B = pick e P.Q + pick t P.T + 2 • D := by
  obtain ⟨i, hi⟩ := hi
  have h : (P.κ B).val ∈ ((List.range 128).filter fun w =>
      ((List.range 16).map torsion).contains (signature w)) :=
    List.mem_filter.mpr ⟨List.mem_range.mpr (P.κ B).isLt,
      List.contains_iff_mem.mpr (List.mem_map.mpr ⟨i.val, List.mem_range.mpr i.isLt, hi.symm⟩)⟩
  rw [preimage] at h
  simp only [List.mem_cons, List.not_mem_nil, or_false] at h
  have hz := P.kAdd 0 0
  rw [AddCommMonoid.add_zero, Nat.xor_self] at hz
  have r : ∃ e t, P.κ B = P.κ (pick e P.Q + pick t P.T) := by
    rcases h with h | h | h | h
    · exact ⟨false,false, Fin.ext (by rw [h, P.kAdd]; simp [pick, hz])⟩
    · exact ⟨true,true, Fin.ext (by rw [h, P.kAdd]; simp [pick, P.Qword, P.Tword])⟩
    · exact ⟨true,false, Fin.ext (by rw [h, P.kAdd]; simp [pick, hz, P.Qword])⟩
    · exact ⟨false,true, Fin.ext (by rw [h, P.kAdd]; simp [pick, hz, P.Tword])⟩
  obtain ⟨e, t, he⟩ := r
  exact ⟨e,t,P.lift _ _ he⟩

def shift (P : Data A G) (a b c : Bool) : G :=
  pick a P.J₀ + pick b P.J₁ + pick c P.J₂

def errorTerm (P : Data A G) (D : A) (H : G) (a b c e : Bool) : G :=
  P.loc D - 8 • H + shift P a b c + pick e (P.J₀ + P.J₁ + P.J₂)

/-- Four times this error vanishes. No cancellation of 4 is used. -/
theorem second_ambiguity (P : Data A G) (D : A) (H : G) (a b c e : Bool)
    (h : P.loc (2 • pick e P.Q + 4 • D) = 32 • H - 4 • shift P a b c) :
    4 • errorTerm P D H a b c e = 0 := by
  rw [P.locAdd, loc_double, show 4 • D = 2 • (2 • D) by grind,
      loc_double, loc_double] at h
  have he : P.loc (pick e P.Q) = 2 • pick e (P.J₀ + P.J₁ + P.J₂) := by
    cases e
    · have h0 := P.locAdd 0 0
      change P.loc 0 = 2 • (0 : G)
      rw [AddCommMonoid.add_zero] at h0
      grind
    · exact P.half
  rw [he] at h
  unfold errorTerm
  grind

/-- All four-torsion ambiguities contribute only a torsion word.
    The two occurrences of e cancel in the character of Section 6.3. -/
theorem local_word (P : Data A G) (D : A) (H : G) (a b c e : Bool)
    (h : 4 • errorTerm P D H a b c e = 0) :
    ∃ i : Fin 16, signature (P.κ D).val = localWord i.val a b e := by
  obtain ⟨i, hi⟩ := in_span _ _ (four_torsion P.toLocalData _ h)
  refine ⟨i, ?_⟩
  have h0 : P.χ 0 = 0 := by
    have hh := P.add 0 0
    rwa [AddCommMonoid.add_zero, Nat.xor_self] at hh
  have h8 : P.χ (8 • H) = 0 := by
    rw [show 8 • H = 2 • (4 • H) by grind, double_zero]
  have E : P.loc D = errorTerm P D H a b c e + 8 • H -
      shift P a b c - pick e (P.J₀ + P.J₁ + P.J₂) := by
    unfold errorTerm
    grind
  have neg (x : G) : P.χ (-x) = P.χ x := by
    have hh := P.add (-x) x
    rw [AddCommGroup.neg_add_cancel, h0] at hh
    have he := congrArg (· ^^^ P.χ x) hh
    simpa [Nat.xor_assoc] using he.symm
  rw [← P.compatible, E, AddCommGroup.sub_eq_add_neg, AddCommGroup.sub_eq_add_neg,
      P.add, P.add, P.add, neg, neg, hi, h8]
  cases a <;> cases b <;> cases c <;> cases e <;>
    simp [localWord, shift, pick, P.add, h0, P.h₀, P.h₁, P.h₂, Nat.xor_assoc]

/-- S is the global image of the source. In the product of completions,
    H already includes the three signs, with components (-1)^εᵢ Hᵢ. -/
theorem two_divisions (P : Data A G) (S : A) (H : G) (a b c : Bool)
    (hs : P.κ S = P.κ P.Q)
    (hd : P.loc (S - P.Q) = 32 • H - 4 • shift P a b c) :
    ∃ (B D : A) (e t : Bool) (i : Fin 16),
      S - P.Q = 2 • B ∧
      B = pick e P.Q + pick t P.T + 2 • D ∧
      S - P.Q = 2 • pick e P.Q + 4 • D ∧
      4 • errorTerm P D H a b c e = 0 ∧
      signature (P.κ D).val = localWord i.val a b e := by
  obtain ⟨B,hB⟩ := first_division P S hs
  have hi := first_ambiguity P B H (shift P a b c) (hB ▸ hd)
  obtain ⟨e,t,D,hD⟩ := second_division P B hi
  have ht : 2 • pick t P.T = 0 := by
    cases t
    · change 2 • (0 : A) = 0
      grind
    · exact P.twoT
  have hV : S - P.Q = 2 • pick e P.Q + 4 • D := by grind
  have h4 := second_ambiguity P D H a b c e (hV ▸ hd)
  obtain ⟨i,hword⟩ := local_word P D H a b c e h4
  exact ⟨B,D,e,t,i,hB,hD,hV,h4,hword⟩

#print axioms independent
#print axioms preimage
#print axioms double_zero
#print axioms in_span
#print axioms saturated
#print axioms four_torsion
#print axioms first_division
#print axioms loc_double
#print axioms first_ambiguity
#print axioms second_division
#print axioms second_ambiguity
#print axioms local_word
#print axioms two_divisions
end Division
