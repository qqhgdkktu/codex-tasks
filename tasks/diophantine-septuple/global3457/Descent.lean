import Std
/- Mikita Aharodni, 15 December 2026.
   The type A models the subgroup killed by 8. The pairing takes values
   in Bool only on second arguments killed by 2. Values elsewhere are
   unused and have no mathematical significance. -/

namespace Global3457

structure Stage (A : Type) where
  z : A
  plus : A → A → A
  two : A → A
  b : A → A → Bool
  e₁ : A
  e₂ : A

namespace Stage
variable {A : Type} (s : Stage A)
def four (x : A) := s.two (s.two x)
def low (x : A) := s.two x = s.z

/-- Only the stated pieces of the group laws, bilinearity, alternation
and the preceding descents are used. -/
structure Inputs : Prop where
  shift : ∀ x y, ∃ d, s.plus x d = y
  cancel : ∀ x d, s.plus x d = x → d = s.z
  lin : ∀ x d, s.four (s.plus x d) = s.plus (s.four x) (s.four d)
  killed : ∀ x, s.low (s.four x)
  lift : ∀ e, s.low e → ∃ x, s.four x = e
  base₁ : s.low s.e₁
  base₂ : s.low s.e₂
  span : ∀ e, s.low e → e = s.z ∨ e = s.e₁ ∨ e = s.e₂ ∨ e = s.plus s.e₁ s.e₂
  left : ∀ x y e, s.low e → s.b (s.plus x y) e = (s.b x e ^^ s.b y e)
  right : ∀ x e f, s.low e → s.low f → s.b x (s.plus e f) = (s.b x e ^^ s.b x f)
  zero : ∀ x, s.b x s.z = false
  diag : ∀ x, s.b x (s.four x) = false
  prior : ∀ x, s.four x = s.z → ∀ e, s.low e → s.b x e = false

variable {s : Stage A}

theorem equalFour (h : s.Inputs) (x y e : A) (he : s.low e)
    (q : s.four x = s.four y) : s.b x e = s.b y e := by
  obtain ⟨d,hd⟩ := h.shift x y
  subst y
  have n := h.cancel (s.four x) (s.four d) ((h.lin x d).symm.trans q.symm)
  rw [h.left x d e he, h.prior d n e he, Bool.xor_false]

theorem symmetric (h : s.Inputs) (x y : A) :
    s.b x (s.four y) = s.b y (s.four x) := by
  have t := h.diag (s.plus x y)
  rw [h.lin, h.right _ _ _ (h.killed x) (h.killed y),
      h.left _ _ _ (h.killed x), h.left _ _ _ (h.killed y),
      h.diag x, h.diag y, Bool.false_xor, Bool.xor_false] at t
  cases h₁ : s.b x (s.four y) <;> cases h₂ : s.b y (s.four x) <;>
    simp_all only [Bool.false_xor, Bool.true_xor, Bool.not_false, Bool.not_true]

/-- The measured second argument is e₁+e₂. One value suffices even
when the two possible generators have a relation. -/
theorem fullVanishing (h : s.Inputs) (y : A)
    (hy : s.four y = s.e₂) (measured : s.b y (s.plus s.e₁ s.e₂) = false) :
    ∀ x e, s.low e → s.b x e = false := by
  obtain ⟨a,ha⟩ := h.lift s.e₁ h.base₁
  have ya : s.b y s.e₂ = false := hy ▸ h.diag y
  rw [h.right _ _ _ h.base₁ h.base₂, ya, Bool.xor_false] at measured
  have ay := symmetric h a y
  rw [hy,ha,measured] at ay
  have aa : s.b a s.e₁ = false := ha ▸ h.diag a
  intro x e he
  have u : s.b a e = false := by
    rcases h.span e he with k|k|k|k
    · rw [k,h.zero]
    · rw [k,aa]
    · rw [k,ay]
    · rw [k,h.right _ _ _ h.base₁ h.base₂,aa,ay,Bool.false_xor]
  have v : s.b y e = false := by
    rcases h.span e he with k|k|k|k
    · rw [k,h.zero]
    · rw [k,measured]
    · rw [k,ya]
    · rw [k,h.right _ _ _ h.base₁ h.base₂,measured,ya,Bool.false_xor]
  rcases h.span _ (h.killed x) with k|k|k|k
  · exact h.prior x k e he
  · exact (equalFour h x a e he (k.trans ha.symm)).trans u
  · exact (equalFour h x y e he (k.trans hy.symm)).trans v
  · have t := h.lin a y
    rw [ha,hy] at t
    rw [equalFour h x (s.plus a y) e he (k.trans t.symm),h.left _ _ _ he,u,v,Bool.false_xor]

/-- Here B models the subgroup killed by 16, and down is doubling.
The duality statement furnishing annihilator is an explicit hypothesis. -/
theorem nextLift (h : s.Inputs) (y : A) (hy : s.four y = s.e₂)
    (measured : s.b y (s.plus s.e₁ s.e₂) = false)
    {B : Type} (down : B → A)
    (annihilator : ∀ x, (∀ e, s.low e → s.b x e = false) → ∃ w, down w = x) :
    ∀ x, ∃ w, down w = x :=
  fun x => annihilator x (fullVanishing h y hy measured x)

end Stage

/-- Multiplication by 2 on Sel_16 has image of order 2^9,
multiplication by 4 of order 2^6, and by 8 of order 2^3.
The variables count summands of order 2,4,8 and 16. -/
theorem elementaryDivisors (n₁ n₂ n₃ n₄ : Nat)
    (total : n₁ + 2*n₂ + 3*n₃ + 4*n₄ = 16)
    (twice : n₂ + 2*n₃ + 3*n₄ = 9)
    (four : n₃ + 2*n₄ = 6)
    (_eight : n₄ = 3) : n₁ = 4 ∧ n₂ = 0 ∧ n₃ = 0 ∧ n₄ = 3 := by omega

#check @Stage.fullVanishing
#check @Stage.nextLift
#print axioms Stage.equalFour
#print axioms Stage.symmetric
#print axioms Stage.fullVanishing
#print axioms Stage.nextLift
#print axioms elementaryDivisors
end Global3457
