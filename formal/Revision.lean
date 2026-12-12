import Std
/-! Finite parts of the two rank calculations and the reduction at 283.
No rank calculations over number fields are assumed as Lean theorems. -/
namespace Revision
set_option maxHeartbeats 8000000
set_option maxRecDepth 8192

-- Columns of the split descent, in the order used in the paper.
theorem four_primes :
    ∀ z a b c e f g t : Bool,
    (a ^^ (t && b) ^^ (!t && c)) = false →
    (a ^^ (!t && b) ^^ (t && c)) = false →
    e = (z ^^ a ^^ b ^^ c) →
    (e ^^ (t && c) ^^ (t && f) ^^ (!t && g)) = false →
    (a ^^ e ^^ (t && b) ^^ (!t && f) ^^ (t && g)) = false →
    b = a ∧ c = a ∧ e = (z ^^ a) ∧ f = z ∧ g = e := by decide

theorem norm_prime (s c : Bool) :
    ∀ f g e b j k l t : Bool,
    (c ^^ (t && f) ^^ (!t && g)) = false →
    (c ^^ (!t && f) ^^ (t && g)) = false →
    (c ^^ f ^^ g) = false →
    b = (s ^^ c) →
    (e ^^ b ^^ j ^^ k ^^ l) = false →
    (s ^^ e ^^ b ^^ (t && g) ^^ (t && j) ^^ (!t && k) ^^ l) = false →
    (e ^^ (t && f) ^^ (!t && j) ^^ (t && k) ^^ l) = false →
    c = false ∧ f = false ∧ g = false ∧ b = s ∧ j = s ∧ k = s ∧ e = (s ^^ l) := by
  cases s <;> cases c <;> decide +kernel

-- Homogeneous x-coordinate doubling for y²=x(x²+231x+70).
-- The second coordinate vanishes at infinity.
def twice (r : Nat × Nat) : Nat × Nat :=
  let (x,z) := r
  let t := (x*x + 283*z*z - 70*z*z) % 283
  (t*t % 283, (4*x*z*(x*x + 231*x*z + 70*z*z)) % 283)

def test283 (x : Nat) : Bool :=
  let (a,b) := twice (twice (x,1))
  let hit := b == 0 || a == (253*b)%283 || a == (174*b)%283
  let rhs := (x*(x*x + 231*x + 70)) % 283
  !hit || rhs^141 % 283 == 282 || (if x == 0 then 70 else x)^141 % 283 == 1

theorem all_abscissas : (List.range 283).all test283 = true := by decide +kernel

theorem odd_character (x : Nat) (hx : x < 283) :
    test283 x = true :=
  List.all_eq_true.mp all_abscissas x (List.mem_range.mpr hx)

theorem nonsquares : 50^141 % 283 = 282 ∧ 229^141 % 283 = 282 := by decide +kernel

-- The following checks are conditional on the columns in Section 6.
-- Words are packed least significant bit first. Addition is bitwise XOR.
def word : Nat → List Nat → Nat
  | _, [] => 0
  | n, c :: cs => (if n % 2 = 1 then c else 0) ^^^ word (n/2) cs

def signature (w : Nat) : Nat :=
  word w [1048576,53756362752,37650276810,148176372480,
          166431032064,148176371712,148176372480]

def torsion (w : Nat) : Nat :=
  word w [39627,1048576,99589554176,245685551104]

def functional (x : Nat) : Bool :=
  x.testBit 1 ^^ x.testBit 6 ^^ x.testBit 16

def residue : Nat → List Nat → Nat
  | _, [] => 1
  | w, a :: as => ((if w % 2 = 1 then a else 1) * residue (w/2) as) % 283

def firstBit (w : Nat) : Bool :=
  let v := word w [9,250,20,0,0,0,0]
  let r := residue v [213,114,150,19,222,50,181,259]
  r^141 % 283 == 282

theorem torsion_preimage :
    ((List.range 128).filter fun w =>
      ((List.range 16).map torsion).contains (signature w)) = [0,1,72,73] := by
  decide +kernel

theorem functional_agrees :
    ∀ w : Fin 128, functional (signature w.val) = firstBit w.val := by
  decide +kernel

def localWord (t : Nat) (a b e : Bool) : Nat :=
  torsion t ^^^ (if a ^^ e then 14529 else 0) ^^^ (if b ^^ e then 3211264 else 0)
  -- The third half-point has zero signature.

theorem local_parity :
    ∀ (t : Fin 16) (a b e : Bool), functional (localWord t.val a b e) = (a ^^ b) := by
  decide +kernel

-- None is the point at infinity. A finite abscissa may be zero.
def eligible (x : Fin 283) : Bool :=
  let u := x.val
  let (a,b) := twice (twice (u,1))
  let hit := b == 0 || a == (253*b)%283 || a == (174*b)%283
  let rhs := (u*(u*u+231*u+70))%283
  hit && !(rhs^141 % 283 == 282)

def finiteBit (x : Fin 283) : Bool :=
  (if x.val == 0 then 70 else x.val)^141 % 283 != 1

theorem reduced_bit (x : Fin 283) (ok : eligible x = true) : finiteBit x = false := by
  have h := odd_character x.val x.isLt
  simp only [eligible, Bool.and_eq_true, Bool.not_eq_true'] at ok
  simp [test283, ok.1, ok.2] at h
  simp [finiteBit, h]

/-- Compatibility of the displayed finite data forces equal signs.
    The number-field interpretation of the hypotheses is external. -/
theorem signs_agree (w : Fin 128) (t : Fin 16) (a b e : Bool) (x : Option (Fin 283))
    (loc : signature w.val = localWord t.val a b e)
    (red : x.elim true eligible = true)
    (link : firstBit w.val = x.elim false finiteBit) :
    a = b := by
  have h : (a ^^ b) = false := by
    rw [← local_parity t a b e, ← loc, functional_agrees, link]
    cases x with
    | none => rfl
    | some u => exact reduced_bit u red
  cases a <;> cases b <;> simp_all

#print axioms torsion_preimage
#print axioms functional_agrees
#print axioms local_parity
#print axioms reduced_bit
#print axioms signs_agree


#print axioms four_primes
#print axioms norm_prime
#print axioms all_abscissas
#print axioms odd_character
#print axioms nonsquares
end Revision
