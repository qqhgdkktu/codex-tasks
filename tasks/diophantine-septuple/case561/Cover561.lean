import Obstruction

/-! Case 561 and the joint consequence of the two reciprocal products.
The number-field calculations, geometric implication and reciprocity
remain hypotheses. The third input filter849 applies only to label 849. -/
namespace Cover561
open Lean.Grind Residual
set_option maxHeartbeats 1500000

theorem word32 :
    word 32 (coordinates .m561) = 3904 * 256 ∧
    word 32 (coordinates .m561) = word 12 universal ∧
    3904 = 2^6 + 2^8 + 2^9 + 2^10 + 2^11 ∧
    word 4 (coordinates .m561) = 33819156 ∧ 33819156 % 256 = 20 := by
  decide +kernel

theorem finite_preimage : ∀ w : Fin 128,
    (hit .m561 false false w.val = true ↔ w.val ∈ [0,1,16,17,32,33,48,49]) ∧
    hit .m561 false true w.val = false ∧
    hit .m561 true false w.val = false ∧ hit .m561 true true w.val = false := by
  decide +kernel

def evalPoly (x : Int) (coeffs : List Int) : Int :=
  coeffs.foldr (fun a z => a + x*z) 0

def fieldPoly : List Int := [360432,-26352,-46356,6432,-668,40,51,-2,1]
def betaNum : List Int :=
  [152340910428,33831464544,-10930867340,-314795620,-364500149,-86930054,
   -2240032,-1519082]
def cNum : List Int :=
  [-336598841057020896,15909432931742856,51272342566209522,-5411396467544440,
   -621627067157689,116987818291512,-38526139561681,-1977833135410]

theorem reduction_at_seven :
    evalPoly 7 fieldPoly % 17 = 0 ∧
    (4529280444 : Int) % 17 = 7 ∧ (53600952 : Int) % 17 = 3 ∧
    (evalPoly 7 betaNum - 4529280444*11) % 17 = 0 ∧
    (evalPoly 7 cNum - 53600952*3) % 17 = 0 := by
  decide +kernel

theorem unique_residues : ∀ t : Fin 17,
    (((t.val : Int)*53600952 - evalPoly 7 cNum) % 17 = 0 ↔ t.val = 3) ∧
    (((t.val : Int)*4529280444 - evalPoly 7 betaNum) % 17 = 0 ↔ t.val = 11) := by
  decide +kernel

theorem nonsquare_three :
    3^8 % 17 = 16 ∧ ∀ t : Fin 17, t.val^2 % 17 ≠ 3 := by
  decide +kernel

-- Orders of the conic errors and v(2) at the three dyadic places.
theorem dyadic_precision : ∀ pair ∈ ([(7,2),(10,2),(12,4)] : List (Nat × Nat)),
    pair.1 ≥ 2*pair.2+3 ∧ pair.1 > 2*(pair.2+1) := by
  simp

-- At an odd place with c a unit the bit is the product of the
-- order parity with the nonsquare indicator of the residue of c.
def oddBit (order : Int) (nonsquare : Bool) : Nat :=
  if nonsquare then order.natAbs % 2 else 0

theorem unit_parity (order : Int) (ns : Bool) (even : order.natAbs % 2 = 0) :
    oddBit order ns = 0 := by
  simp [oddBit, even]

-- The booleans at even orders can be arbitrary. Positions 3 and 9
-- (counting from zero) have odd order and residues 1 mod 3 and 3 mod 17.
def row (ns : Nat → Bool) : List Nat :=
  [0,0,0,oddBit 7 false,oddBit 4 (ns 4),oddBit 4 (ns 5),
   oddBit 0 (ns 6),oddBit 0 (ns 7),oddBit 0 (ns 8),oddBit (-1) true,
   oddBit 2 (ns 10),oddBit (-2) (ns 11),oddBit 0 (ns 12),oddBit 0 (ns 13),
   oddBit 0 (ns 14)]

theorem odd_product (ns : Nat → Bool) :
    (row ns).length = 15 ∧ (row ns).sum % 2 = 1 := by
  have he (n : Int) (h : n.natAbs % 2 = 0) (k : Nat) :
      oddBit n (ns k) = 0 := unit_parity n _ h
  unfold row
  simp only [he (0 : Int) (by decide),he 2 (by decide),he (-2) (by decide),
             he 4 (by decide)]
  decide +kernel

theorem no_constant {K : Type} (L : Cover769.LocalData K) :
    ¬ ∃ (k : K) (ns : Nat → Bool), L.outside k ∧ L.row k = row ns := by
  rintro ⟨k, ns, out, he⟩
  have h := L.reciprocity k out
  rw [he, (odd_product ns).2] at h
  contradiction

variable {A G K J : Type} [IntModule A] [IntModule G]

def represents (P : Data A G) (L : Cover769.LocalData K) : Prop :=
  P.mask = .m561 → ∀ X, word (P.κ X).val (coordinates .m561) = 3904 * 256 →
    ∃ (k : K) (ns : Nat → Bool), L.outside k ∧ L.row k = row ns

theorem exclude561 (P : Data A G) (L : Cover769.LocalData K) {I : A} {s n : Nat}
    (mask : P.mask = .m561) (pos : 1 ≤ s) (start : divides s I)
    (disk : P.f I = (2^n : Nat) • P.R) (geo : represents P L) : False := by
  obtain ⟨X,hX⟩ := residual_class P pos start disk
  rw [mask] at hX
  have hw : (P.κ X).val = 32 := by simpa [extras] using hX
  exact no_constant L (geo mask X (by rw [hw]; exact word32.1))

theorem only4096 (P : Data A G) (L : Cover769.LocalData K)
    (M : Cover769.LocalData J) {I : A} {s n : Nat}
    (pos : 1 ≤ s) (start : divides s I) (disk : P.f I = (2^n : Nat) • P.R)
    (geo561 : represents P L) (geo769 : Cover769.represents P M)
    (pair849 : filter849 P) :
    P.mask = .m4096 ∧ ∃ X, (P.κ X).val ∈ [32,80,112] := by
  rcases Cover769.remaining_cases P M pos start disk geo769 pair849 with h | h
  · exact False.elim (exclude561 P L h.1 pos start disk geo561)
  · exact h

#print axioms word32
#print axioms finite_preimage
#print axioms reduction_at_seven
#print axioms unique_residues
#print axioms nonsquare_three
#print axioms dyadic_precision
#print axioms unit_parity
#print axioms odd_product
#print axioms no_constant
#print axioms exclude561
#print axioms only4096
end Cover561
