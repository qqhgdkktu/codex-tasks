import Cover4096

/-! Case 849 and the assembled residual-class argument.

The local computations in the number field, the comparison with the
binary tables, and the mathematical norm implication remain external.
The final implication no longer takes the abstract pairing-row filter. -/
namespace Cover849
open Residual Lean.Grind
set_option maxHeartbeats 3000000
set_option maxRecDepth 8192

theorem packed :
    word 32 (coordinates .m849) = 132224 * 256 ∧
    word 32 (coordinates .m849) = word 32 (coordinates .m4096) ∧
    132224 = 2^7+2^10+2^17 := by
  decide +kernel

theorem finite_preimage : ∀ w : Fin 128,
    (hit .m849 false false w.val = true ↔ w.val ∈ [0,1,72,73]) ∧
    (hit .m849 false true w.val = true ↔ w.val ∈ [32,33,104,105]) ∧
    hit .m849 true false w.val = false ∧ hit .m849 true true w.val = false := by
  decide +kernel

-- Dual conic equation guarantees a double intersection with the line.
theorem tangent {R : Type} [CommRing R] (a b l A d D : R)
    (dual : 4*(d*l^2-A*b*l+D*b^2) = (4*d*D-A^2)*a^2) :
    (2*b*l-A*a^2)^2 - 4*(b^2-d*a^2)*(l^2-D*a^2) = 0 := by
  have eq : (2*b*l-A*a^2)^2 - 4*(b^2-d*a^2)*(l^2-D*a^2) =
      a^2*(4*(d*l^2-A*b*l+D*b^2) - (4*d*D-A^2)*a^2) := by grind
  rw [eq, dual]
  grind

namespace Two
open Cover4096.Two

-- After division by an even power, the first coefficient can have
-- order one. Here y is always a unit, so its derivative suffices.
def data : List Sample :=
  [⟨2,28,46,67,3,1,15⟩,⟨2,100,34,101,2,1,11⟩,⟨4,336,2015,2031,9,1,56⟩]

def checkRow (s : Sample) : Bool :=
  let n := 2*s.e+3
  let sq := fun z => mul (digits n z) (digits n z)
  let u := mul (digits n s.unit) (sq s.x)
  let v := mul (digits n s.c) (sq s.y)
  let err := axpy (-1) v (axpy (-1) u (sq s.z))
  (s.two % 2 == 0) && (s.c % 2 == 1) && (s.y % 2 == 1) &&
    vanishes (digits n s.two).tail n err

theorem witnesses : data.length = 3 ∧ data.all checkRow = true := by
  decide +kernel

theorem precision (e : Nat) : 2*e+3 > 2*e := by omega
end Two

theorem odd_residues :
    (∀ x : Fin 3, x.val^2 % 3 ≠ 2) ∧
    1^2 % 3 = 1 ∧ 2^2 % 19 = 4 ∧ 264850^2 % 645529 = 404773 := by
  decide +kernel

def orders : List Int := [13,3,22,-1,5,0,0,0,2,0]
def margins : List Nat := [21,21,55,3,2,2,1,1,1,1]

-- The first three zeros use the dyadic conics. The last is the
-- nonunit test for c over 645529. The other six places follow
-- the unit formula for c, with c nonsquare at the fourth entry.
def row : List Nat :=
  [0,0,0] ++ ((orders.drop 3).take 6).zipIdx.map
    (fun p => Cover561.oddBit p.1 (p.2 == 0)) ++ [0]

theorem local_table :
    row = [0,0,0,1,0,0,0,0,0,0] ∧
    margins.length = 10 ∧ margins.all (· > 0) := by
  decide +kernel

theorem product : row.sum % 2 = 1 := by decide +kernel

variable {K : Type}

def admits (L : Cover769.LocalData K) : Prop :=
  ∃ k, L.outside k ∧ L.row k = row

theorem obstruction (L : Cover769.LocalData K) : ¬ admits L := by
  rintro ⟨k, out, heq⟩
  have h := L.reciprocity k out
  rw [heq, product] at h
  contradiction

theorem no_global_point (L : Cover769.LocalData K) (HasPoint : Prop)
    (norm_argument : HasPoint → admits L) : ¬ HasPoint :=
  fun h => obstruction L (norm_argument h)

variable {A G J M N : Type} [IntModule A] [IntModule G]

def represents (P : Data A G) (L : Cover769.LocalData K) : Prop :=
  P.mask = .m849 → ∀ X, word (P.κ X).val (coordinates .m849) = 132224 * 256 →
    admits L

theorem exclude_word (P : Data A G) (L : Cover769.LocalData K)
    (geo : represents P L) (mask : P.mask = .m849) (X : A) :
    (P.κ X).val ≠ 32 := by
  intro eq
  apply obstruction L
  apply geo mask X
  rw [eq, packed.1]

theorem all_four (P : Data A G) (L : Cover769.LocalData K)
    (R : Cover4096.Symbols J) (U : Cover769.LocalData M)
    (V : Cover769.LocalData N) {I : A} {s n : Nat}
    (pos : 1 ≤ s) (start : divides s I) (disk : P.f I = (2^n : Nat) • P.R)
    (geo4096 : Cover4096.represents P R) (geo561 : Cover561.represents P U)
    (geo769 : Cover769.represents P V) (geo849 : represents P L) : False := by
  obtain ⟨mask,X,hX⟩ := Cover4096.only849 P R U V pos start disk geo4096 geo561 geo769
  exact exclude_word P L geo849 mask X hX

#print axioms packed
#print axioms finite_preimage
#print axioms tangent
#print axioms Two.witnesses
#print axioms Two.precision
#print axioms odd_residues
#print axioms local_table
#print axioms product
#print axioms obstruction
#print axioms no_global_point
#print axioms exclude_word
#print axioms all_four

end Cover849
