import Std

/- Mikita Aharodni, 13 December 2026.
   Finite linear algebra for the S3457 descent.
   Input tables are checked separately over the integers. -/
namespace Septuple.Masks
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

/-- Add the selected columns over F₂, packed with the low bit first. -/
def takeBits : Nat → List Nat → Nat
 | _, [] => 0
 | m, a :: xs => (if m % 2 == 1 then a else 0) ^^^ takeBits (m / 2) xs

def table : List (List Nat) :=
  [[73,217,212,142,39,220,84],
   [51,132,20,13,152,226,4],
   [62,254,124,109,128,181,15],
   [100,231,135,108,159,97,18]]

def independent (k : Nat) : Bool :=
  let v := table.map (takeBits k)
  (List.range 15).all fun j => takeBits (j+1) v != 0

theorem all_combinations :
    (List.range 127).all (fun k => independent (k+1)) = true := by
  decide +kernel

/-- The reduction of the class must lie in the stated local span. -/
def allowed (width : Nat) (rows : List (List Nat)) : List Nat :=
  let spaces := rows.map fun row => (List.range width).map (fun n => takeBits n row)
  (List.range 128).filter fun n =>
    (rows.zip spaces).all fun (row, s) => s.contains (takeBits n row)

def first : List (List Nat) := [[9,29,5,12,0,27,17], [18,17,12,12,17,12,20]]
def higher : List (List Nat) :=
  [[5,15,12,9,18,6,5], [29,0,17,9,3,0,18], [30,5,27,29,17,18,3]]

theorem half_filter : allowed 32 first = List.range 32 := by decide +kernel
theorem division_filter : allowed 16 higher = List.range 16 := by decide +kernel
theorem cyclic_factor_test :
    higher.all (fun r =>
      let s := ((List.range 16).map (fun n => takeBits n r)).eraseDups
      s.length == 8 && !(s.contains (takeBits 16 r))) = true := by
  decide +kernel

theorem two_parts :
    22937600 = 2^17 * 175 ∧ 12500303872 = 2^15 * 381479 ∧
    29934682112 = 2^16 * 456767 := by decide +kernel

#print axioms all_combinations
#print axioms half_filter
#print axioms division_filter
#print axioms cyclic_factor_test
#print axioms two_parts
end Septuple.Masks
