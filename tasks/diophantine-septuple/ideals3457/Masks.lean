import Std
/- Mikita Aharodni. Three valuation differences in each of 52 pairs of products. -/
namespace S3457.Masks
def evenDot (r k : Nat) : Bool :=
  ((List.range 4).foldl (fun s i => if r.testBit i && k.testBit i then s + 1 else s) 0) % 2 == 0
def remaining (rows : List Nat) : List Nat :=
  (List.range 16).filter (fun k => rows.all (fun r => evenDot r k))
def inputs : List (List Nat) := [
  [6, 9, 5],
  [5, 9, 10],
  [6, 5, 10],
  [6, 10, 9],
  [6, 5, 10],
  [5, 10, 6],
  [6, 5, 10],
  [10, 6, 5],
  [5, 6, 10],
  [10, 9, 5],
  [5, 10, 9],
  [9, 5, 6],
  [10, 5, 6],
  [10, 5, 6],
  [10, 6, 9],
  [6, 9, 5],
  [5, 6, 10],
  [9, 5, 10],
  [9, 6, 5],
  [9, 5, 10],
  [5, 6, 10],
  [9, 5, 10],
  [9, 6, 10],
  [6, 10, 5],
  [10, 5, 6],
  [6, 9, 10],
  [10, 5, 6],
  [10, 5, 6],
  [9, 5, 10],
  [5, 10, 6],
  [5, 6, 10],
  [5, 6, 10],
  [10, 9, 6],
  [5, 10, 9],
  [5, 9, 6],
  [5, 10, 9],
  [10, 5, 9],
  [10, 5, 6],
  [10, 5, 6],
  [10, 5, 6],
  [5, 10, 9],
  [5, 9, 6],
  [10, 9, 6],
  [6, 9, 10],
  [10, 5, 9],
  [6, 10, 9],
  [6, 10, 5],
  [5, 6, 10],
  [6, 9, 5],
  [10, 6, 9],
  [9, 6, 5],
  [9, 6, 5]
  ]
set_option maxRecDepth 8192
set_option maxHeartbeats 3200000
theorem all_masks : inputs.length = 52 ∧
    inputs.all (fun rs => remaining rs == [0,15]) = true := by decide +kernel
#print axioms all_masks
#check all_masks
end S3457.Masks
