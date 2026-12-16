import Std
/- Mikita Aharodni. Each input integer packs 70 Legendre bits at one prime.
   The columns represent 66 norms and four target classes, in that order.
   The arithmetic leading to these rows is verified by audit.py outside Lean. -/
namespace S3457
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192
def witnesses : List (List Nat) :=
  [[885443715538058477568, 368934881474191032320, 442721857769029238784, 1033017668127734890496],
   [885443715538058477568, 1033017668127734890496],
   [885443715538058477568, 442721857769029238784, 1033017668127734890496],
   [442721857769029238784, 1033017668127734890496]]

def total (v : List Nat) : Nat := v.foldl (fun x y => x ^^^ y) 0

theorem fourSeparators :
    witnesses.map total = [2^66, 2^67, 2^68, 2^69] := by decide +kernel

#print axioms fourSeparators
end S3457
