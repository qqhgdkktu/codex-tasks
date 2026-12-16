import Std
/- Finite checks for the S3457 relative descent. Mikita Aharodni.
   The response masks, the input bits, and the valuation rows are numerical inputs. -/
namespace Orbit3457
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

def dot (m a : Nat) : Nat :=
  let n := m &&& a
  (n + n / 2 + n / 4 + n / 8 + n / 16 + n / 32 + n / 64 + n / 128) % 2

def solve (rows : List (Nat × Nat)) : List Nat :=
  (List.range 256).filter fun m => rows.all fun (u,b) => dot m u == b

def baseA : List (Nat × Nat) :=
  [(246,0),(16,1),(245,0),(85,0),(72,1),(220,1),(177,0),(20,0)]

def baseB : List (Nat × Nat) :=
  [(246,0),(16,1),(245,0),(76,0),(85,0),(124,1),(177,0),(20,0)]

theorem alternate : solve baseA = [87] := by decide +kernel
theorem original : solve baseB = [87] := by decide +kernel

theorem recovered : [246,16,245,76,85,124,177,20].map (dot 87) =
    [0,1,0,0,0,1,0,0] := by decide +kernel

def admissible : List Nat := (List.range 128).filter fun m => dot m 5 == 0
theorem fibres : admissible.length = 64 ∧ 32 ∈ admissible ∧ 64 ∈ admissible ∧
    112 ∈ admissible := by decide +kernel

#print axioms alternate
#print axioms original
#print axioms recovered
#print axioms fibres
end Orbit3457
