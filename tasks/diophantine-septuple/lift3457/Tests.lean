import Std
/- Finite arithmetic for the S3457 relative descent. Mikita Aharodni.
   The residue and local Kummer matrices are input data. -/
namespace Lift3457
set_option maxHeartbeats 4000000
set_option maxRecDepth 4096

def dot (m a : Nat) : Nat :=
  let n := m &&& a
  (n + n / 2 + n / 4 + n / 8 + n / 16 + n / 32 + n / 64 + n / 128) % 2

def kernel (size : Nat) (rows : List Nat) : List Nat :=
  (List.range size).filter fun m => rows.all fun a => dot m a == 0

def first : List Nat := [9, 93, 91, 95, 5, 62]
def extra : List Nat := [1, 44]
def responses : List Nat := [246, 16, 245, 76, 85, 124, 177, 20]

theorem sixPlaces : kernel 128 first = [0,112] := by decide +kernel
theorem sevenPlaces : kernel 128 (first ++ extra) = [0] := by decide +kernel
theorem eightTests : kernel 256 responses = [0] := by decide +kernel

#print axioms sixPlaces
#print axioms sevenPlaces
#print axioms eightTests
end Lift3457
