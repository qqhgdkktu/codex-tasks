import Std
/- Mikita Aharodni, 15 December 2026.
   Integer steps in the verification of vertical corrections.
   Inputs are valuations. The geometric and ideal-theoretic
   identifications giving the hypotheses are separate arguments. -/
namespace Tower3457

/-- A norm parity and the minimum recover both parities. -/
theorem twoPlaces (x y : Int) (sum : (x+y)%2 = 0)
    (low : (min (2*x) (2*y))%4 = 0) : x%2 = 0 ∧ y%2 = 0 := by
  omega

/-- If a product has even valuation, the two valuations
    have the same parity as their minimum. -/
theorem factorMinimum (l r : Int) (h : (l+r)%2 = 0) :
    l%2 = min l r%2 ∧ r%2 = min l r%2 := by
  omega

/-- The two projected ideal tests imply the parity needed for a
    corrected projector factor at both conjugate places. The quantities
    a and b are half-valuations of the norm in odd masks and zero in
    even masks. The values u and v come from the correcting element. -/
theorem correctedFactor (l r s t a b u v : Int)
    (h : (l+r)%2 = 0) (k : (s+t)%2 = 0)
    (sum : (u+a+min l r + (v+b+min s t))%2 = 0)
    (low : (min (2*(u+a+min l r)) (2*(v+b+min s t)))%4 = 0) :
    (u+a-l)%2 = 0 ∧ (v+b-s)%2 = 0 := by
  obtain ⟨hl, hs⟩ := twoPlaces _ _ sum low
  obtain ⟨hlr, _⟩ := factorMinimum _ _ h
  obtain ⟨hst, _⟩ := factorMinimum _ _ k
  omega

/-- The off-diagonal matrix of the four characters is invertible
    on valuation parities. -/
theorem unorientedWeights (a b c d : Int) :
    ((b+c+d)%2=0 ∧ (a+c+d)%2=0 ∧ (a+b+d)%2=0 ∧ (a+b+c)%2=0) ↔
    (a%2=0 ∧ b%2=0 ∧ c%2=0 ∧ d%2=0) := by
  omega

#print axioms twoPlaces
#print axioms factorMinimum
#print axioms correctedFactor
#print axioms unorientedWeights
#check @correctedFactor
end Tower3457
