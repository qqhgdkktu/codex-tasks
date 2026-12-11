import Std

/-!
Scalar part of notes/transfer.md. All constants are exact.
These statements do not construct a spectrum, an entropy or a quantum channel.
The final implication takes the analytic and spectral estimates as hypotheses.
-/
namespace Depolarizing.Transfer

def q : Rat := 41670001 / 200000000
def t₀ : Rat := 7222 / 10000
def t₁ : Rat := 7219 / 10000
def t₂ : Rat := 1 - 4*q/3
def z (t : Rat) : Rat := (1-t)/(2*t)
def L : Rat := 36 / 100000
def h : Rat := 175 / 10000000000

theorem normalization :
    3 * (64966 / 1000000 : Rat) = 194898 / 1000000 ∧
    q - 4167 / 20000 = 5 / 1000000000 ∧ t₂ = 108329999 / 150000000 ∧
    t₁ < t₂ ∧ t₂ < t₀ ∧ 0 < h ∧ h < L := by
  decide +kernel

theorem simulations :
    (z t₀ + L)*t₁/t₀ < z t₁ ∧ (z t₂ + 1)*t₀/t₂ < z t₀ + h + 1 := by
  decide +kernel

def a : Rat := 1-t₀
def reMin : Rat := 19/100
def imMax : Rat := 18/10000

theorem sector :
    reMin < z t₀ + L/2 - L*(20+1/20)/4 ∧
    z t₀ + L/2 + L*(20+1/20)/4 < 195/1000 ∧
    L*(20-1/20)/4 < imMax ∧ imMax/(a+reMin) < 4/1000 ∧
    519*a*imMax/(reMin*(a+reMin)) < 292/100 ∧
    (z t₀ + L)/(a + z t₀ + L) < 411/1000 := by
  decide +kernel

-- Cleared denominators: thermal weight and Chebyshev remainder.
theorem truncations :
    (411:Nat)^520 * 10^201 < 2 * 1000^520 ∧
    (2:Nat) * 10^6 * 10^197 < 3 * 19 * 20^155 ∧
    2 * (201*4+3) < (2:Nat) * 10^3 ∧
    2 + 3*10 < (10:Nat)^3 := by
  decide +kernel

theorem loss_fraction :
    78^2 * ((68/10)*h + 2*L/10000000) / (L-h) =
      (181108512/89995625 : Rat) ∧
    (181108512/89995625 : Rat) < 202/100 := by
  decide +kernel

open Lean Grind Std

-- Entropies in units of 10^(-195) bits, lengths in units of 10^(-10).
-- The hypotheses are the endpoint, the uniform approximation at two
-- points, the Radau estimate and the integral bound, and data processing.
theorem positive_of_estimates {R : Type} [CommRing R] [LE R] [LT R]
    [LawfulOrderLT R] [IsLinearOrder R] [OrderedRing R]
    (start step target p₀ pₕ area : R)
    (base : 21200000 ≤ start)
    (approx₀ : start ≤ p₀ + 1) (approxₕ : pₕ ≤ step + 1)
    (radau : 3599825 * (p₀ - pₕ + 2) ≤ 6084 * area)
    (integral : area ≤ 68000000 * 175 + 2 * 3600000)
    (simulation : step ≤ target) :
    1000000 < target := by
  grind

-- Trace distance <= 10^(-193). Entropies in units of 10^(-195).
theorem finite_budget :
    2 * 100 * (12 + 4*193 + 2) < (200000:Nat) ∧
    700000 + 784 + 200000 < (1000000:Nat) ∧
    (700000:Nat) * 10^393 = 7 * 10^195 * 10^203 := by
  decide +kernel

#print axioms normalization
#print axioms simulations
#print axioms sector
#print axioms truncations
#print axioms loss_fraction
#print axioms positive_of_estimates
#print axioms finite_budget
end Depolarizing.Transfer
