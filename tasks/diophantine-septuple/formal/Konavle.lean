import Std
/-! Necessary square for the second Croatian family (rStation paper 130).
    The argument is algebraic; the Mordell-Weil sieve is separate Python code. -/
namespace Konavle
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

-- t = (a/b)^2, F = (d/b)^2 on the affine chart.
def F (t : Rat) := 129*t^2+48*t+48
def p (t : Rat) := 4-t
def q (t : Rat) := 2+t
def s (t : Rat) := 4+5*t
def e (t : Rat) := 1+t+t^2
def n (t : Rat) := 4-21*t-75*t^2-52*t^3
def g (t : Rat) := 8+42*t+9*t^2-107*t^3-87*t^4

def psi (t : Rat) :=
  2704*t^8-8*t^7+37057*t^6+85798*t^5+47617*t^4+
    17200*t^3-1184*t^2-2816*t+256

theorem norm_identity (t : Rat) :
    (p t)^2 * (n t)^4 + (24 * q t)^2 * t^3 *
    (9 * (g t)^2 - (s t)^2 * (e t)^2 * F t) = psi t * (n t)^2 := by
  unfold p n q g s e F psi
  grind

/-- The two original undivided equations imply the exact norm equation. -/
theorem norm_pair {u d x y : Rat} (hd : d^2 = F (u^2))
    (hx : p (u^2)*n (u^2)^2*x =
      24*u^3*q (u^2)*(3*g (u^2)+s (u^2)*e (u^2)*d))
    (hy : p (u^2)*n (u^2)^2*y =
      24*u^3*q (u^2)*(3*g (u^2)-s (u^2)*e (u^2)*d)) :
    p (u^2)^2*n (u^2)^4*(1+x*y) = psi (u^2)*n (u^2)^2 := by
  rw [← norm_identity]
  have h := congr (congrArg (fun a b : Rat => a*b) hx) hy
  grind

/-- At every admissible specialization a seventh edge forces psi to be a
    rational square. This is a necessary condition, not a converse. -/
theorem last_square {u d x y r : Rat} (hn : n (u^2) ≠ 0) (hd : d^2 = F (u^2))
    (hx : p (u^2)*n (u^2)^2*x =
      24*u^3*q (u^2)*(3*g (u^2)+s (u^2)*e (u^2)*d))
    (hy : p (u^2)*n (u^2)^2*y =
      24*u^3*q (u^2)*(3*g (u^2)-s (u^2)*e (u^2)*d))
    (hr : 1+x*y = r^2) :
    psi (u^2) = (p (u^2) * n (u^2) * r)^2 := by
  have h := norm_pair hd hx hy
  rw [hr] at h
  have hz : (psi (u^2) - (p (u^2)*n (u^2)*r)^2)*n (u^2)*n (u^2) = 0 := by
    grind
  simp only [Rat.mul_eq_zero, hn, or_false] at hz
  grind

#print axioms norm_identity
#print axioms norm_pair
#print axioms last_square
end Konavle
