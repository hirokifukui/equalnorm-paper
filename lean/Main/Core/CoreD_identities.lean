/-
  EqualNorm_r2/CoreD_identities.lean — equalnorm_paper, Core C (a) and Core D (D1): the polynomial identities,
  kernel-checked over an arbitrary commutative ring (2026-08-25, claude.ai, direct authorship, no Claude Code).
  Certificates re-derived here: en_r1_gpt_rederive EN-R1-A (central character), EN-R1-B (sections at t = ±i),
  EN-R1-C (discriminant factorisation, constant 110592 = 2^12·27).
-/
import Mathlib

namespace EqualNorm

section
variable {R : Type*} [CommRing R]

/-- weighted data on P^1 × P^1 (affine chart) -/
def Pw (l0 l1 : R) (x0 x1 : R) : R := l0 * x0 * (1 + x1^2) + l1 * x1 * (1 + x0^2)
def Qw (l2 : R) (x0 x1 : R) : R := l2 * (1 + x0^2) * (1 + x1^2)

/-- Core C (a): λ2 · f0 f1 f2 = 2 Q^2 (Q − Z), i.e. f0 f1 f2 = (Q/λ2)^2 · 2λ2(Q−Z) whenever λ2 is invertible. -/
theorem central_character_identity (l0 l1 l2 x0 x1 Z : R) :
    l2 * ((1 + x0^2) * (1 + x1^2) * (2 * Qw l2 x0 x1 * (Qw l2 x0 x1 - Z)))
      = 2 * (Qw l2 x0 x1)^2 * (Qw l2 x0 x1 - Z) := by
  unfold Qw; ring

/-- Core C (a), form with the square root W: if W^2 = 2λ2(Q−Z) then λ2^2 · f0 f1 f2 = (Q W)^2. -/
theorem central_character_square (l0 l1 l2 x0 x1 Z W : R)
    (hW : W^2 = 2 * l2 * (Qw l2 x0 x1 - Z)) :
    l2^2 * ((1 + x0^2) * (1 + x1^2) * (2 * Qw l2 x0 x1 * (Qw l2 x0 x1 - Z)))
      = (Qw l2 x0 x1 * W)^2 := by
  unfold Qw at *; linear_combination (-(l2 * (1 + x0 ^ 2) * (1 + x1 ^ 2))^2) * hW

/-- the fibre quartic of the base-x0 fibration: Δ_λ(x, t) = (Q + 2P)(Q − 2P) -/
def quart (l0 l1 l2 x t : R) : R := (Qw l2 x t + 2 * Pw l0 l1 x t) * (Qw l2 x t - 2 * Pw l0 l1 x t)

/-- EN-R1-B: at t = i (i^2 = −1) the fibre quartic is the square (2 λ1 (1+x^2))^2 — the universal sections. -/
theorem quart_at_i (l0 l1 l2 x i : R) (hi : i^2 = -1) :
    quart l0 l1 l2 x i = (2 * l1 * (1 + x^2))^2 := by
  unfold quart Qw Pw
  linear_combination (l2^2 * (1 + x^2)^2 * (1 + i^2) - 4 * l0^2 * x^2 * (1 + i^2)
    - 8 * l0 * l1 * x * i * (1 + x^2) - 4 * l1^2 * (1 + x^2)^2) * hi

/-- binary-quartic invariants I, J of a t-quartic a0 t^4 + a1 t^3 + a2 t^2 + a3 t + a4 -/
def invI (a0 a1 a2 a3 a4 : R) : R := 12 * a0 * a4 - 3 * a1 * a3 + a2^2
def invJ (a0 a1 a2 a3 a4 : R) : R :=
  72 * a0 * a2 * a4 - 27 * a0 * a3^2 - 27 * a1^2 * a4 + 9 * a1 * a2 * a3 - 2 * a2^3

/-- coefficients of Δ_λ(x, t) in t (computed by hand from (Q+2P)(Q−2P); their correctness is
    itself certified by `quart_coeffs` below). -/
def c4 (l0 l1 l2 x : R) : R := l2^2 * (1 + x^2)^2 - 4 * l0^2 * x^2
def c3 (l0 l1 l2 x : R) : R := -8 * l0 * l1 * x * (1 + x^2)
def c2 (l0 l1 l2 x : R) : R := 2 * l2^2 * (1 + x^2)^2 - 8 * l0^2 * x^2 - 4 * l1^2 * (1 + x^2)^2
def c1 (l0 l1 l2 x : R) : R := -8 * l0 * l1 * x * (1 + x^2)
def c0 (l0 l1 l2 x : R) : R := l2^2 * (1 + x^2)^2 - 4 * l0^2 * x^2

theorem quart_coeffs (l0 l1 l2 x t : R) :
    quart l0 l1 l2 x t
      = c4 l0 l1 l2 x * t^4 + c3 l0 l1 l2 x * t^3 + c2 l0 l1 l2 x * t^2 + c1 l0 l1 l2 x * t + c0 l0 l1 l2 x := by
  unfold quart Qw Pw c4 c3 c2 c1 c0; ring

/-- Core D (D1), EN-R1-C: 4 I^3 − J^2 = 110592 · λ1^4 λ2^4 (x^2+1)^8 · ∏_{ε,δ=±1} (2 ε λ0 x + (λ1 + δ λ2)(x^2+1)). -/
theorem discriminant_factorisation (l0 l1 l2 x : R) :
    4 * (invI (c4 l0 l1 l2 x) (c3 l0 l1 l2 x) (c2 l0 l1 l2 x) (c1 l0 l1 l2 x) (c0 l0 l1 l2 x))^3
      - (invJ (c4 l0 l1 l2 x) (c3 l0 l1 l2 x) (c2 l0 l1 l2 x) (c1 l0 l1 l2 x) (c0 l0 l1 l2 x))^2
    = 110592 * l1^4 * l2^4 * (x^2 + 1)^8
        * (2 * l0 * x + (l1 + l2) * (x^2 + 1)) * (-2 * l0 * x + (l1 + l2) * (x^2 + 1))
        * (2 * l0 * x + (l1 - l2) * (x^2 + 1)) * (-2 * l0 * x + (l1 - l2) * (x^2 + 1)) := by
  unfold invI invJ c4 c3 c2 c1 c0; ring

end

end EqualNorm

#print axioms EqualNorm.central_character_identity
#print axioms EqualNorm.central_character_square
#print axioms EqualNorm.quart_at_i
#print axioms EqualNorm.quart_coeffs
#print axioms EqualNorm.discriminant_factorisation
