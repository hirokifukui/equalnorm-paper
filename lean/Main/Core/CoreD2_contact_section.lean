/-
  EqualNorm_r2/CoreD2_contact_section.lean — equalnorm_paper, Core D (D2): the contact-section identity (S)
  (GPT R2 §8, 2026-08-25), kernel-checked over an arbitrary commutative ring (2026-08-25, claude.ai, direct authorship,
  no Claude Code). CAS legs: en_r3_contact_identity (Magma, A9) and en_r3_contact_identity (Sage, logos).
  Notation: t = (a x + 1)/(x − a); tden = x − a, tnum = a x + 1; Pn = (x−a)^2 P(x,t), Qn = (x−a)^2 Q(x,t).
-/
import Mathlib

namespace EqualNorm

section
variable {R : Type*} [CommRing R]

/-- weighted data on P^1 × P^1 (affine chart), as in CoreD_identities -/
def Pw' (l0 l1 : R) (x0 x1 : R) : R := l0 * x0 * (1 + x1^2) + l1 * x1 * (1 + x0^2)
def Qw' (l2 : R) (x0 x1 : R) : R := l2 * (1 + x0^2) * (1 + x1^2)
def quart' (l0 l1 l2 x t : R) : R := (Qw' l2 x t + 2 * Pw' l0 l1 x t) * (Qw' l2 x t - 2 * Pw' l0 l1 x t)

/-- A_- = (λ0 − λ1)^2 − λ2^2,  A_+ = (λ0 + λ1)^2 − λ2^2 -/
def Aminus (l0 l1 l2 : R) : R := (l0 - l1)^2 - l2^2
def Aplus (l0 l1 l2 : R) : R := (l0 + l1)^2 - l2^2

/-- H_a(x) = (a^2 (λ0 − λ1) + λ0 + λ1)(x^2 − 1) − 4 a λ1 x -/
def Hc (l0 l1 a x : R) : R := (a^2 * (l0 - l1) + l0 + l1) * (x^2 - 1) - 4 * a * l1 * x

/-- (x − a)^2 · P(x, (a x + 1)/(x − a)) and (x − a)^2 · Q(x, (a x + 1)/(x − a)), cleared of denominators -/
def Pn (l0 l1 a x : R) : R := l0 * x * ((x - a)^2 + (a * x + 1)^2) + l1 * (a * x + 1) * (x - a) * (1 + x^2)
def Qn (l2 a x : R) : R := l2 * (1 + x^2) * ((x - a)^2 + (a * x + 1)^2)

/-- Identity (S): Qn^2 − 4 Pn^2 − (x^2+1)^2 H_a^2 = −(a^2+1)(x^2+1)^4 (A_- a^2 + A_+). -/
theorem contact_identity (l0 l1 l2 a x : R) :
    (Qn l2 a x)^2 - 4 * (Pn l0 l1 a x)^2 - (x^2 + 1)^2 * (Hc l0 l1 a x)^2
      = -(a^2 + 1) * (x^2 + 1)^4 * (Aminus l0 l1 l2 * a^2 + Aplus l0 l1 l2) := by
  unfold Qn Pn Hc Aminus Aplus; ring

/-- clearing denominators: if t (x − a) = a x + 1 then (x − a)^4 Δ_λ(x, t) = Qn^2 − 4 Pn^2. -/
theorem contact_clear (l0 l1 l2 a x t : R) (ht : t * (x - a) = a * x + 1) :
    (x - a)^4 * quart' l0 l1 l2 x t = (Qn l2 a x)^2 - 4 * (Pn l0 l1 a x)^2 := by
  have h1 : (x - a)^2 * Qw' l2 x t = Qn l2 a x := by
    unfold Qw' Qn; linear_combination (l2 * (1 + x^2) * (t * (x - a) + (a * x + 1))) * ht
  have h2 : (x - a)^2 * Pw' l0 l1 x t = Pn l0 l1 a x := by
    unfold Pw' Pn; linear_combination (l0 * x * (t * (x - a) + (a * x + 1)) + l1 * (1 + x^2) * (x - a)) * ht
  unfold quart'
  linear_combination ((x - a)^2 * Qw' l2 x t + Qn l2 a x) * h1 - 4 * ((x - a)^2 * Pw' l0 l1 x t + Pn l0 l1 a x) * h2

/-- On the weight double cover A_- a^2 + A_+ = 0 the cleared quartic is the square ((x^2+1) H_a)^2:
    the contact (1,1)-curve t = (a x + 1)/(x − a) carries the section Z = ± (x^2+1) H_a / (x − a)^2. -/
theorem contact_section_square (l0 l1 l2 a x : R)
    (hA : Aminus l0 l1 l2 * a^2 + Aplus l0 l1 l2 = 0) :
    (Qn l2 a x)^2 - 4 * (Pn l0 l1 a x)^2 = ((x^2 + 1) * Hc l0 l1 a x)^2 := by
  linear_combination contact_identity l0 l1 l2 a x + (-(a^2 + 1) * (x^2 + 1)^4) * hA

/-- combined: t (x − a) = a x + 1 and A_- a^2 + A_+ = 0 give (x − a)^4 Δ_λ(x, t) = ((x^2+1) H_a)^2. -/
theorem contact_section (l0 l1 l2 a x t : R) (ht : t * (x - a) = a * x + 1)
    (hA : Aminus l0 l1 l2 * a^2 + Aplus l0 l1 l2 = 0) :
    (x - a)^4 * quart' l0 l1 l2 x t = ((x^2 + 1) * Hc l0 l1 a x)^2 := by
  rw [contact_clear l0 l1 l2 a x t ht]; exact contact_section_square l0 l1 l2 a x hA

/-- recovery of the wall section: A_+ = 0 and a = 0 (t = 1/x). -/
theorem contact_wall (l0 l1 l2 x : R) (hw : Aplus l0 l1 l2 = 0) :
    (Qn l2 0 x)^2 - 4 * (Pn l0 l1 0 x)^2 = ((x^2 + 1) * Hc l0 l1 0 x)^2 := by
  apply contact_section_square; simp [hw]

end

end EqualNorm

#print axioms EqualNorm.contact_identity
#print axioms EqualNorm.contact_clear
#print axioms EqualNorm.contact_section_square
#print axioms EqualNorm.contact_section
#print axioms EqualNorm.contact_wall
