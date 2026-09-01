# en_r17_p5_stage2_v2 — P5 Stage 2, corrected direction + independent Sage leg [MC×2] (r17, 2026-08-27; GPT R16 §4.2, §4.5, items 23–44; E-R17-1)
Status tag: **[MC×2]** for the explicit isomorphism of generic fibres J_λ ⊗ L(x) ≅ KS(α_λ, β_λ) ⊗ L(u) at λ = (1,3,7), L = Q(i, √165), and λ = (2,5,11), L = Q(i, √14);
Magma (A9, `en_r17_p5_stage2_v2.m`, log `en_r17_p5_stage2_v2.log`, 0.1 s) and from-scratch Sage (logos, `en_r17_p5_stage2_sage.sage`, log `en_r17_p5_stage2_sage.log`, ~1 min).
Convention (E-R17-1): our curve Fo = Y² − X(X² + aX + b) over L(x), KS curve Fk = Y² − X(X² + A(u)X + B(u)), u = c(x − i)/(x + i), m² = a/A ∈ L(x).
**KS → our: (X_KS, Y_KS) ↦ (m²X_KS, m³Y_KS)** (Fo(m²X, m³Y) = m⁶Fk); **our → KS: (X, Y) ↦ (m⁻²X, m⁻³Y)**; both verified by substitution into the curve polynomials,
compositions the identity. The r16 certificate `exploration/r16_p5stage2/` verified the same identities a = m²A, b = m⁴B and mislabelled the direction; its log is kept unchanged.
- Magma leg: candidates recomputed as in r16 (8 per fibre = the two orderings of (α, β), their S₃-images, and the u ↦ −u twins ±c, which have the same (A, B)); 8/8 and 8/8 both
  directions; planted controls: 2m fails 0/8 pass, the r16 mislabelled direction fails 0/8 pass, (A, B) of a candidate with a different (α, β) fails 0/8 pass.
  (`en_r17_p5_stage2_v2_run1_voidctrl.log` in exploration/: the first run of v2 took the ±c twin as the control candidate, which has the same (A,B) — control void, not a failure.)
- Sage leg (independent inputs): our curve from the completion-of-the-square model of z² = q(t; x) (no Magma data), 2-torsion form by the unique L(x)-root of the cubic;
  (α, β, c) from the **closed form** of Prop. K3 (α, β roots of q_λ(z) = λ₁²z² − (λ₁² + λ₂² − λ₀²)z + λ₂², c = i(λ₁/λ₀)(1 − β)), both orderings; square root of a/A by
  factorisation over L[x]; a = m²A, b = m⁴B; both directions by substitution. Controls: sign of the middle coefficient of A flipped (fails at the invariant), b ↦ 4b (fails at
  b = m⁴B), c ↦ 2c (fails at the invariant); synthetic positive control (KS scaled by m₀ = x + 2) recovers m₀ up to sign. Also disc q_λ = 𝒟_λ (wall product) at both fibres.
Anchors: `EN-R17-P5S2V2 <fibre> VERDICT` / `NEGCTRL`, `EN-R17-P5S2S (<λ>) VERDICT` / `CONTROLS`, `EN-R17-P5S2S OVERALL`. Provenance: exploration/r17_p5stage2_v2/ (same bytes).
