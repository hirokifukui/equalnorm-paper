# en_r18_k4_hom — Theorem K4(a) at the FULLY GENERIC weight: the homogeneous scaling function [MC×2] (r18, 2026-08-27; GPT R17 P0 items 6–11, E-R18-1/2)
Status tag: **[MC×2]** for the closed form **m_λ = ±3i (λ₁²/λ₀)(1 − α_λ)(x + i)²** on the Theorem D1 model Y² = X³ − 27IX − 27J (Magma A9 + Sage logos, no normalisation);
**[MC]** (Magma, exact, D1 model) for the 8-weight comparison and the four rescale controls. Supersedes the closed form displayed in `en_r17_k4` (λ₀ = 1 there; the r17 form
±3i(λ₁/λ₀)²(1 − α_λ)(x + i)² has degree 0 in λ and is FALSE whenever λ₀ ≠ 1 — E-R18-1).
Setting: F = Q(i)(λ₀, λ₁, λ₂, x) (four indeterminates), 𝒟 = ∏(λ₀ ± λ₁ ± λ₂), F(√𝒟) as F[z]/(z² − 𝒟) (Magma) or hand-made pairs p + q√𝒟 (Sage). Our fibration: the binary quartic
q(t; x) = (Q + 2P)(Q − 2P), invariants I, J (degrees 4, 6 in λ), cubic X³ − 27IX − 27J with the single F-rational root ξ (T₂), a = 3ξ, b = 3ξ² − 27I (degrees 2, 4).
KS(α, β): A = (α−1)²u⁴ − 2(α+1)(β+1)u² + (β−1)², B = 16αβu⁴, α_λ, β_λ = (S ± √𝒟/λ₁²)/2 the roots of q_λ, c_λ = i(λ₁/λ₀)(1 − β_λ), u = c_λ(x − i)/(x + i) — all of degree 0 in λ.
- `en_r18_k4_symbolic_hom.m/.log` (Magma, A9): factor degrees [1, 2]; I, J, a, b, 𝒟 homogeneous of degree 4, 6, 2, 4, 4 (checked by λ ↦ 2λ); m found by the norm/half-trace
  method; **both orderings: b/a² = B/A², a = m²A, b = m⁴B, both substitutions; (H1) the r17 displayed form: FALSE; (H2) the homogeneous form: TRUE; (H3) A, B invariant under
  λ ↦ 2λ and m(2λ) = ±2m(λ)** (√𝒟 ↦ 4√𝒟); planted c ↦ 2c fails. The log prints m = p + q√𝒟 with p = (3i/2)(λ₀² + λ₁² − λ₂²)(x + i)²/λ₀, q = −(3i/2)(x + i)²/λ₀, which equals
  3i(λ₁²/λ₀)(1 − α_λ)(x + i)² since 1 − α_λ = (λ₀² + λ₁² − λ₂² − √𝒟)/(2λ₁²).
- `en_r18_k4_symbolic_hom_sage.sage/.log` (Sage 10.8, logos): independent implementation (hand-made quadratic extension, Singular factorisation); the homogeneous form is
  **verified, not searched**: invariant, a = m²A, b = m⁴B, both directions by coefficient comparison, both orderings; the r17 form gives a = m²A, b = m⁴B: False; m(2λ) = 2m(λ)
  with A, B invariant: True; planted c ↦ 2c and m ↦ 2m fail.
- `en_r18_k4_pilot_v2.m/.log` (Magma, A9): the eight r17 weights (2,3,9), (5,2,4), (1,2,5), (3,1,7), (2,7,3), (4,9,7), (1,−3,7), (11,4,3) on the **D1 model** (the r17 pilot used
  `WeierstrassModel`, a different model — E-R18-2); the found m is compared directly with both forms: the r17 form holds only at the two weights with λ₀ = 1, the homogeneous
  form 8/8, both orderings; a = m²A, b = m⁴B 8/8. The in-script rescale block at the end raised a Magma runtime error (parents: each weight built its own FunctionField) and
  is superseded by the next file; the eight VERDICT lines precede the error.
- `en_r18_k4_rescale.m/.log` (Magma, A9): (1,2,5)→c=2, (3,1,7)→2, (1,3,7)→3, (2,5,11)→5 on ONE function field: a(cλ) = c²a(λ), b(cλ) = c⁴b(λ), m(cλ) = ±c·m(λ) (true), m(cλ) = ±m(λ)
  (false), the homogeneous closed form at λ and cλ (true), both orderings.
Anchors: `EN-R18-K4S VERDICT`, `EN-R18-K4S ordering … scale 1 : (H1)`, `EN-R18-K4SS VERDICT`, `EN-R18-K4SS ordering (…): (H1)`, `EN-R18-K4H weight … VERDICT`, `EN-R18-K4R weight … c = …`.
Provenance: A9 `~/magma/jobs`, `~/magma/logs` (md5 identical, this directory); logos `~/sage_jobs`; exploration/r18_k4_hom/ (same bytes).
