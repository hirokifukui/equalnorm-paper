# en_r17_k4 — generic explicit J₁ (Theorem K4): J_λ ≅ KS(α_λ, β_λ) at the GENERIC weight [MC×2] (r17, 2026-08-27; GPT R16 priority 3, items 55–68)
> **r18 erratum (E-R18-1/2, 2026-08-27).** The closed form below was read off at λ₀ = 1 and displayed as ±3i(λ₁/λ₀)²(1 − α_λ)(x + i)², which has degree 0 in λ and is FALSE for
> λ₀ ≠ 1; the correct homogeneous form is **±3i(λ₁²/λ₀)(1 − α_λ)(x + i)²** (both agree at λ₀ = 1, so the two legs here are valid at the normalised weight). The 8-weight pilot did not
> compare the found m with the displayed form and used Magma's `WeierstrassModel`, not the Theorem D1 model. Superseded by `en_r18_k4_hom` (λ₀ indeterminate, [MC×2]; D1-model pilot).

Status tag: **[MC×2]** for the generic-weight isomorphism of generic fibres; **[MC]** (Magma, exact) for the 8-weight pilot.
Normalisation λ₀ = 1 (Lemma D2-scale; q_λ, c_λ and the surface are invariant under λ ↦ tλ), λ₁ = m₁, λ₂ = m₂ indeterminates; F = Q(i)(m₁, m₂, x); 𝒟 = ∏(1 ± m₁ ± m₂) (not a
square in F); F(√𝒟) = Q(λ)(i, √𝒟_λ)(x). Our fibration: Theorem D1 model Y² = X³ − 27IX − 27J (I, J the invariants of the binary quartic q(t; x) = (Q + 2P)(Q − 2P)); the cubic
X³ − 27IX − 27J has exactly one root ξ ∈ F (T₂) — both legs factor it (degrees [1, 2]); 2-torsion form a = 3ξ, b = 3ξ² − 27I. KS(α, β) with α_λ, β_λ = (S ± √𝒟/λ₁²)/2 the roots
of q_λ (S = (λ₁² + λ₂² − λ₀²)/λ₁²), c_λ = i(λ₁/λ₀)(1 − β_λ), u = c_λ(x − i)/(x + i).
- `en_r17_k4_pilot.m/.log` (Magma, A9): 8 rational weights (2,3,9), (5,2,4), (1,2,5), (3,1,7), (2,7,3), (4,9,7), (1,−3,7), (11,4,3) — closed-form candidate, both orderings,
  b/a² = B/A², a/A a square in L(x), a = m²A, b = m⁴B, KS → our by substitution; planted c ↦ 2c fails at every weight. 8/8. (A first run used (4,9,5), which is ON a wall
  (4 − 9 + 5 = 0) and crashed at the empty root list — replaced; the wall was the cause, not the test.)
- `en_r17_k4_symbolic.m/.log` (Magma, A9, 0.1 s): F(√𝒟) as the quotient ring F[z]/(z² − 𝒟); m found by the norm/half-trace method (N(a/A) ∈ F a square, u₀² = (p₀ ± √N)/2),
  then **b/a² = B/A², a = m²A, b = m⁴B, KS → our (m²X, m³Y) and our → KS (m⁻²X, m⁻³Y) by substitution, both orderings**; the closed form
  **m_λ = ±3i(λ₁/λ₀)²(1 − α_λ)(x + i)²** (on the Theorem D1 model) verified; identity (λ₀² + λ₁² − λ₂² − √𝒟)(λ₀² + λ₁² − λ₂² + √𝒟) = 4λ₀²λ₁². Planted c ↦ 2c fails.
- `en_r17_k4_symbolic_sage.sage/.log` (Sage, logos, ~1 min): independent implementation — F(√𝒟) built BY HAND as pairs p + q√𝒟 with inverse through the norm; cubic factored by
  Singular; the closed-form m is **verified** (not searched): invariant, a = m²A, b = m⁴B, both directions by coefficient comparison; planted c ↦ 2c and m ↦ 2m fail.
Consequence (Theorem K4, ledger/KUMMER_R17.md): J_λ ⊗ K'(x) ≅ KS(α_λ, β_λ) ⊗ K'(u), K' = Q(λ)(i, √𝒟_λ), for the generic weight; with KS §2.1 + `en_r17_ks21_cov` and Lemma D2-KN,
X̃_η̄ ≅ Km(E_{α_λ} × E_{β_λ}) over K̄_η; non-isogeny of the pair from ρ(X̃_η̄) = 18 (Theorem D2-ρ(iii)). Anchors: `EN-R17-K4P weight … VERDICT`, `EN-R17-K4S ordering … scale 1`,
`EN-R17-K4S VERDICT`, `EN-R17-K4SS ordering … scale c x1, m x1`, `EN-R17-K4SS VERDICT`. Provenance: exploration/r17_k4/ (same bytes).
