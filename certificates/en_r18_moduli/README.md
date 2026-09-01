# en_r18_moduli — Theorems M1 / M2 / M3: the squared-weight plane as the moduli of Legendre pairs [MC×2] (r18, 2026-08-27; GPT R17 §5–§7, items 23–56)
Status tag: **[MC×2]** (Magma A9 `en_r18_moduli_v2.m` + Sage logos `en_r18_moduli_sage.sage`, independent implementations) for every displayed identity.
Setting: w_i = λ_i², q_λ(z) = w₁z² + (w₀ − w₁ − w₂)z + w₂ (= λ₁²z² − (λ₁² + λ₂² − λ₀²)z + λ₂², Prop. K3), α, β its roots, j(t) = 256(t² − t + 1)³/(t²(t − 1)²) the Legendre j.
- **M1**: coefficient map [w₀:w₁:w₂] ↦ [A:B:C] = [w₁ : w₀ − w₁ − w₂ : w₂] is projective-linear with inverse [A:B:C] ↦ [A + B + C : A : C]; with roots α, β:
  **[w₀:w₁:w₂] = [(1 − α)(1 − β) : 1 : αβ]** (M); q has roots α, β; (w₀ − w₁ − w₂)² − 4w₁w₂ = w₁²(α − β)² = 𝒟_λ under w_i = λ_i²; w₀ = 0 ⇔ 1 ∈ {α, β}, w₂ = 0 ⇔ 0 ∈ {α, β},
  w₁ = 0 ⇔ ∞ ∈ {α, β}. Hence {w₀w₁w₂ ≠ 0} ≅ Sym²(P¹ ∖ {0, 1, ∞}).
- **M2**: equivariance of (M): (w₀ w₂) ↔ t ↦ 1 − t, (w₁ w₂) ↔ t ↦ 1/t, (w₀ w₁) ↔ t ↦ t/(t − 1); the 3-cycles are determined by composition and were tested against both
  order-3 anharmonic maps: [w₀:w₁:w₂] ↦ [w₁:w₂:w₀] ↔ t ↦ (t − 1)/t, [w₀:w₁:w₂] ↦ [w₂:w₀:w₁] ↔ t ↦ 1/(1 − t) (each cyclic permutation matches exactly one; S₃ ≅ S₃).
  (The v1 Magma run guessed the 3-cycle pairing the other way round and printed false — `exploration/r18_en_r18_moduli/en_r18_moduli_v1.log`; v2 decides it by test.)
- **M3**: the six graphs β = σ(α), σ ∈ S₃, land exactly on: id → the discriminant conic (walls); 1 − t → w₀ = w₂; 1/t → w₁ = w₂; t/(t − 1) → w₀ = w₁; 1/(1 − t) and
  (t − 1)/t → the conic w₀w₁ + w₀w₂ + w₁w₂ = 0. Under (M): (j(α) − j(β))² = 2¹⁶·disc·∏(w_i − w_j)²·(w₀w₁ + w₀w₂ + w₁w₂)²/(w₀w₁w₂)⁴ and j(α)j(β) = 2¹⁶(Σw_i² − Σw_iw_j)³/(w₀w₁w₂)²
  (= Prop. K3(b)); degrees 2 + 3·2 + 2·2 = 12. j₁ + j₂ and j₁j₂ are rational functions of w (no √-component). On each diagonal divisor j₁ = j₂ = (j₁ + j₂)/2 is
  **non-constant**: line w₁ = w₂, parametrised (s, 1, 1): j = 256(s − 1)³/s (j(3,1,1) = 2¹⁷/9, j(1,1,1) = 0); lines w₀ = w₂, w₀ = w₁ likewise; the conic through the
  Q(i)-point (1, i, −(1 + i)/2) parametrised by lines: j of degree 6 in the parameter; the discriminant conic (α = β = t): j = j(t), j(1,2,3) = 21952/9.
- **Specialisation of the Theorem K4 identity**: with λ₀, λ₁, λ₂, x indeterminate, a = m²A, b = m⁴B holds and the irreducible factors of all denominators of
  ξ, a, b, α, u, A, B, m are exactly **λ₀, λ₁, x + i** — none divides (or is divisible by) the equation of any diagonal divisor, nor the wall product 𝒟_λ; so the identity
  specialises to the generic point of every diagonal divisor, walls included (input to Theorem M3(b)).
Anchors: `EN-R18-M M1 …`, `EN-R18-M M2 …`, `EN-R18-M M3 …`, `EN-R18-M K4 identity …` (Magma); `EN-R18-MS …` (Sage). Provenance: A9 `~/magma/{jobs,logs}` (md5 identical), logos
`~/sage_jobs`; exploration/r18_en_r18_moduli/ (v1 with its runtime error at the univariate `Evaluate`, kept as evidence).
