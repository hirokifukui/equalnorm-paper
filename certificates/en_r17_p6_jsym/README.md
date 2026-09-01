# en_r17_p6_jsym — symmetric functions of the candidate pair (j₁, j₂) = (j(α_λ), j(β_λ)) and the diagonal locus [MC×2] (r17, 2026-08-27; GPT R16 items 69–74)
Status tag: **[MC×2]** (Sage symbolic on logos, Magma symbolic on A9, from the same definition q_λ; independent reductions: Gröbner reduction to (s, p) in Sage, quotient-field arithmetic in Magma).
With α_λ, β_λ the roots of q_λ(z) = λ₁²z² − (λ₁² + λ₂² − λ₀²)z + λ₂² and j(t) = 256(t² − t + 1)³/(t²(t − 1)²):
- j₁j₂ = 2¹⁶ (λ₀⁴ + λ₁⁴ + λ₂⁴ − λ₀²λ₁² − λ₀²λ₂² − λ₁²λ₂²)³ / (λ₀λ₁λ₂)⁴;
- j₁ + j₂ = 2⁸ N(λ)/(λ₀λ₁λ₂)⁴, N the degree-12 form printed in the logs;
- (j₁ − j₂)² = 2¹⁶ · 𝒟_λ · ∏_{i<j}(λ_i² − λ_j²)² · (λ₀²λ₁² + λ₀²λ₂² + λ₁²λ₂²)² / (λ₀λ₁λ₂)⁸, 𝒟_λ = ∏(λ₀ ± λ₁ ± λ₂) the wall product;
- both symmetric functions are invariant under the full S₃ × (Z/2)³ action on (λ₀, λ₁, λ₂) (permutations and signs), although q_λ itself is not (λ₁ ↔ λ₂ reverses q_λ, α ↦ 1/α);
- specialisations: (1,1,1): j₁ = j₂ = 0; wall (1,2,3): j₁ = j₂ = 21952/9; pair (3,1,1): j₁ = j₂ = 2¹⁷/9; (1,3,7): j₁ + j₂ = 8689025024/21609, j₁j₂ = 511805482860544/194481.
- planted control: the hidden quartic factor replaced by λ₀²λ₁² + λ₀²λ₂² − λ₁²λ₂² breaks the factorisation (both legs).
Reading (Prop. K3(b), no claim beyond the candidate pair): the diagonal j₁ = j₂ pulls back to the walls (simple), the three loci λ_i = ±λ_j (double) and the quartic
λ₀²λ₁² + λ₀²λ₂² + λ₁²λ₂² = 0 (double; no real points). disc q_λ = 𝒟_λ. Anchors: `EN-R17-P6JS …`, `EN-R17-P6JSM …`. Provenance: exploration/r17_p6_jsym/ (same bytes).
