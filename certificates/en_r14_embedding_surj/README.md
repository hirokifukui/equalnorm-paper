# en_r14_embedding_surj — surjectivity of O(T) → O(q_T) for T = U(2) ⊕ U(2) (r14, 2026-08-27, [MC×2]: Sage 10.8 on logos + Magma V2.29-7 on A9, independent generator sets)
Purpose: the machine input of the embedding-uniqueness statement (GPT R13 §10.2, items 35–42; ledger/GR_PHASE_MINUS1.md §9(c)/(e)): with T = U(2)², T^∨ = ½T, A_T = T/2T = F₂⁴,
q_T(a,b,c,d) = ab + cd ∈ Z/2Z in a hyperbolic basis, and the reduction O(T) → O(q_T) is g ↦ g mod 2. Both legs enumerate O(q_T) by brute force inside GL₄(F₂) (20160 matrices):
|O(q_T)| = 72 (= |O⁺₄(2)|, non-abelian, trivial centre), and show that the mod-2 image of an explicit set of integral isometries of T has order 72 and equals O(q_T).
Sage leg (EN-R14-SURJ, 7 true, 0 false): model T = (M₂(Z), 4·det) in the basis (E₁₁, E₂₂, E₁₂, −E₂₁) (Gram = 2(U ⊕ U), checked v·Gram·v = 4 det X(v) on [−2,2]⁴), generators
X ↦ AX, X ↦ XB⁻¹ for A, B ∈ {S, T} (generators of SL₂(Z)) and X ↦ Xᵀ, each checked to preserve the Gram.
Magma leg (EN-R14-SURJM, 7 true, 0 false): T = Z⁴ with Gram 2(U ⊕ U) directly; generators = the permutation of the two planes, e₁ ↔ f₁, −1, and eight Eichler transvections
E(e, v) taken with the pairing of U ⊕ U = Gram/2 (O(U(2)²) = O(U ⊕ U); with the U(2)² pairing every ⟨x, e⟩ is even and the transvections are trivial mod 2 — the first draft
of the Magma leg had this defect and was corrected before running), each checked to preserve the Gram.
Negative controls (both legs): NC1 the minus-type form q⁻ = ab + c² + cd + d² (u(2) ⊕ v(2)): |O(q⁻)| = 120 (O⁻₄(2)) and only 12 image elements preserve it, so the image is
tied to the plus-type form; NC2 a proper generator subset has image of order 12 (Sage) / 8 (Magma) < 72.
What this proves: O(U(2) ⊕ U(2)) → O(q_{U(2)²}) is surjective. What it does not prove by itself: the uniqueness of the primitive embedding NS ↪ Λ_K3 — that needs, in addition,
(D1) (Dolgachev Lemma 1.4.5, read verbatim) and the uniqueness of T in its genus ((D4)); see ledger/GR_PHASE_MINUS1.md §9(e) and the r14 statement Theorem NS–T(c).
Log tails: "EN-R14-SURJ DONE" / "R14 EN-R14-SURJM DONE". Magma job/log md5 on A9 match the copies here (MD5S.txt).
