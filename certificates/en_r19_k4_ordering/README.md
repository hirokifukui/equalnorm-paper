# en_r19_k4_ordering — root-ordering control for Theorem K4 (E-R19-3; GPT R18 items 53–54) [MC×2]
Statement (both legs, identical): in S = (Q[λ₀,λ₁,λ₂][i])[z]/(z² − 𝒟) with s = λ₁²+λ₂²−λ₀² and 𝒟 = ∏(λ₀±λ₁±λ₂):
- FIDELITY: disc q_λ = s² − 4λ₁²λ₂² equals the wall product 𝒟.
- P1: 2λ₁²(1 − α₊) = (λ₀²+λ₁²−λ₂²) − z for α₊ = (s+z)/(2λ₁²) — the −√𝒟 display of m_λ holds for the PLUS root
  (the common factor ±3i/(2λ₀)·(x+i)² of the two displays is removed; the display equivalence reduces to this linear identity in S).
- N1 (planted negative control): the same display FAILS for the minus root α₋ = (s−z)/(2λ₁²).
- N2: the minus root matches the CONJUGATE (+z) display — the root swap is the conjugation z ↦ −z (the Remark of E-R19-3).
- N3 (Sage only): the two displays differ by −2z, so they coincide only where 𝒟 ↦ 0 (the walls).
Legs: `en_r19_k4_ordering.sage` (Sage 10.8, logos, run from this directory) → `en_r19_k4_ordering_sage.log`;
`en_r19_k4_ordering.m` (Magma V2.29-7, A9, transferred to ~/magma/jobs/en_r19_k4ord.m — 685 B verified before launch — nohup detached) →
A9 ~/magma/logs/en_r19_k4ord.log, md5 87d72d3e0f9f730430570155b3071191, scp-copied verbatim to `en_r19_k4_ordering_magma.log` (md5 identical).
This is a control certificate for the r19 statement repair; the load-bearing K4 identity remains `en_r18_k4_hom` [MC×2].
