# en_r18_ks21_divisors — Kuwata–Shioda §2.1 change of variables at the generic point of each diagonal divisor [MC×2] (r18, 2026-08-27; input to Theorem M3(b))
Status tag: **[MC×2]** — Magma A9 `en_r18_ks21_divisors.m` (symbolic: (I) identity in k(x₁, x₂, t) and (II) the fibre ideal of (u, X, Y) at the generic point equals
⟨a₁ − x₁, a₂ − x₂, tt − t, t²f₁ − f₂⟩, degree 1, with λ₂ = σ(λ₁) generic on the divisor) + Sage logos `en_r18_ks21_divisors_sage.sage` ((I) symbolic; (II) at three rational
points on each divisor: saturated fibre of dimension 0 and length 1 recovering the point — the method of `en_r17_ks21_cov_sage`).
Six specialisations: walls λ₂ = λ₁; lines λ₂ = 1/λ₁ (w₁ = w₂), 1 − λ₁ (w₀ = w₂), λ₁/(λ₁ − 1) (w₀ = w₁); conic λ₂ = 1/(1 − λ₁) and (λ₁ − 1)/λ₁. NEGCTRL (middle sign of A
flipped) fails in every case. 6/6 in both legs. Consequence: KS(α, β)/k(u) is the generic fibre of the J₁ fibration of Km(E_α × E_β) also when (α, β) is the generic point
of a diagonal divisor (E_α ≅ E_β there), which is what Theorem M3(b) needs to transport Theorem K4(b) to those points (`en_r17_ks21_cov` gave it at the generic weight only).
Anchors: `EN-R18-KS21D  … : (I) …`, `EN-R18-KS21D VERDICT`, `EN-R18-KS21DS … : (I) …`, `EN-R18-KS21DS VERDICT`. Provenance: A9 `~/magma/{jobs,logs}` (md5 identical), logos `~/sage_jobs`.
