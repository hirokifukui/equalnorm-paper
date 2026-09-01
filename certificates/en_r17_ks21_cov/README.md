# en_r17_ks21_cov — Kuwata–Shioda §2.1: the J₁ Weierstrass model is the generic fibre of u on Km(C₁ × C₂), degree 1 [MC×2] (r17, 2026-08-27; E-R17-5, Q52)
Status tag: **[MC×2]**. Source read verbatim on the artifact (`fetch_pdf/kuwata_shioda_arXiv_math0609473v3.pdf`, md5 bce14a53…, ledger/GR_PHASE_MINUS1.md §10 (KS2) + p.8):
k(Km) = k(x₁, x₂, t), t = y₂/y₁, u = tx₁/x₂, X = 4t²x₁³/x₂, Y = 4t²x₁³(t²x₁(x₁² − λ₁) + x₂(x₂² − λ₂))/x₂³.
- (I) Identity: Y² = X³ + A(u)X² + B(u)X holds in k(x₁, x₂, t) (t² = f₂(x₂)/f₁(x₁), only even powers of t and u enter), symbolic in λ₁, λ₂ — Sage and Magma; planted control
  (middle sign of A flipped) fails in both.
- (II) Degree 1: **Magma, at the generic point** — over C = Q(λ₁, λ₂, x₁, x₂) with t algebraic, the fibre of (u, X, Y) through (x₁, x₂, t), saturated by the denominators, is the
  ideal ⟨a₁ − x₁, a₂ − x₂, tt − t, t²f₁ − f₂⟩ exactly (one point); Sage — three random (λ, point) specialisations, each fibre of dimension 0 and length 1 recovering the point.
  Hence k(u, X, Y) = k(Km): the change of variables is birational, KS(λ₁, λ₂)/k(u) is the generic fibre of u : Km(C₁ × C₂) → P¹ (no isogeny of degree > 1, no twist), and
  Km(C₁ × C₂), a K3 surface with this elliptic fibration and the section A₀₀, is its Kodaira–Néron model (Lemma D2-KN / Lemma 0.1). This is the content of the former
  hypothesis (H-KS) of ledger/KUMMER_R16.md; it is now a cited statement (KS §2.1) plus this certificate.
Anchors: `EN-R17-KS21 (I)`, `EN-R17-KS21 (II) VERDICT`, `EN-R17-KS21 OVERALL`, `EN-R17-KS21M (I)`, `EN-R17-KS21M (II) VERDICT`. Provenance: exploration/r17_ks21_cov/ (same bytes).
