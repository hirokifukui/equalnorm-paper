# en_r17_f2511_isog — non-isogeny of the Legendre pair (E_α, E_β) at (2,5,11) and (1,3,7) by reduction [MC×2] (r17, 2026-08-27; E-R17-8, GPT R16 §4.4 / Q60)
Status tag: **[MC×2]** (Sage on logos, Magma on A9; independent reduction and point-counting). Input: the closed-form pair of Theorem K2, α, β = (71 ± 12√14)/25 over L = Q(√14)
(resp. (19 ± √165)/6 over Q(√165)), Legendre curves y² = x(x − 1)(x − t); bad primes {2, 5, 11} (resp. {2, 3, 7}).
Predicate: at a prime 𝔭 of L above a rational prime p that splits in L (so k(𝔭) = F_p) with good reduction of both curves, the F̄_p-isogeny class of the reduction is recorded as
"ss" (a_p ≡ 0 mod p) or as the squarefree part of a_p² − 4p (the field Q(π) = End⁰ of an ordinary curve). A single split prime with different classes proves that E_α and E_β are
not isogenous over Q̄ (Lemma K2-isog in ledger/KUMMER_R17.md). Witnesses below 200: (2,5,11): 14 primes, e.g. p = 61 (a = 10, −6; Q(i) vs Q(√−13)), p = 31 (ordinary vs supersingular);
(1,3,7): 13 primes, e.g. p = 13 (a = −6, 2; Q(i) vs Q(√−3)). Inert primes are excluded by design (E_β mod 𝔭 is the Frobenius conjugate of E_α mod 𝔭 there, hence isogenous over F̄_p).
Controls at each fibre: E_α vs E_{1/α} (isomorphic, Legendre symmetry) — no separating prime; E_α vs E_α/⟨(0,0)⟩ (2-isogenous) — no separating prime.
Consequence (E-R17-8): Theorem K2(c) holds at (2,5,11) as well; by K2(b), ρ(X̃_{(2,5,11)} ⊗ Q̄) = ρ(Km(E_α × E_β)) = 16 + 2 = 18 — UNDERFLOW (ll) closed without a p-adic bound.
Anchors: `EN-R17-F2511 (<λ>) VERDICT`, `EN-R17-F2511 (<λ>) CONTROLS`, `EN-R17-F2511M  (<λ>)  VERDICT`, `EN-R17-F2511M  (<λ>)  CONTROLS`. Provenance: exploration/r17_f2511_isog/ (same bytes).
