# en_r4_shioda_exact — EXACT Shioda heights of the universal section T and the contact section S_a (GPT R3 items 43–53, 86–87; r4, 2026-08-25)
Two independent legs, exact rational output, no GRH flag, no floating point anywhere.

Leg 1 — Magma V2.29-7 on A9 (`en_r4_shioda_exact.m`, log `en_r4_shioda_exact.log`, anchor EN-R4-SHIODA): elliptic curve over the rational function
field K(x) built with `EllipticCurve(HyperellipticCurve(q), O)`; `LocalInformation`, `KodairaSymbols`, `Height`, `HeightPairingMatrix`, `HeightPairing`,
`IsLinearlyIndependent`, `Order` of Magma's function-field elliptic-curve machinery (Shioda heights; rationals of type FldRatElt).
Leg 2 — Sage 10.8 on logos (`en_r4_shioda_sage.sage`, log `en_r4_shioda_sage.log`, anchor EN-R4-SHSG): written from scratch, uses no Magma data.
quartic → Weierstrass by t = i + 1/s and completion of the square (explicit map, `to_E`); integral model over K[x], minimised at every finite place and at
x = ∞; χ = deg(Δ_min)/12; ĥ(P) = 2χ + 2P·O − Σ_v contr_v(P) with P·O = deg(den X_P)/2 (+ pole order at ∞) and contr_v = m(n−m)/n at an I_n fibre when P
reduces to the node, m = min(v(2Y + a₁X + a₃), n/2) (Silverman, Computing heights on elliptic curves, Math. Comp. 51 (1988), Thm 5.2). Pairing from
ĥ(S+T). Built-in controls: parallelogram law ĥ(S+T) + ĥ(S−T) = 2ĥ(S) + 2ĥ(T) (True in all four runs), involution test ι(S) = T − S fixing the sign of
T (True in all four runs), I₈ places = {x − i, x + i} (True), χ = 2 (asserted), no section through an I₁ node (asserted).

Results (both legs identical):
| weight | ĥ(T) | ĥ(S) | ⟨T,S⟩ | det | ĥ(S−T) | ⟨T,S−T⟩ | ĥ(S+T) | note |
|---|---|---|---|---|---|---|---|---|
| (1,3,7), a² = −11/15 | 1 | 2 | 1 | 1 | 1 | 0 | 5 | T, S_a independent, non-torsion |
| (2,5,11), a² = −9/14 | 1 | 2 | 1 | 1 | 1 | 0 | 5 | same |
| pair (3,1,1), a² = −5 | 0 | 1 | 0 | 0 | 1 | 0 | 1 | T torsion (order 4), S_a non-torsion |
| wall (1,2,3), a = 0 (S₀: t = 1/x) | 1 | 1 | 1 | 0 | 0 | 0 | 4 | S₀ − T torsion (order 4) |
Shioda data (Sage leg): T meets component C₂ (or C₆) of both I₈ fibres (correction 3/2 each), T·O = 0; S_a meets C₄ at x = −i (correction 2) and C₀ at
x = i, S_a·O = 0; (S_a+T)·O = 2; on the pair locus the two I₂ fibres (x = 0, ∞) each add 1/2 for T and S_a; on the wall the I₂ at x = ±1 add 1/2 for S₀.

Predicate anchors: `EN-R4-SHIODA  generic137  det Gram(T,S)= 1`, `EN-R4-SHIODA  generic137  IsLinearlyIndependent([T,S]): true`,
`EN-R4-SHSG generic137  hat-h(T)= 1  hat-h(S)= 2  <T,S>= 1  det Gram(T,S)= 1  <T,S-T>= 0  hat-h(S-T)= 1` (and generic2511, pair311, wall123 lines).
Generic point of W′ (Magma block `genericW`, constant field Q(i)(a,s) via the rational parametrisation u = (a²s²−2a²s−1)/(a²s²+1), v = (1−2s−a²s²)/(a²s²+1),
(1,3,7)/7 ↔ s = 3): launched in the same run, no output after 32 min, killed (worker limit) — NOT certified; the generic statement uses Lemma D2-spec.
Development record: two bugs of the Sage leg were caught by its own controls before the final log (P·O counted only bad places — parallelogram law
failed; sign of the limit point T — involution test failed). The final scripts are the ones whose md5 are listed.
