# en_r6_ws_transition — the chart occurrences of each blow-up centre are one point, along the weight-space DVR chain (Lemma D2-glue for R₁ and R₂; GPT R5 items 41–46; E-R6-5)
Round 6, 2026-08-26 (claude.ai, direct authorship; no Claude Code). The same computation as `en_r6_gr_transition`, with the centres of the two
weight-space chains of Theorem D2-ρ(iii): over F = Q(i)(u) (the R₂ step, curve C = {μ₂ = 7}, u = μ₁ − 3; the 30 generic centres printed by
`en_r5_ws_curve_v3.log`, lines `blowing up generic [...]`) and over G = Q(i)(μ₁, μ₂) (the R₁ step; the 30 G-centres printed by
`en_r5_ws_weight2_v5.log`, lines `EN-R5-W2 CENTRE ... pt= [...]`). Two independent legs each: Magma V2.29-7 on A9 (`*_curve.m/.log`, anchor
`EN-R6-WSTR`; `*_weight2.m/.log`, anchor `EN-R6-W2TR`) and from-scratch Sage 10.8 on logos (`*_curve.sage`, `*_curve_sage.log`, anchor
`EN-R6-WSTR-SAGE`; `*_weight2.sage`, `*_weight2_sage.log`, anchor `EN-R6-W2TR-SAGE`). Every anchored line is a predicate line.

## What is computed and what it proves
Per chain, per section ε = ±1, per stage k: chart count 2^(k−1) (8 predicates), 70 pair predicates (τ_{U→V} reduced in the function field
K(base)(z1,z2,z3), regular at c_U, τ(c_U) = c_V, and back) and 28 non-containment predicates (the sibling chart j = 2 does not contain the
centre). All true in both legs of both chains (0 false lines). Hence, exactly as in en_r6_gr_transition, the stage-k centre is one point c_k of
the generic fibre of 𝒳_{k−1} over R₁ (resp. R₂), Z_k := its closure is one section (coordinates regular along C resp. at (3,7): premises of
Lemma D2-ord, en_r5_ws_specialisation), and 𝒳_k := Bl_{Z_k}(𝒳_{k−1}) is the global scheme whose atlas is the chart family of the r5
certificates. This replaces the sentence "the glued blow-up" of draft 4 (iii)(a) by a proof (Lemma D2-glue).

## Provenance and a bug found on the way (Sage leg)
The first Sage version built the chart function field as Frac(Frac(K[m1,m2])[z1,z2,z3]) (nested fraction fields); Sage does not reduce fractions
over a fraction-field base, and 57 of the 70 pair predicates came out "not regular" (cousin charts C11–C31 etc.), the Magma leg having all 70 true
— a disagreement between the legs, resolved by reading the failing lines (the asymmetry τ regular / τ⁻¹ not regular for C13–C33 pointed at the
evaluation, not the geometry). Version 2 uses ONE polynomial ring over the number field K in the base parameters and the chart variables, reduces
by gcd over K, substitutes the chart variables only, and runs in under a minute (the unreduced version ran minutes and killed the MCP bridge —
recorded in HANDOFF as a discipline failure: a synchronous job over two minutes). Magma logs copied from A9 ~/magma/logs (md5 in MD5S.txt).
