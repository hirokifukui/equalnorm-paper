# en_r5_gr_resolution — explicit relative resolution of the Weierstrass model of J_(1,3,7) over Z[i]_P, P | 13 (Lemma D2-GR′; GPT R4 P1 items 11–25)
Round 5, 2026-08-25. Two independent legs: Magma V2.29-7 on A9 (`en_r5_gr_resolution_v8.m/.log`, plus the stage-0 chart census
`en_r5_gr_stage01.m/.log`) and a from-scratch Sage 10.8 implementation on logos (`en_r5_gr_resolution_sage.sage/.log`). Anchors: `EN-R5-GR`
(Magma) and `EN-R5-GR-SAGE` (Sage); every anchored line is a predicate line.

## What is computed
Model. 𝒲: Y² = X³ + A₄(x)X + A₆(x), A₄ = −27I, A₆ = −27J, (I, J) the invariants of the quartic Δ_(1,3,7)(x,t) in t (deg I = 8, deg J = 12),
over A = Z[i]_P with P = (13, i+8) (residue field F₁₃, i ↦ 5). Stage-0 predicates (stage01 log, Z-model with x²+1 as one curve):
Disc = 2⁴3⁹(4I³−J²); (4I³−J²) = 110592·λ₁⁴λ₂⁴·(x²+1)⁸·r(x) with r of degree 8, squarefree over Q and mod 13, coprime to x²+1 mod 13;
deg Disc = 24 with 13-unit leading coefficient (fibre at x = ∞ smooth in both characteristics); the singular locus of 𝒲 in every chart
(affine x-chart, its zero-section chart Y = 1, the w = 1/x chart, its Y = 1 chart) is empty in both fibres except the two sections
Σ_± = {x = ±i, X = −48, Y = 0} (x = 5, 8 mod P), which are the A₇ points of the two split I₈ fibres.
Resolution (v8 log, Sage log). The two sections are resolved separately on the opens U_± = {x ± i ≠ 0} (U₊ ∪ U₋ = the affine chart; the
other charts do not meet Σ). In U_ε the only singular points are on the chain of Σ_ε: at each stage exactly one K-rational singular
point per chart (K = Q(i)), blown up as the origin after translation; the three standard charts of the point blow-up are hypersurfaces
in A³, strict transform = W_chart / T^m (m = 2 at every stage). Every chart is followed until smooth; charts containing the same point
are all blown up (redundant coverage — 15 blow-ups and 31 leaf charts per section; the atlas of 𝒳 is the union of the 62 leaf charts
together with the untouched charts of stage 0).
Predicates printed per chart (90 charts, both legs): (a) Wt = strict transform has P-integral coefficients (denominators prime to 13);
(b) red(Wt) ≠ 0; (c) **red(Wt) = the F₁₃ strict transform of the reduced chart, with the same m** (the special fibre of the flat model
V(Wt) over A is the blow-up of the special fibre — van Luijk 2004 §7 condition pS ∩ Iⁿ = pIⁿ, GPT R4 item 19); (d) singular points on the
exceptional divisor over K and over F₁₃ (0-dimensional, all rational; the reductions of the K-points are the F₁₃-points); (e) after four
blow-ups on each section no chart has a singular point in U_ε in either fibre. Both legs: 30 identical blow-up centres (coordinates
compared line by line), 90/90 commutation predicates true, ALL SMOOTH true.
Informative, not load-bearing: stage01 line "W in Sigma_1 over Q: false" is a coercion artefact of ChangeRing on an ideal over Z (the
same log proves cubic(c) = cubic'(c) = 0 on Σ, and both fibrewise singular-locus computations locate Σ exactly).

## What it proves (used in Lemma D2-GR′, core/CORE_D2_contact_section.md draft 3)
Let 𝒳 be the scheme obtained from 𝒲 by the 30 point blow-ups (each centre is an A-point of a chart, i.e. a section over A, since its
coordinates are P-integral). 𝒳 is integral (blow-ups of an integral scheme), projective over 𝒲 hence over P¹_A and over A, flat over A
(integral, dominant over a DVR), and BOTH fibres are smooth surfaces (every chart of the atlas smooth in both fibres by the Jacobian
criterion) ⇒ 𝒳 → Spec A is smooth of relative dimension 2 (flat + geometrically regular fibres, EGA IV 6.8.1). The generic fibre is the
minimal resolution of 𝒲_K (four successive point blow-ups of an A₇ point give the chain of seven (−2)-curves), i.e. the K3 surface
X̃_(1,3,7) over Q(i) (Lemma D2-KN); the special fibre is, by (c), the same sequence of blow-ups applied to 𝒲_{F₁₃}, i.e. the minimal
resolution of the minimal Weierstrass surface over F₁₃ = the Kodaira–Néron model whose F₁₃ⁿ-points are N₁, N₂, N₃ of
en_r2_picard_pilot3. Hence van Luijk 2004 Prop. 6.2 / Cor. 6.3 apply (ledger/GR_PHASE_MINUS1.md).

## Provenance
Scripts written by claude.ai (r5); exploration history v1–v7 (Z-saturation, elimination, branching variants; v1 stalled at stage 3 with 12
variables, v4 stalled on Q singular loci in 6 variables) in exploration/r5_gr/ (en_r5_gr_resolution_v{1..8}.m, logs v1_killed_stage3, v2–v8,
copied from A9 ~/magma/{jobs,logs} on 2026-08-25 23:35; the A9 job file of v1 is named en_r5_gr_resolution.m; md5 checked against A9). Magma log copied from A9 ~/magma/logs (job
en_r5_gr_resolution_v8, en_r5_gr_stage01); Sage log from logos exploration/r5_gr/. MD5S.txt lists every file.
