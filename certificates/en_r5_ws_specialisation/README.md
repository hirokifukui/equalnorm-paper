# en_r5_ws_specialisation — explicit flat models of the resolved Weierstrass surface along a DVR chain in weight space (Theorem D2-ρ(iii), 便5; design B)
Round 5, 2026-08-26 (claude.ai, direct authorship; no Claude Code). Ledger: `ledger/GR_PHASE_MINUS1.md` §3.1–3.4. Anchors: `EN-R5-WS` (curve, Magma),
`EN-R5-WS-SAGE` (curve, Sage checker), `EN-R5-W2` (weight space, Magma), `EN-R5-W2-SAGE` (weight space, Sage checker); every anchored line is a predicate line.

## Setting
Normalised weight space {λ₀ = 1} with coordinates μ = (μ₁, μ₂) (Lemma D2-scale: I, J are homogeneous of degree 4, 6 in λ, so J_{cλ} ≅ J_λ;
`en_r5_ws_scaling.sage/.log` [MC]). G = Q(i)(μ₁, μ₂) = κ(η_{U′}); the curve C = {μ₂ = 7}, F = Q(i)(u) = κ(η_C), u = μ₁ − 3; the point (3, 7) = (1,3,7).
DVR chain: R₁ = O_{U′,η_C} (uniformiser μ₂ − 7, residue field F) and R₂ = O_{C,(3,7)} (uniformiser u, residue field K = Q(i)).
Model 𝒲: Y² = X³ + A₄(x)X + A₆(x), A₄ = −27I, A₆ = −27J, the same 30 point blow-ups as en_r5_gr_resolution (two opens U_± = {x ± i ≠ 0}, four stages,
redundant coverage, 62 leaf charts), now with centres over F (curve) and over G (weight space).

## Files and what each proves
- `en_r5_ws_curve_v3.m/.log` (Magma V2.29-7, A9, job `en_r5_ws_curve_v3`, 125.6 s): the R₂ step computed directly on both fibres.
  Census over F and over K (Disc identity, residual of degree 8 squarefree with Res(·, x²+1) = 256, fibre at x = ∞ smooth, node X-coordinate −48,
  singular locus of 𝒲 = the two sections in every chart). Per chart (90): (a) m = 2 over F and over K; (b) coefficient denominators of Wt_F nonzero
  at u = 0; (c) spec_{u→0}(Wt_F) = Wt_K = the (1,3,7) strict transform (the K side is the char-0 side of v8: 30/30 centres identical to
  `en_r5_gr_resolution` mg.txt); spec(Wt_F) ≠ 0; (d) singular locus on E over F and over K (0-dimensional, all rational, specialisations match 28/28),
  and after four blow-ups no chart has a singular point in U_± in either fibre (both fibres of 𝒳_{R₂} smooth). Irreducible denominator factors along C:
  u+3∓7i (= μ₁²+μ₂² on C), u²+6u+59 (= μ₁²+μ₂²+1), u⁴+12u³+153u²+702u+3423 (= (μ₁²+μ₂²)²+(μ₁²+μ₂²)+1); values at u = 0: 3∓7i, 59, 3423.
- `en_r5_ws_curve_sage.sage/.log` (Sage 10.8, logos, run on the v3 log): second leg. K side recomputed from scratch (Gröbner over K, as in
  en_r5_gr_resolution_sage); F side as a CHECKER of the Magma certificate (Sage has no Gröbner over Q(i)(u)): the 30 F-centres are verified to be singular
  points by evaluation, the blow-ups and exact divisions are recomputed, (a)(b)(c) and spec ≠ 0 rechecked at all 90 charts, the same four denominator
  factors found. Not rechecked: completeness of the F-singular locus (Magma (d) over F) — not load-bearing under design B.
- `en_r5_ws_weight2_v5.m/.log` (Magma, A9, job `en_r5_ws_weight2_v5`, 239.6 s): the R₁ step by design B + the order lemma (§3.4). Census over G
  (leading coefficient of Disc = μ₂⁴μ₁⁴(μ₁−μ₂)²(μ₁+μ₂)², nonzero on C). At each of the 30 blow-ups the `ORDER-LEMMA premises` line: the G-centre
  (found by Gröbner over G at stages 1–3, printed as a `CENTRE` line) is a singular point of the current G-chart by evaluation, its coordinates are
  regular along C, s(G-centre) = the F-centre of curve v3, and the F side has m = 2 in the three charts. Stages 1–3 additionally carry the direct
  predicates (m G/F = 2 2, denominators nonzero on C, spec(Wt_G) = Wt_F, singular points on E over G with specialisations matching, 42 charts).
  The 48 leaf charts of stage 4 are not blown up over G: `LEAF (order lemma)` lines record that the F side is smooth there (F sing on E dim −1, 0 points).
  Irreducible denominator factor met at stages 1–3 over G: μ₁²+μ₂²+1. Informational token: `leaf triple (...): false` on the 14 non-leaf blow-ups.
- `en_r5_ws_weight2_sage.sage/.log` (Sage, logos, run on the v5 and v3 logs, < 1 min): second leg for the order-lemma premises — the 30 G-centres are
  singular points of the G-charts rebuilt by substitution (evaluation over Frac(Q(i)[μ₁,μ₂])), regular along C, specialise to the curve-v3 F-centres,
  and the T-adic order of the 42 stage-1–3 blow-ups is 2. No Gröbner used.

## What it proves (used in Lemma D2-GR″ and Theorem D2-ρ(iii), D2 draft 4 — text to be written)
R₂ step [MC×2 on the load-bearing predicates; (d) over F single-leg]: 𝒳_{R₂} := the 30-fold blow-up of 𝒲_{R₂} along the R₂-sections is integral,
projective over R₂ (Stacks 31.33.13, 29.44.5, 29.42.4), flat (u ∤ Wt in every chart), with special fibre = the (1,3,7) resolution (commutation) and
generic fibre = the resolution over F; both fibres smooth (computed). R₁ step [MC×2]: with the order lemma every chart predicate of 𝒳_{R₁} follows from
the premises verified at the 30 blow-ups; 𝒳_{R₁} is integral, projective, flat over R₁ with special fibre = the F-resolution (smooth, curve v3), hence
smooth over R₁ (Stacks 01V5/01V9 + properness, Lemma B of §3.3) and its generic fibre over G is smooth. Chain: ρ(X̃_η̄) ≤ ρ(X̃_{η_C}‾) ≤ ρ(X̃_{(1,3,7)}‾) ≤ 18
by [MP10] Prop. 3.6(c) twice, [MP10] Prop. 3.1 for the base changes, Lemma D2-KN for the identification of the fibres with the Kodaira–Néron models
(relative minimality by the (−1)-curve argument of Lemma D2-GR′(e), text).

## Provenance
Scripts written by claude.ai on logos (2026-08-26 00:20–01:50 JST); Magma logs copied from A9 `~/magma/logs` (md5 checked against A9; job `.meta` files
on A9 carry launch time and source md5). Exploration history in `exploration/r5_ws/`: pilot v1 (`en_r5_ws_pilot_curve`, first run, predicate lines split by
Magma's polynomial print), curve v2 (variable-name artefact), weight2 v1/v2/v4 (killed at stage 4: fraction-field resp. integral blow-up substitution over
Q(i)(μ₁,μ₂) > 3 min per chart), v3 (coercion crash), cost smoke (MAXSTAGE 2), API smokes. MD5S.txt lists every file of this directory.
