# en_r7_nonc — Lemma D2-glue hypothesis (H2) strengthened to every chart of 𝒳_{k−1} outside L_k (E-R7-3; GPT R6 §3.2, items 4–6)
Round 7, 2026-08-26 (claude.ai, direct authorship; no Claude Code). [MC×2] at statement level: Magma V2.29-7 on A9 (`*.m` / `*.log`, anchors `EN-R7-NC`,
`EN-R7-NC-WS`, `EN-R7-NC-W2`) and Sage 10.8 on logos (`*.sage` / `*_sage.log`, anchors `…-SAGE`), one pair of legs per chain:
- `gr`: A = Z[i]_𝔭, centres over K = Q(i) (Lemma D2-GR′; centres of en_r5_gr_resolution v8 = Sage leg);
- `ws_curve`: R₂ chain, centres over F = Q(i)(u) (en_r5_ws_curve_v3);
- `ws_weight2`: R₁ chain, centres over G = Q(i)(μ₁, μ₂) (en_r5_ws_weight2_v5; Sage leg = one polynomial ring over K, gcd reduction, as in r6 v2).
Provenance: each script is `en_r6_{gr,ws}_transition*.{m,sage}` (artifact/certificates/en_r6_gr_transition, en_r6_ws_transition) with the header comment replaced and
the pair-enumeration loop (everything after `grand := true; npairs := 0;` / `grand = True; npairs = 0`) rewritten; the centre tables and the functions
steps / fwd / inv / evalpt (and compose) are byte-for-byte those of the r6 scripts (transformation: header lines removed, tag string replaced, loop appended).

## Statement certified
For each section ε = ±1 and each stage k = 2, 3, 4: let L_k be the charts of the tree containing the current singular point (2^(k−1) of them, as in r6) and let
"charts of 𝒳_{k−1} in the tree outside L_k" be the children of every centre chart of a stage ≤ k−1 that were not themselves blown up at a stage ≤ k−1, minus L_k
(counts 1, 3, 7 = 2^(k−1) − 1; labels printed: C2 | C12, C2, C32 | C112, C12, C132, C2, C312, C32, C332). For every U ∈ L_k and every such W, the reduced ambient
transition τ_{U→W} := ψ_W^{−1} ∘ ψ_U is NOT regular at c_U (at least one component has a vanishing reduced denominator; the indices are printed). 140 pairs per
chain (2 + 12 + 56 per section): 28 sibling (the r6 predicates, reproduced) + 112 untouched (new). Predicate exactness: on the smooth ambient chart A³ (UFD) a
rational function is regular at a point iff its reduced denominator does not vanish there; τ regular at c_U ⟺ c_U ∈ W̃ (Lemma D2-glue, Remark, via the
separatedness of the ambient tower); hence the predicate is equivalent to c_k ∉ W.
Planted negative control: at every stage, U₀ = first chart of L_k, W₀ = second chart of L_k (W₀ contains c_k by (H1)): the predicate must be FALSE — lines
`NEGCTRL … expected false, ok: true` (6 per leg, 3 stages × 2 sections). The final line `ALL NON-CENTRE CHARTS EXCLUDED … pairs 140 sibling 28 untouched 112`
is the conjunction of all predicates, counts and controls.

## Two-leg comparison
`en_r7_nonc_compare.py` → `en_r7_nonc_compare.log`: per chain the sorted tuples (section, stage, U, W, kind, verdict, nonregular components) of both legs are
identical (140 = 140). The tuple md5 `ff681728…` is the same for the three chains: the verdicts and the indices of the non-regular components depend only on the
chart tree (which coordinate is T at each stage), not on the base field. v2 of the script: the first regex used `(\S+)` for the kind field and missed the 28
untouched-per-section lines because `untouched(stage j)` contains a space — caught by the `count == 140` check (recorded in the script header).

## Runs
Magma: A9, `~/magma/jobs/en_r7_nonc_*.m`, logs `~/magma/logs/`, each < 0.2 s; logs copied to this directory and md5-compared with A9 (identical). Sage: logos, each
< 1 min, launched detached. ASCII only. Timeline: first run without the negative control (140/140 in all six legs), then the control block was added and all six
legs re-run (the logs here are the second run).
