# en_r6_gr_transition — the chart occurrences of each blow-up centre are one point (Lemma D2-glue; GPT R5 items 17–21, 25; E-R6-5)
Round 6, 2026-08-26 (claude.ai, direct authorship; no Claude Code). Two independent legs: Magma V2.29-7 on A9 (`en_r6_gr_transition.m/.log`,
anchor `EN-R6-TR`) and a from-scratch Sage 10.8 implementation on logos (`en_r6_gr_transition.sage`, `en_r6_gr_transition_sage.log`, anchor
`EN-R6-TR-SAGE`). Every anchored line is a predicate line.

## What is computed
Input: the 30 exact centres of `en_r5_gr_resolution` (v8 log, identical in its Sage leg — `en_r5_gr_centres_compare.log`), embedded verbatim
in both scripts with the chart tree (label `C d1 d2 …`: child chart `j` of the parent, chart `j` = {z_j = T, z_l = v_l}, translation of the
parent centre to the origin, as in `blowup_charts` of v8). For each section ε = ±1 and each stage k = 1..4 the set L_k of charts that contain
the current singular point has 2^(k−1) elements (predicate `chart count == 2^(k-1)`). For every pair U, V ∈ L_k the ambient transition
τ_{U→V} := ψ_V^{-1} ∘ ψ_U is formed as a rational map in K(z1,z2,z3), K = Q(i): ψ_U is the composite of the blow-up substitutions of U back to
the root chart (X, Y, x) (the `back` maps of v8), ψ_V^{-1} the composite of the inverse substitutions T = z_j − c_j, v_l = (z_l − c_l)/(z_j − c_j)
along the label of V; the composite is reduced in the function field (both CAS keep fractions in lowest terms), then evaluated at the centre
c_U of U. Predicates per pair: τ regular at c_U (reduced denominators nonzero), τ(c_U) = c_V, and the same for τ_{V→U} at c_V.
Result: 70 pairs (1 + 6 + 28 per section), all four predicates true in both legs; stage-2 transition τ_{C1→C3} = (1/z3, z2/z3, z1·z3) printed.
Non-containment (G3): for each stage k ≥ 2, each U ∈ L_k and each sibling chart W of U not in L_k (the chart j = 2 in every case), τ_{U→W} is not
regular at c_U, i.e. the centre does not lie in W; 28 predicates (14 per section), all true in both legs. Charts untouched since an earlier stage do
not meet the later exceptional divisors and need no predicate (README of the lemma). Second Magma version: the identifier `notin` is a Magma keyword.

## What it proves (used in Lemma D2-glue, core/CORE_D2_contact_section.md draft 5)
For each section and each stage k, the 2^(k−1) chart-centres are one K-point c_k of the stage-(k−1) scheme 𝒳_{k−1} (the transitions are the
gluing isomorphisms of the ambient blow-up charts, i.e. of the atlas of Bl of A³ along the previous centre). Hence Z_k := the closure of c_k
in 𝒳_{k−1} is a single A-section (its coordinates are 𝔭-integral in every chart: v8 predicate (a)) and 𝒳_k := Bl_{Z_k}(𝒳_{k−1}) is the
global scheme whose atlas is {the three standard charts of Bl_{c_U}(U) : U ∈ L_k} ∪ {W : W ∉ L_k} (Stacks 31.33.3 / 31.34.2). Charts W ∉ L_k
do not contain c_k because c_k is a singular point of the fibre and W has no singular point (v8 predicate `#sing pts in U char0/char13: 0 0`).
Four rounds per section, one centre per round — the statement GPT R5 §3.3 asks for.

## Provenance and a bug found on the way
Magma script first version composed the forward substitutions in the wrong order (e ∘ sub instead of sub ∘ e): all 70 pairs came out
"not regular" — the hand computation of τ_{C1→C3} (E-R6-5) located the bug in ten minutes; fixed (`Evaluate(pp, e) : pp in sub`, innermost
first) and re-run; the Sage leg was written afterwards from the corrected specification and agrees. Magma log copied from A9 ~/magma/logs
(md5 checked). SetColumns(0) keeps the predicate lines unbroken (OPERATIONS_PLAYBOOK §3 rule).
