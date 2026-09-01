# en_r5_f13_second_leg — GPT R4 items 26–38: second legs over F₁₃ for Theorem D2-ρ(ii)
Round 5, 2026-08-26 (claude.ai, direct authorship). Anchors: `EN-R5-F13` (Magma heights over F₁₃(x)), `EN-R5-F13-SG` (Sage from-scratch Shioda heights
over F₁₃(x)), `EN-R5-F13-CNT` (Sage from-scratch point counts N_13, N_169, N_2197). Every anchored line is a predicate line.

## Files and what each proves
- `en_r5_f13_heights.m/.log` (Magma V2.29-7, A9, job `en_r5_f13_heights`, 0.13 s): the `run()` procedure of en_r4_shioda_exact.m applied verbatim with
  constant field F₁₃ (i = 5), λ = (1,3,7), a² = −11/15 ≡ 1 (a = 1 and a = 12). Kodaira symbols 2I₈ (x = 5, 8 = ±i) + 8I₁ (four places of degree 2),
  all split; ĥ(T) = 1, ĥ(S_a) = 2, ⟨T, S_a⟩ = 1, det Gram = 1, ĥ(S_a − T) = 1, ⟨T, S_a − T⟩ = 0, T and S_a linearly independent, no torsion, for both a.
- `en_r5_f13_shioda_sage.sage/.log` (Sage 10.8, logos): the from-scratch Shioda implementation of en_r4_shioda_sage.sage with K = F₁₃ (no Magma data):
  same values for both a, parallelogram law and involution test true, I₈ places exactly {x ∓ i}, χ = 2. With the Magma leg: [MC×2].
- `en_r5_f13_counts_sage.sage/.log` (Sage, logos, 3 s): N_q = Σ_{x ∈ P¹(F_q)} #(fibre of the Kodaira–Néron model)(F_q) from scratch (Weierstrass model
  over F₁₃[x]; good fibres by Sage's cardinality(); multiplicative fibres nq / q+2 / 2q+2 by the split test −c₆ ∈ F_q^{×2}; fibre at x = ∞ via the
  w = 1/x chart with weights 4, 6): N_13 = 392, N_169 = 31384, N_2197 = 4865096, equal to the Magma counts of en_r2_picard_pilot3. With the Magma leg: [MC×2].
  The first version of this script (`exploration/r5_f13/en_r5_f13_counts_sage_v1_bug.*`) padded w⁸A₄(1/w) at the wrong end when deg A₄ < 8 (over F₁₃
  deg A₄ = 6 since 432(λ₁⁴ − λ₁²λ₂² + λ₂⁴) = 432·13·157 at (1,3,7)) and returned 385 / 31363 / 4865236 — the disagreement with the Magma leg located the
  bug in the fibre at infinity (9 instead of 16 at q = 13). The same `Reverse(Coefficients) cat zeros` construction occurs in en_r5_gr_stage01.m and in the
  census of en_r5_ws_curve_v3.m / en_r5_ws_weight2_v5.m; there deg A₄ = 8 and deg A₆ = 12 (over Q, Q(i)(u), Q(i)(μ)) so no padding happens and the
  fibre at infinity is correct (the stage01 value Disc(w = 0) ≡ 3 mod 13 is reproduced here from the corrected chart).

## What it proves (Theorem D2-ρ(ii)(b)–(c), D2 draft 4)
(b) The 18 classes O, F, the 14 fibre components of the two split I₈ fibres, T and S_a are independent in NS(𝒳_{F₁₃}): trivial lattice of rank 16 plus
T, S_a with nonsingular height pairing over F₁₃(x) (Shioda–Tate over F₁₃(x)), directly over F₁₃ and not only by reduction from characteristic 0.
(c) The point counts entering the Frobenius characteristic polynomial are confirmed by an independent implementation.
