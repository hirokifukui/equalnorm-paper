# en_r4_p13_upper_cert — Frobenius polynomial of X_(1,3,7)/F_13 on H², all predicates exact (GPT R3 items 57, 63–68; r4, Sage 10.8)
Inputs (provenance, item 56 — not recomputed): N_13 = 392, N_169 = 31384, N_2197 = 4865096 from en_r2_picard_pilot3 (anchors quoted in the script header),
and the 18 F_13-rational algebraic classes (zero section, fibre, 14 components of the two split I₈ at x = ±i = 5, 8; T; S_a with a ≡ ±1 mod 13).
Method (A) known-18: the remaining degree-4 factor from the power sums s_k = N_k − 1 − 13^{2k} − 18·13^k; the functional-equation sign ε is forced by N₃
(exactly one sign consistent). Method (B) forced-root (r3): 17 classes + one root e·13 — reproduces the same quartic for e = +1 and is inconsistent for
e = −1 (item 64). q(T) = T⁴ + 12T³ + 182T² + 2028T + 28561: reciprocal, integral, irreducible over Q, `is_weil_polynomial()` True (exact), not equal to
13⁴Φ_n(T/13) for n ∈ {5, 8, 10, 12} (the only way an irreducible quartic can have a root 13ζ), so no eigenvalue of the form 13ζ outside the 18 known.
Conclusion: under the Tate conjecture for K3 surfaces over finite fields (Charles, Invent. Math. 194 (2013); Madapusi Pera, Invent. Math. 201 (2015);
p = 13) ρ(X_F̄13) = 18, hence ρ(X_(1,3,7),Q̄) ≤ 18 given good reduction at 13 (en_r4_p13_good_reduction + Lemma D2-GR). Anchor EN-R4-P13.
Remark: e = +1 also follows without N₃ from S_a being F_13-rational (a² = −11/15 ≡ 1 mod 13); N₃ is then an over-determined check — [H] until the
reduction of S_a is written out in the text.
Status (r14, 2026-08-27): the residual-quartic predicates (Newton reconstruction, sign, reciprocity, irreducibility, Weil, no root 13ζ) are [MC×2] — independent stdlib-Python leg en_r14_p13_checker.
