# en_r14_pair_torsion_sage — Sage second leg of en_r3_pair_torsion (A)(B) and of en_r2_pair_Z4 (r14, 2026-08-27; Sage 10.8 on logos, from scratch, no Magma data)
Purpose: GPT R13 Q46 priority A (items 50–51): D1(vi)'s exact torsion statement on the pair locus rested on Magma only. Model: the genus-one quartic z² = q(t; x) =
(Q_b + 2P)(Q_b − 2P) with origin O = (t = i, z = 2λ₁(1 + x²)) and the completion-of-the-square Weierstrass model of the Sage legs en_r4_shioda_exact / en_r11_sat_quartic
(function `model`), T = (i, −z_O); torsion over the number field Q(i) via Sage's `torsion_subgroup` (independent of Magma's TorsionSubgroup); group law over the function fields
Q(i)(x) and Q(i)(a)(x) by Sage's generic Weierstrass arithmetic.
Predicates (all true, anchor EN-R14-PTS; the numerical lines agree verbatim with en_r3_pair_torsion.log and en_r2_pair_Z4.log):
(A) (3,1,±1), x₀ ∈ {2, 5}: good fibre, T of order 4, E_{x₀}(Q(i))_tors = Z/4; x₀ = 3: Z/8 (torsion grows there, not used). Consequence as in en_r3_pair_torsion (A).
(B) wall (1,2,3), (2,1,3), (1,2,−3) over Q(i)(x): the a = 0 contact point t = 1/x is on the curve, k(S − T) = O for k = 1..4 gives [F,F,F,T] (exact order 4), 2T ≠ O, 4T ≠ O;
control (1,3,7): the a = 0 point is not on the curve. (C) pair locus (a,1,±1) over Q(i)(a)(x): 2T ≠ O, 4T = O (T of exact order 4 at the generic point of both components).
Negative control: a planted z_S + 1 fails the on-curve test.
Status: en_r3_pair_torsion (A)(B) and en_r2_pair_Z4 are [MC×2] from r14 (Magma A9 + Sage logos).
