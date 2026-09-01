# en_r14_p13_checker — independent small checker for the residual Frobenius quartic at p = 13 (r14, 2026-08-27; pure Python 3.14 standard library on logos; second leg of the exact predicates of en_r4_p13_upper_cert)
Purpose: GPT R13 Q46 priority A (items 45–49). Inputs (provenance, not recomputed): N_13 = 392, N_169 = 31384, N_2197 = 4865096 [MC×2 en_r2_picard_pilot3 + en_r5_f13_second_leg]
and 18 known F₁₃-rational algebraic classes (en_r4_p13_upper_cert README). Everything below is exact integer/Fraction arithmetic (no Sage, no Magma, no floating point).
Predicates (13 true, 0 false, anchor EN-R14-P13C): power sums s_k = N_k − 1 − 13^{2k} − 18·13^k = (−12, −220, −1260); Newton ⇒ (e₁, e₂, e₃) = (−12, 182, −2028), integral;
functional-equation sign forced: e₃ = ε·13²·e₁ holds for ε = +1 only; q(T) = T⁴ + 12T³ + 182T² + 2028T + 28561; reciprocal; irreducible over Q (no rational root among ±13^k,
no integral quadratic factorisation — Gauss); Weil (exact): q(T) = T²P(T + 169/T), P(u) = u² + 12u − 156 has two real roots in (−26, 26) (disc 768 > 0, P(±26) > 0, vertex −6,
P(−6) = −192 < 0); q(13T)/13⁴ = T⁴ + (12/13)T³ + (14/13)T² + (12/13)T + 1 is not integral, so (q irreducible) no root of the form 13ζ; explicit comparison with 13⁴Φ_n(T/13) for
n ∈ {5, 8, 10, 12} (the degree-4 cyclotomics): no hit. Negative controls: N₃ + 1 planted ⇒ no consistent sign; 13⁴Φ₅(T/13) planted ⇒ scaled integral and Φ₅ hit; a reciprocal
non-Weil quartic (q₁ = 40) planted ⇒ Weil predicate false.
History: the first run of v1 compared q with p^{4−i}Φ_n-coefficients instead of p^{i} (wrong scaling); the planted-cyclotomic control returned "hits []" and exposed it; fixed
before this log (comment in the script header). The verdict "ρ(X_{F̄₁₃}) = 18 under Tate" is the same conditional statement as in en_r4_p13_upper_cert (Charles / Madapusi Pera).
Status: with this leg the residual-quartic predicates of en_r4_p13_upper_cert are [MC×2] (Sage exact + stdlib Python); the point counts were already [MC×2].

## v2 (r15, 2026-08-27; GPT R14 §8 / items 11–19). v1 script + log + MD5S are kept in exploration/r15_p13/ (en_r14_p13_checker_v1.py md5 1e6a457605978a724753cd7b117b2ede, log 5d6adc0fa2272175b782de8198b416a3).
Two implementation repairs, no change of any predicate value: (1) the quadratic-factor search `for a in range(-200, 201)` (an arbitrary bound inside an exact checker) is replaced by an exact
finite enumeration: b ∈ {±13^k : 0 ≤ k ≤ 4} (the 10 integer divisors of 13⁴), d = 13⁴/b; the identity ad + bc = 2028 with c = 12 − a is a(d − b) + 12b = 2028, so for d ≠ b the only
candidate is a = (2028 − 12b)/(d − b) (integral for no pair), and for d = b it forces 12b = 2028, i.e. b = 169, with a, c the integer roots of z² − 12z − 156 (discriminant 768, not a
square). The enumeration line prints the 10 pairs and the two branches. (2) The VERDICT line no longer says "under Tate": the upper bound used in the manuscript is the
Frobenius-eigenvalue (cycle-class) bound of van Luijk 2004 Cor. 6.3 (Theorem D2-ρ(ii), Tate removed in r5, E-R5-5); the v1 wording had re-imported the conditional phrasing of the
r4 certificate's README. Two planted reducible reciprocal quartics are added as negative controls, one per branch: (T² + 5T + 169)(T² + 7T + 169) (b = d branch) and
(T² − T − 13)(T² + 13T − 2197) (d ≠ b branch, found in both orderings). Predicates: 16 true, 0 false. The five R14 anchors (P13C_QUARTIC/SIGN/IRRED/NOZETA/NC_PHI5) are byte-identical
lines in the v2 log; the r15 anchors are the exact-enumeration line, the new VERDICT line and the two new controls (ledger/CLAIMS_R15.yaml).
