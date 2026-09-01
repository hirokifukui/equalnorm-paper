# en_r8_crep_inf — Lemma D2-crep(a′): the residue 2-form in the chart at infinity (GPT R7 §3, E-R8-1; load-bearing for K_{𝒳_L} = 0)
Round 8, 2026-08-26 (claude.ai, direct authorship). Two legs, tag [MC×2] (anchor `EN-R8-CREPINF`): Magma V2.29-7 on A9 (`en_r8_crep_inf.m`,
run as `./magma jobs/en_r8_crep_inf.m > logs/en_r8_crep_inf.log`, script md5 on A9 = md5 here) and from-scratch Sage 10.8 on logos
(`en_r8_crep_inf.sage`). Every predicate line is identical in the two logs after True/true normalisation; the NEGCTRL value is −1/w in both
(Sage prints it unreduced as (−2)/(2·w)).
What it certifies (the inputs of the new part (a′) of Lemma D2-crep, core/CORE_D2_contact_section.md draft 7):
- (P1)(P2) the formal transformation of the residue form under the chart change of the atlas of Lemma D2-GR′(b) (w = 1/x, X_∞ = w⁴X, Y_∞ = w⁶Y):
  the coefficient of dX_∞∧dw in dX∧dx is −w⁻⁶ (the cross term carries dw∧dw = 0), and dX∧dx/(2Y) = −dX_∞∧dw/(2Y_∞). Field-independent.
- (P3) deg_x I = 8, deg_x J = 12 for generic weights (leading coefficients 16(λ₁⁴ − λ₁²λ₂² + λ₂⁴) and 64(λ₁² − 2λ₂²)(λ₁² + λ₂²)(2λ₁² − λ₂²)) and at (1,3,7);
  hence A₄^∞ = w⁸A₄(1/w), A₆^∞ = w¹²A₆(1/w) are polynomials. (The lemma is stated with the hypothesis deg Disc = 24 / smooth fibre at x = ∞;
  the leading coefficient of J vanishes on λ₁² = 2λ₂² and 2λ₁² = λ₂², where deg A₆^∞ < 12 — the hypothesis covers this; not used at (1,3,7).)
- (P4) w¹²(Y² − X³ − A₄X − A₆) = Y_∞² − X_∞³ − A₄^∞X_∞ − A₆^∞ for generic weights: the two charts of 𝒲 are glued by the weighted substitution.
- (P5) at (1,3,7): deg A₄^∞ = 8, deg A₆^∞ = 12, Disc_∞(0) = 10837575820482969600 ≠ 0 over Q and ≡ 3 mod 13 (= en_r5_gr_stage01.log
  "Disc at infinity (w=0) mod 13: 3"): the fibre at w = 0 is smooth in both characteristics.
- NEGCTRL: with the wrong weights (2,3) the ratio is −1/w, not a constant — the check detects a wrong chart gluing.
Not certified here (cited from en_r5_gr_stage01): the singular locus of the (w, X, Y) chart is {X + 48 = Y = w² + 1 = 0}, away from w = 0.
The conjunction line `EN-R8-CREPINF ALL: true` in both logs. Runtime < 1 s each. Magma v1 (Derivative called with a variable instead of an index)
failed at P1/P2 and is not part of the certificate; v2 = this script.
