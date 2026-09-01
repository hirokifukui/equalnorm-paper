# en_r9_crep_zero — Lemma D2-crep(a)/(a′): the residue form at the zero section (r9 self-adversarial re-read, E-R9-1; proof wording only)
Round 9, 2026-08-26 (claude.ai, direct authorship). Two legs, tag [MC×2] (anchor `EN-R9-CREPZERO`): Magma V2.29-7 on A9 (`en_r9_crep_zero.m`,
run via run_magma detach as `jobs/en_r9_crep_zero.m > logs/en_r9_crep_zero.log`, md5 of script and log on A9 = md5 here) and from-scratch Sage 10.8
on logos (`en_r9_crep_zero.sage`). The seven predicate lines (P1–P5, NEGCTRL, ALL) are identical in the two logs after true/True normalisation.
What it certifies (the surface-level step behind "regular and nonvanishing at O" in Lemma D2-crep(a) and (a′), core/CORE_D2_contact_section.md draft 8):
in the chart (x, s, t) = (x, X/Y, 1/Y) of the atlas of Lemma D2-GR′(b) that contains the zero section O = {s = t = 0}, with A₄, A₆ indeterminates
standing for A₄(x), A₆(x) (affine chart) or A₄^∞(w), A₆^∞(w) (chart at infinity; the algebra is the same),
- (P1) the Jacobian determinant ∂(X, Y)/∂(s, t) is −t⁻³; (P2) f·t³ = g := t − s³ − A₄st² − A₆t³, the polynomial chart equation of 𝒲 there;
- (P4) hence dX∧dY∧dx/f = −ds∧dt∧dx/g, so the Poincaré residue of the left-hand side along V(f) is, up to the unit −1, the residue form
  ds∧dx/(∂g/∂t) of V(g); (P3) ∂g/∂t = 1 − 2A₄st − 3A₆t², equal to 1 at O; (P5) O ∈ V(g) and V(g) is smooth at O.
- NEGCTRL: with the wrong chart (X, Y) = (s/t, 1/t²) the origin is not on the surface and f·t³ is not a polynomial — the check detects a wrong chart.
Consequence used in the text: ω = dX∧dx/(2Y) is a unit multiple of ds∧dx near O on the surface (not only fibrewise), so ω is a generator of ω_{𝒲_L}
along O; the fibrewise statement "dX/(2Y) is the invariant differential, regular and nonvanishing at O" is the restriction of this to each fibre.
Statements of Lemma D2-crep unchanged (fingerprint unchanged); only the proofs of (a) and (a′) gain one sentence each. Runtime < 1 s each.
