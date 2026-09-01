# en_r6_gr_excdiv — exceptional-divisor components of the four blow-up rounds (Lemma D2-crep(d); GPT R5 items 26–28, Q15)
Round 6, 2026-08-26 (claude.ai). `en_r6_gr_resolution_v9.m` = the r5 script `en_r5_gr_resolution_v8.m` with two added lines per chart (anchor `EN-R6-EXC`):
the factorisation of Wt|_{T=0} (the exceptional divisor V(T) of the strict-transform chart) over K = Q(i) and over F_13 — number of irreducible factors,
their total degrees and multiplicities — plus SetColumns(0). All v8 predicate lines are reproduced unchanged (checked line by line, timings aside).
Result, in every one of the 90 charts, both characteristics: rounds 1–3 give two distinct lines (degrees [1,1], multiplicity 1), round 4 one irreducible
conic (degree [2]) — the exceptional divisor of the blow-up of an A_n double point is the conic {tangent cone = 0} in P², a pair of lines for n ≥ 2
and an irreducible conic for n = 1. Global count per section: 2 + 2 + 2 + 1 = 7 exceptional components (the components of E_k seen in the different
charts are restrictions of the same global conic, Lemma D2-glue), and with the strict transform of the nodal cubic the fibre over x = ±i has 8
components (Kodaira I_8). Consistency evidence for Lemma D2-crep(d); the minimality argument (D2-crep(c)) does not use the count. Single leg [MC]
(Magma A9, 0.52 s); the Sage leg of en_r5_gr_resolution does not print the factorisation (a second leg would be en_r5_gr_resolution_sage + one line).
