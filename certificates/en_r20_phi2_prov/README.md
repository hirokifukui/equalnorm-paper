# en_r20_phi2_prov — provenance of the input polynomial Phi_2 (GPT R19 items 27-34)
**Claim.** The hard-coded polynomial Phi_2 used by en_r19_phi2 (both legs) is the classical modular polynomial of level 2.
**Canonical form (Magma database print order):**
`x^3 - x^2*y^2 + 1488*x^2*y - 162000*x^2 + 1488*x*y^2 + 40773375*x*y + 8748000000*x + y^3 - 162000*y^2 + 8748000000*y - 157464000000000`
SHA-256 of the canonical string above: `947a97ad672b078748c960bc8634c73b621ec5349bab116ea93863a1b3088538`
**Gates (all as expected, both legs):**
- GATE1 (Magma): equality with Magma V2.29-7 `ClassicalModularPolynomial(2)` — an independent database table. TRUE.
- GATE2 (both): symmetry Phi_2(X,Y) = Phi_2(Y,X). TRUE.
- GATE3 (Magma) / GATE6 (Sage): the 2-isogenous j-pairs (1728, 287496) and (0, 54000) are DERIVED in-artifact from explicit
  rational 2-torsion kernels (Magma `IsogenyFromKernel` on y^2 = x^3 - x at x = 1 and y^2 = x^3 + 1 at x = -1; Sage
  `isogenies_prime_degree(2)` on the same models), not imported from memory; Phi_2 vanishes at both derived pairs exactly.
- GATE5 (Sage): q-expansion criterion — Phi_2(j(q), j(q^2)) vanishes identically to O(q^40) (Laurent series over QQ, prec 80).
  This is a q-expansion validation of item 33: a finite-order vanishing check to O(q^40), independent of any polynomial
  table as an input; it is not a reconstruction of the coefficients (renamed r21, GPT R20 items 27-30).
- GATE4 (Magma) / GATE7 (Sage): planted mutation controls — Phi_2 + 1 (symmetric) fails the database equality, the vanishing at
  the derived pairs, and the q-expansion criterion; Phi_2 + X^2 Y fails symmetry.
- GATE8 (Sage): kohel `ClassicalModularPolynomialDatabase` absent on logos (FileNotFoundError) — noted, not an error.
**Scope of the r19 tag (item 34).** The [MCx2] of en_r19_phi2 means: GIVEN this input polynomial, the denominator-cleared
pullback factorisation is correct (two independent factorisations agree). The input polynomial itself is carried by THIS
certificate: database equality (Magma, [MC]) + q-expansion validation (Sage, [MC-TEST]) + kernel-derived isogeny pairs
(both legs, [MC-TEST] as finite-panel evidence) + mutation controls ([MC]) + symmetry (both legs, [MCx2]); per-claim tags
in ledger/CLAIMS_R20.yaml (r21 taxonomy, GPT R20 items 20-22, 27-30).
**Citation (Phase -1, read verbatim 2026-08-28 from arXiv:1001.0402 = Math. Comp. 81 (2012), no. 278, 1201-1231):**
BLS section 1: "For a prime l, the classical modular polynomial Phi_l is the minimal polynomial of the function j(lz) over the
field C(j) ... The polynomial Phi_l parametrizes elliptic curves E together with an isogeny E -> E' of degree l. From classical
results, we know that Phi_l lies in the ring Z[X,Y] and satisfies Phi_l(X,Y) = Phi_l(Y,X), with degree l+1 in both variables."
BLS section 2: "the edge (j_1, j_2) is present if and only if Phi_l(j_1, j_2) = 0" (the l-isogeny graph).
**Legs.** `en_r20_phi2_prov.m` (Magma V2.29-7, A9, run_magma detached, .meta provenance; log scp verbatim) —
`en_r20_phi2_prov.sage` (Sage 10.8, logos; v1 AttributeError and v2 with a vacuous GATE6 are in exploration/r20_phi2_prov/).
