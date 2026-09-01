# en_r21_phi2_absirr — Magma second leg: homogenisation and absolute irreducibility of the H2 components (GPT R20 P2 items 19-26)
**Claim.** In the chart w1 = 1 the numerator of Phi_2(j_1, j_2) has total degree 18; its degree-18 homogenisation F to P^2_w
satisfies the dehomogenisation round trip, is coprime to w0*w1*w2 (no coordinate line divides it), and factors over Q into six
factors of multiplicity one whose primitive normal forms are exactly the S3-orbits of the conic C0 = w0^2 - 16 w1 w2 and the
quartic Q0 of Theorem M4(a); each of the six components is absolutely irreducible (`IsAbsolutelyIrreducible`, Magma V2.29-7).
This is the second leg for the absolute-irreducibility claim of Theorem M4(a), previously carried by the Sage QQbar leg alone
(en_r19_phi2_orbits); with it, absolute irreducibility of the quartics is [MCx2] across en_r19_phi2 (Sage) + this certificate.
**Gates (all as expected).**
- GATE0: Phi_2 symmetry; vanishing at the kernel-derived pairs (1728, 287496), (0, 54000). Construction of the symmetric
  functions verbatim from en_r19_phi2.m (e1 = 1 + w2 - w0, e2 = w2; quo-ring z^2 - e1 z + e2; SP rewrite check).
- GATE2: chart numerator degree 18.
- GATE3 (item 24): F homogeneous of degree 18; dehomogenisation at W1 = 1 recovers the chart numerator exactly.
- GATE4 (item 25): none of W0, W1, W2 divides F; GCD(F, W0 W1 W2) = 1.
- GATE5/6: homogeneous factorisation = 6 factors, all multiplicity 1, matching the expected six components in primitive
  normal form (integral, content 1, positive leading coefficient in Magma print order).
- BODY (item 19): IsAbsolutelyIrreducible TRUE for all six components as projective plane curves.
- NEGCTRL (planted): u0^2 + u1^2 and u0^4 + u1^2 u2^2 — both Q-irreducible (verified TRUE) and both absolutely reducible
  (split over Q(i)); IsAbsolutelyIrreducible returns FALSE on both. The test can fail on Q-irreducible inputs.
**Canonical primitive normal forms — full SHA-256 (r22, GPT R21 P2 items 17-20; the r21 README carried 16-hex
prefixes only, which are display labels, not SHA-256s — E-R22-1 item 23; full values below, encoding fixed and
recompute script bundled as `pnf_hashes.py`, recorded output `pnf_hashes.txt`):**
- Encoding: sha256 over the UTF-8 bytes of the polynomial substring of the in-log line `CANONICAL <NAME> : <poly>`
  (everything after the first ` : `, trailing whitespace stripped, no newline; Magma print order, PNF: integral,
  content 1, positive leading coefficient — so C1, C2 print as 16 w0 w2 - w1^2, 16 w0 w1 - w2^2, the same curves).
- C0 `3c445f2111343b19f6a1f15d0d1cef031eae8cead0df4724f032725e029d9985`
- C1 `93393355699f9b51f4809b8aa40c68c9b746f485d8a548d710edc271a5b2d9fe`
- C2 `b690cd69536faf279021897d86fa5299eb84bd94427f06349ff8c22873a106a0`
- Q0 `8afa68f6f4c7cb2c7a93dfb71b47b443fb85e80b0243a0ecd3a2423a55c965ae`
- Q1 `1759ce0f68395b90733eb17d56c704552530c7155f356e7eef377d1880b4cf1e`
- Q2 `3be3b8cb92c667e5728e83dc4f20c90aff774289c3ef8ae96cede4406f5f8837`
- Reverify: `python3 pnf_hashes.py --check` (stdlib only). The r21 prefixes match these values (honest truncations).
**Provenance.** Magma V2.29-7 on A9 (run_magma detached, PID 3935914, launched 2026-08-28T20:45:51, .meta preserved);
log scp verbatim (39 lines); completion sentinel `R21 EN_R21_PHI2_ABSIRR DONE`.
