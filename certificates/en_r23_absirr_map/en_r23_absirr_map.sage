# en_r23_absirr_map -- r23 (2026-08-29). Component-level correspondence between the
# two legs of the absolute-irreducibility claim (GPT R22 items 7-8, ERRATA_R23 E-R23-4).
#
# Purpose: the Magma leg names the six components of H2bar as C0,C1,C2,Q0,Q1,Q2 and the
# Sage leg names them by their position 0..5 in a printed list. Splitting the two
# universally quantified claims into one claim per component requires knowing WHICH Sage
# line certifies WHICH Magma component. The naming is NOT index-aligned, so the pairing
# is computed here rather than assumed.
#
# Inputs are verbatim: the six "HOMOG deg" lines of
#   artifact/certificates/en_r19_phi2/en_r19_phi2_orbits.log      (Sage leg, indices 0..5)
# and the definitions of C0,C1,C2,Q0,Q1,Q2 at lines 60-64 of
#   artifact/certificates/en_r21_phi2_absirr/en_r21_phi2_absirr.m (Magma leg).
# Comparison is by primitive normal form (integral, content 1, positive leading
# coefficient), the same normalisation the Magma leg uses in GATE6.

R.<W0,W1,W2> = PolynomialRing(QQ, 3)

# --- Sage leg, verbatim from the log, in printed order (index 0..5) ---
sage_leg = [
 -W0^2 + 16*W1*W2,
 -16*W0*W1 + W2^2,
 -W1^2 + 16*W0*W2,
 -16*W0^4 + 48*W0^3*W1 - 48*W0^2*W1^2 + 16*W0*W1^3 + 48*W0^3*W2 + 208*W0^2*W1*W2 - 48*W0^2*W2^2 + W1^2*W2^2 + 16*W0*W2^3,
 -W0^2*W1^2 - 16*W0^3*W2 - 16*W1^3*W2 + 48*W0^2*W2^2 - 208*W0*W1*W2^2 + 48*W1^2*W2^2 - 48*W0*W2^3 - 48*W1*W2^3 + 16*W2^4,
 16*W0^3*W1 - 48*W0^2*W1^2 + 48*W0*W1^3 - 16*W1^4 + 208*W0*W1^2*W2 + 48*W1^3*W2 + W0^2*W2^2 - 48*W1^2*W2^2 + 16*W1*W2^3,
]

# --- Magma leg, verbatim from the script ---
C0 = W0^2 - 16*W1*W2
C1 = W1^2 - 16*W0*W2
C2 = W2^2 - 16*W0*W1
Q0 = 16*W0^4 - 48*W0^3*(W1+W2) + 48*W0^2*(W1^2+W2^2) - 208*W0^2*W1*W2 - 16*W0*(W1^3+W2^3) - W1^2*W2^2
Q1 = Q0.subs({W0:W1, W1:W0, W2:W2})
Q2 = Q0.subs({W0:W2, W1:W1, W2:W0})
magma_leg = [("C0",C0), ("C1",C1), ("C2",C2), ("Q0",Q0), ("Q1",Q1), ("Q2",Q2)]

def pnf(f):
    l = lcm([c.denominator() for c in f.coefficients()])
    g = f*l
    cs = [ZZ(c) for c in g.coefficients()]
    g = g / gcd(cs)
    lead = g.coefficients()[0]
    if lead < 0: g = -g
    return R(g)

sage_pnf = [pnf(f) for f in sage_leg]
print("EN-R23-MAP START")
print("EN-R23-MAP sage leg PNFs pairwise distinct: %s" % (len(set(sage_pnf)) == 6))
allmapped = 0
for nm, f in magma_leg:
    p = pnf(f)
    hits = [i for i in range(6) if sage_pnf[i] == p]
    ok = (len(hits) == 1)
    idx = hits[0] if ok else -1
    print("EN-R23-MAP %s = sage index %s : %s" % (nm, idx, ok))
    if ok: allmapped += 1
print("EN-R23-MAP all six components matched to a unique sage index: %s" % (allmapped == 6))
# negative control: the naive index-aligned pairing Qk <-> index 3+k must FAIL
naive = all(pnf(magma_leg[3+k][1]) == sage_pnf[3+k] for k in range(3))
print("EN-R23-MAP NEGCTRL naive index-aligned quartic pairing Qk = index 3+k (expect false): %s" % naive)
# negative control: a perturbed component must match nothing
bad = pnf(Q0 + W0^4)
print("EN-R23-MAP NEGCTRL perturbed Q0 matches some sage index (expect false): %s"
      % any(sage_pnf[i] == bad for i in range(6)))
print("R23 ABSIRR MAP DONE")
