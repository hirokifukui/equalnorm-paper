# en_r7_nonc_gr.sage -- E-R7-3 (GPT R6 sec 3.2, items 4-6): Lemma D2-glue hypothesis (H2) strengthened to EVERY chart of X_(k-1) in the blow-up tree outside L_k
# (siblings AND charts untouched since an earlier stage), A = Z[i]_p, K = Q(i). Derived from en_r6_gr_transition.sage (r6): the centre tables, fwd/inv/evalpt are
# copied verbatim from that certificate; only the pair enumeration is new. Predicate: tau_(U->W) := inv(W) o fwd(U), reduced, is NOT regular at c_U
# (some component has vanishing reduced denominator) -- exact on the smooth ambient chart (UFD), and equivalent to c_k not in W (Lemma D2-glue, Remark). Expected 140 pairs per chain (2 + 12 + 56 per section): 28 sibling (= r6) + 112 untouched.
from sage.all import *
K = QuadraticField(-1, 'I'); I = K.gen()
R = PolynomialRing(K, 'z1,z2,z3'); z1, z2, z3 = R.gens(); F = R.fraction_field()
print("EN-R7-NC-SAGE START transition certificate, Sage leg (K = Q(I), chart j: z_j = T, z_l = v_l)")
centP = {"C": (1, [-48, 0, I]), "C1": (2, [0, 0, -1/96*I]), "C3": (2, [96*I, 0, 0]), "C11": (3, [0, 0, -59/18432*I]), "C13": (3, [18432/59*I, 0, 0]), "C31": (3, [0, 0, 1/2832]), "C33": (3, [2832, 0, 0]), "C111": (4, [0, 0, -1141/589824*I]), "C113": (4, [589824/1141*I, 0, 0]), "C131": (4, [0, 0, 205379/12113805312]), "C133": (4, [12113805312/205379, 0, 0]), "C311": (4, [0, 0, 29/236596608*I]), "C313": (4, [-236596608/29*I, 0, 0]), "C331": (4, [0, 0, 1/2784*I]), "C333": (4, [-2784*I, 0, 0])}
centM = {"C": (1, [-48, 0, -I]), "C1": (2, [0, 0, 1/96*I]), "C3": (2, [-96*I, 0, 0]), "C11": (3, [0, 0, 59/18432*I]), "C13": (3, [-18432/59*I, 0, 0]), "C31": (3, [0, 0, 1/2832]), "C33": (3, [2832, 0, 0]), "C111": (4, [0, 0, 1141/589824*I]), "C113": (4, [-589824/1141*I, 0, 0]), "C131": (4, [0, 0, 205379/12113805312]), "C133": (4, [12113805312/205379, 0, 0]), "C311": (4, [0, 0, -29/236596608*I]), "C313": (4, [236596608/29*I, 0, 0]), "C331": (4, [0, 0, -1/2784*I]), "C333": (4, [2784*I, 0, 0])}
def steps(lab, cent):
    return [(int(lab[d+1]), cent[lab[:d+1]][1]) for d in range(len(lab)-1)]
def sub_map(j, c):
    s = [None]*3; g = [F(z1), F(z2), F(z3)]
    s[j-1] = g[j-1] + c[j-1]
    for l in range(3):
        if l != j-1: s[l] = g[j-1]*g[l] + c[l]
    return s
def fwd(lab, cent):
    e = [F(z1), F(z2), F(z3)]
    for (j, c) in reversed(steps(lab, cent)):
        s = sub_map(j, c)
        e = [p.subs({z1: e[0], z2: e[1], z3: e[2]}) for p in s]
    return e
def inv(lab, cent):
    e = [F(z1), F(z2), F(z3)]
    for (j, c) in steps(lab, cent):
        n = [None]*3; n[j-1] = e[j-1] - c[j-1]
        for l in range(3):
            if l != j-1: n[l] = (e[l] - c[l])/(e[j-1] - c[j-1])
        e = n
    return e
def compose(iV, fU):
    return [q.subs({z1: fU[0], z2: fU[1], z3: fU[2]}) for q in iV]
def evalpt(q, c):
    q = F(q); num = q.numerator(); den = q.denominator()
    dv = den(c[0], c[1], c[2])
    if dv == 0: return (False, None)
    return (True, num(c[0], c[1], c[2])/dv)
grand = True; npairs = 0; nsib = 0; nunt = 0
for sec, cent in ((1, centP), (-1, centM)):
    for k in range(2, 5):
        labs = sorted([l for l in cent if cent[l][0] == k])
        blown = set(l for l in cent if cent[l][0] <= k-1)
        charts = set(l + str(jj) for l in cent if cent[l][0] <= k-1 for jj in (1, 2, 3)) - blown
        others = sorted([W for W in charts if W not in labs])
        okc = (len(others) == 2**(k-1) - 1) and (len(labs) == 2**(k-1))
        print("EN-R7-NC-SAGE section %d  stage %d  charts of X_(k-1) in the tree outside L_k: %d  == 2^(k-1)-1: %s  labels %s  L_k %s" % (sec, k, len(others), okc, others, labs))
        grand = grand and okc
        if len(labs) >= 2:
            U0, W0 = labs[0], labs[1]; cU0 = cent[U0][1]
            ev0 = [evalpt(q, cU0) for q in compose(inv(W0, cent), fwd(U0, cent))]
            nc0 = len([l for l in range(3) if not ev0[l][0]]) > 0
            print("EN-R7-NC-SAGE section %d  stage %d  NEGCTRL %s -> %s  (centre chart, must be false): %s  expected false, ok: %s" % (sec, k, U0, W0, nc0, nc0 == False))
            grand = grand and (nc0 == False)
        for U in labs:
            cU = cent[U][1]; fU = fwd(U, cent)
            for W in others:
                kind = "sibling" if W[:-1] == U[:-1] else "untouched(stage %d)" % (len(W)-1)
                tauW = compose(inv(W, cent), fU); evW = [evalpt(q, cU) for q in tauW]
                nonreg = [l+1 for l in range(3) if not evW[l][0]]
                notin = len(nonreg) > 0
                npairs += 1
                if kind == "sibling": nsib += 1
                else: nunt += 1
                print("EN-R7-NC-SAGE section %d  stage %d  non-containment %s -> %s  %s  tau not regular at c_U (centre not in the chart): %s  nonregular components %s" % (sec, k, U, W, kind, notin, nonreg))
                grand = grand and notin
print("EN-R7-NC-SAGE ALL NON-CENTRE CHARTS EXCLUDED (H2 strengthened: for every stage k = 2..4 and every chart of X_(k-1) in the tree outside L_k, tau_(U->W) is not regular at c_U; both sections): %s  pairs %d  sibling %d  untouched %d  pairs == 140: %s" % (grand, npairs, nsib, nunt, npairs == 140))
print("R7 EN-R7-NC-SAGE DONE")
