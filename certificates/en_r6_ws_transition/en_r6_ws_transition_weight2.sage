# en_r6_ws_transition_weight2.sage -- Sage leg of transition certificate over G = Q(i)(m1,m2) (the R_1 step of Theorem D2-rho(iii)); centres = the 30 G-centres of en_r5_ws_weight2_v5 (EN-R5-W2 CENTRE lines). Same predicates as en_r6_gr_transition.
# Same 30 centres (en_r5_gr_resolution, identical in both legs), same statement: for every stage k and every pair (U, V) of stage-k
# Centres embedded verbatim from the named r5 log; same predicates and same maps as en_r6_gr_transition.sage.
from sage.all import *
K = QuadraticField(-1, 'I'); I = K.gen()
# v2: ONE polynomial ring over the number field K in the base parameters and the chart variables; fractions are reduced by gcd over K
# (the first version nested Frac(Frac(K[m1,m2])[z]) and Sage did not reduce those fractions: 57 spurious 'not regular' verdicts, see README).
R = PolynomialRing(K, 'm1,m2,z1,z2,z3'); m1, m2, z1, z2, z3 = R.gens(); F = R.fraction_field()
print("EN-R6-W2TR-SAGE START transition certificate, Sage leg (K = Q(I), chart j: z_j = T, z_l = v_l)")
centP = {"C": (1, [-48, 0, I]), "C1": (2, [0, 0, -1/96*I]), "C3": (2, [96*I, 0, 0]), "C11": (3, [0, 0, -1/18432*I*m1^2 - 1/18432*I*m2^2 - 1/18432*I]), "C13": (3, [18432*I/(m1^2 + m2^2 + 1), 0, 0]), "C31": (3, [0, 0, 1/48/(m1^2 + m2^2 + 1)]), "C33": (3, [48*m1^2 + 48*m2^2 + 48, 0, 0]), "C111": (4, [0, 0, -1/1769472*I*m1^4 - 1/884736*I*m1^2*m2^2 - 1/1769472*I*m1^2 - 1/1769472*I*m2^4 - 1/1769472*I*m2^2 - 1/1769472*I]), "C113": (4, [1769472*I/(m1^4 + 2*m1^2*m2^2 + m1^2 + m2^4 + m2^2 + 1), 0, 0]), "C131": (4, [0, 0, (1/3538944*m1^6 + 1/1179648*m1^4*m2^2 + 1/1179648*m1^4 + 1/1179648*m1^2*m2^4 + 1/589824*m1^2*m2^2 + 1/1179648*m1^2 + 1/3538944*m2^6 + 1/1179648*m2^4 + 1/1179648*m2^2 + 1/3538944)/(m1^4 + 2*m1^2*m2^2 + m1^2 + m2^4 + m2^2 + 1)]), "C133": (4, [(3538944*m1^4 + 7077888*m1^2*m2^2 + 3538944*m1^2 + 3538944*m2^4 + 3538944*m2^2 + 3538944)/(m1^6 + 3*m1^4*m2^2 + 3*m1^4 + 3*m1^2*m2^4 + 6*m1^2*m2^2 + 3*m1^2 + m2^6 + 3*m2^4 + 3*m2^2 + 1), 0, 0]), "C311": (4, [0, 0, (1/2304*I*m1^2 + 1/2304*I*m2^2)/(m1^6 + 3*m1^4*m2^2 + 3*m1^4 + 3*m1^2*m2^4 + 6*m1^2*m2^2 + 3*m1^2 + m2^6 + 3*m2^4 + 3*m2^2 + 1)]), "C313": (4, [(-2304*I*m1^6 - 6912*I*m1^4*m2^2 - 6912*I*m1^4 - 6912*I*m1^2*m2^4 - 13824*I*m1^2*m2^2 - 6912*I*m1^2 - 2304*I*m2^6 - 6912*I*m2^4 - 6912*I*m2^2 - 2304*I)/(m1^2 + m2^2), 0, 0]), "C331": (4, [0, 0, 1/48*I/(m1^2 + m2^2)]), "C333": (4, [-48*I*m1^2 - 48*I*m2^2, 0, 0])}
centM = {"C": (1, [-48, 0, -I]), "C1": (2, [0, 0, 1/96*I]), "C3": (2, [-96*I, 0, 0]), "C11": (3, [0, 0, 1/18432*I*m1^2 + 1/18432*I*m2^2 + 1/18432*I]), "C13": (3, [-18432*I/(m1^2 + m2^2 + 1), 0, 0]), "C31": (3, [0, 0, 1/48/(m1^2 + m2^2 + 1)]), "C33": (3, [48*m1^2 + 48*m2^2 + 48, 0, 0]), "C111": (4, [0, 0, 1/1769472*I*m1^4 + 1/884736*I*m1^2*m2^2 + 1/1769472*I*m1^2 + 1/1769472*I*m2^4 + 1/1769472*I*m2^2 + 1/1769472*I]), "C113": (4, [-1769472*I/(m1^4 + 2*m1^2*m2^2 + m1^2 + m2^4 + m2^2 + 1), 0, 0]), "C131": (4, [0, 0, (1/3538944*m1^6 + 1/1179648*m1^4*m2^2 + 1/1179648*m1^4 + 1/1179648*m1^2*m2^4 + 1/589824*m1^2*m2^2 + 1/1179648*m1^2 + 1/3538944*m2^6 + 1/1179648*m2^4 + 1/1179648*m2^2 + 1/3538944)/(m1^4 + 2*m1^2*m2^2 + m1^2 + m2^4 + m2^2 + 1)]), "C133": (4, [(3538944*m1^4 + 7077888*m1^2*m2^2 + 3538944*m1^2 + 3538944*m2^4 + 3538944*m2^2 + 3538944)/(m1^6 + 3*m1^4*m2^2 + 3*m1^4 + 3*m1^2*m2^4 + 6*m1^2*m2^2 + 3*m1^2 + m2^6 + 3*m2^4 + 3*m2^2 + 1), 0, 0]), "C311": (4, [0, 0, (-1/2304*I*m1^2 - 1/2304*I*m2^2)/(m1^6 + 3*m1^4*m2^2 + 3*m1^4 + 3*m1^2*m2^4 + 6*m1^2*m2^2 + 3*m1^2 + m2^6 + 3*m2^4 + 3*m2^2 + 1)]), "C313": (4, [(2304*I*m1^6 + 6912*I*m1^4*m2^2 + 6912*I*m1^4 + 6912*I*m1^2*m2^4 + 13824*I*m1^2*m2^2 + 6912*I*m1^2 + 2304*I*m2^6 + 6912*I*m2^4 + 6912*I*m2^2 + 2304*I)/(m1^2 + m2^2), 0, 0]), "C331": (4, [0, 0, -1/48*I/(m1^2 + m2^2)]), "C333": (4, [48*I*m1^2 + 48*I*m2^2, 0, 0])}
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
    out = []
    for q in iV:
        q = F(q); n = q.numerator().subs({z1: fU[0], z2: fU[1], z3: fU[2]}); d = q.denominator().subs({z1: fU[0], z2: fU[1], z3: fU[2]})
        out.append(F(n)/F(d))
    return out
def evalpt(q, c):
    q = F(q); num = q.numerator(); den = q.denominator()
    g = gcd(num, den); num = R(num/g); den = R(den/g)
    sub = {z1: F(c[0]), z2: F(c[1]), z3: F(c[2])}
    dv = F(den.subs(sub))
    if dv == 0: return (False, None)
    return (True, F(num.subs(sub))/dv)
grand = True; npairs = 0
for sec, cent in ((1, centP), (-1, centM)):
    for k in range(1, 5):
        labs = sorted([l for l in cent if cent[l][0] == k])
        ok = (len(labs) == 2**(k-1))
        print("EN-R6-W2TR-SAGE section %d  stage %d  chart count == 2^(k-1): %s  labels %s" % (sec, k, ok, labs))
        grand = grand and ok
        for a in range(len(labs)):
            for b in range(a+1, len(labs)):
                U, V = labs[a], labs[b]; cU = cent[U][1]; cV = cent[V][1]
                tau = compose(inv(V, cent), fwd(U, cent)); ev = [evalpt(q, cU) for q in tau]
                reg = all(e[0] for e in ev); same = reg and all(ev[l][1] == F(cV[l]) for l in range(3))
                tau2 = compose(inv(U, cent), fwd(V, cent)); ev2 = [evalpt(q, cV) for q in tau2]
                reg2 = all(e[0] for e in ev2); same2 = reg2 and all(ev2[l][1] == F(cU[l]) for l in range(3))
                npairs += 1
                if k == 2: print("EN-R6-W2TR-SAGE section %d  stage 2 transition tau_{%s->%s} = %s" % (sec, U, V, [str(q) for q in tau]))
                print("EN-R6-W2TR-SAGE section %d  stage %d  pair %s %s  tau regular at c_U: %s  tau(c_U) == c_V: %s  tau^-1 regular at c_V: %s  tau^-1(c_V) == c_U: %s" % (sec, k, U, V, reg, same, reg2, same2))
                grand = grand and same and same2
        if k >= 2:
            for U in labs:
                parent = U[:-1]
                for jj in (1, 2, 3):
                    W = parent + str(jj)
                    if W in labs: continue
                    cU = cent[U][1]
                    tauW = compose(inv(W, cent), fwd(U, cent)); evW = [evalpt(q, cU) for q in tauW]
                    notin = not all(e[0] for e in evW)
                    print("EN-R6-W2TR-SAGE section %d  stage %d  non-containment %s -> %s  tau not regular at c_U (centre not in the untouched sibling chart): %s" % (sec, k, U, W, notin))
                    grand = grand and notin
print("EN-R6-W2TR-SAGE ALL PAIRS IDENTIFIED (both sections, both directions): %s  pairs %d" % (grand, npairs))
print("R6 EN-R6-W2TR-SAGE DONE")
