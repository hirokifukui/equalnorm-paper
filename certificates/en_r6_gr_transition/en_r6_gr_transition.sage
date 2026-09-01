# en_r6_gr_transition.sage -- Sage leg (from scratch) of the transition certificate, GPT R5 items 17-21, 25 (E-R6-5).
# Same 30 centres (en_r5_gr_resolution, identical in both legs), same statement: for every stage k and every pair (U, V) of stage-k
# charts containing the current singular point, the reduced ambient transition tau_{U->V} is regular at c_U and tau(c_U) = c_V (and back).
from sage.all import *
K = QuadraticField(-1, 'I'); I = K.gen()
R = PolynomialRing(K, 'z1,z2,z3'); z1, z2, z3 = R.gens(); F = R.fraction_field()
print("EN-R6-TR-SAGE START transition certificate, Sage leg (K = Q(I), chart j: z_j = T, z_l = v_l)")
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
grand = True; npairs = 0
for sec, cent in ((1, centP), (-1, centM)):
    for k in range(1, 5):
        labs = sorted([l for l in cent if cent[l][0] == k])
        ok = (len(labs) == 2**(k-1))
        print("EN-R6-TR-SAGE section %d  stage %d  chart count == 2^(k-1): %s  labels %s" % (sec, k, ok, labs))
        grand = grand and ok
        for a in range(len(labs)):
            for b in range(a+1, len(labs)):
                U, V = labs[a], labs[b]; cU = cent[U][1]; cV = cent[V][1]
                tau = compose(inv(V, cent), fwd(U, cent)); ev = [evalpt(q, cU) for q in tau]
                reg = all(e[0] for e in ev); same = reg and all(ev[l][1] == cV[l] for l in range(3))
                tau2 = compose(inv(U, cent), fwd(V, cent)); ev2 = [evalpt(q, cV) for q in tau2]
                reg2 = all(e[0] for e in ev2); same2 = reg2 and all(ev2[l][1] == cU[l] for l in range(3))
                npairs += 1
                if k == 2: print("EN-R6-TR-SAGE section %d  stage 2 transition tau_{%s->%s} = %s" % (sec, U, V, [str(q) for q in tau]))
                print("EN-R6-TR-SAGE section %d  stage %d  pair %s %s  tau regular at c_U: %s  tau(c_U) == c_V: %s  tau^-1 regular at c_V: %s  tau^-1(c_V) == c_U: %s" % (sec, k, U, V, reg, same, reg2, same2))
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
                    print("EN-R6-TR-SAGE section %d  stage %d  non-containment %s -> %s  tau not regular at c_U (centre not in the untouched sibling chart): %s" % (sec, k, U, W, notin))
                    grand = grand and notin
print("EN-R6-TR-SAGE ALL PAIRS IDENTIFIED (both sections, both directions): %s  pairs %d" % (grand, npairs))
print("R6 EN-R6-TR-SAGE DONE")
