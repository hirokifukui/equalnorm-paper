# en_r5_ws_weight2_sage.sage -- SECOND LEG (Sage 10.8, logos) for en_r5_ws_weight2_v5.m (design B + order lemma, ledger sec 3.3/3.4).
# Checker of the load-bearing premises of the order lemma at each of the 30 blow-ups over G = Q(i)(m1,m2), lambda = (1,m1,m2):
#   the G-centre (read from the Magma v5 log, CENTRE lines) is a singular point of the current G-chart (f = f_X = f_Y = f_x = 0, evaluation),
#   its coordinates are regular along C (m1 -> 3+u, m2 -> 7), its specialisation equals the F-centre of curve v3 (read from the v3 log),
#   and (stages 1-3, needed to build the next G-chart) the blow-up substitution has T-adic order exactly 2 in the G-chart.
# No Groebner basis is used (Sage has none over Q(i)(m1,m2)); the G-charts are rebuilt by substitution and exact division by T^2.
# Usage: sage en_r5_ws_weight2_sage.sage <magma weight2 v5 log> <magma curve v3 log>. Anchor EN-R5-W2-SAGE.
import sys, re
wlog, clog = sys.argv[1], sys.argv[2]
print("EN-R5-W2-SAGE START checker leg on", wlog, "and", clog)
K.<i> = QuadraticField(-1)
Pm = PolynomialRing(K, ['m1','m2']); G = FractionField(Pm); m1, m2 = G.gens()
Fu = PolynomialRing(K, 'u'); F = FractionField(Fu); u = F.gen()
def specG(c):
    c = G(c); n = c.numerator(); d = c.denominator()
    ds = d(3 + u, 7); assert ds != 0, "not regular along C: %s" % c
    return F(n(3 + u, 7)) / ds
def regC(c):
    return G(c).denominator()(3 + u, 7) != 0
RG = PolynomialRing(G, 3, names=('X','Y','x'), order='degrevlex')
X, Y, x = RG.gens()
Rx = PolynomialRing(G, 'x0'); x0 = Rx.gen(); Rxt = PolynomialRing(Rx, 't'); t = Rxt.gen()
Pq = 1*x0*(1+t^2) + m1*t*(1+x0^2); Qb = m2*(1+x0^2)*(1+t^2)
q = (Qb+2*Pq)*(Qb-2*Pq)
a, b, c, d, e = [q[j] for j in [4,3,2,1,0]]
Iq = 12*a*e - 3*b*d + c^2
Jq = 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*b^2*e - 2*c^3
WG = Y^2 - X^3 - (-27*Iq)(x)*X - (-27*Jq)(x)
print("EN-R5-W2-SAGE deg I, J over G:", Iq.degree(), Jq.degree())
def divT(f, j):
    dd = f.dict()
    if not dd or any(ex[j] == 0 for ex in dd): return f, False
    return RG({tuple(ex[:j]) + (ex[j]-1,) + tuple(ex[j+1:]): cc for ex, cc in dd.items()}), True
def blowup1(f, pt, j):
    g = RG.gens(); T = g[j]; sub = {g[j]: T + pt[j]}
    for l in range(3):
        if l != j: sub[g[l]] = T*g[l] + pt[l]
    fc = f.subs(sub); m = 0
    while fc != 0:
        fc2, ok = divT(fc, j)
        if not ok: break
        fc = fc2; m += 1
    return fc, m
def is_sing(f, pt):
    sub = {v: pt[k] for k, v in enumerate(RG.gens())}
    vals = [G(f.subs(sub))] + [G(f.derivative(v).subs(sub)) for v in RG.gens()]
    return all(vv == 0 for vv in vals)
def readcentres(path, tag, loc):
    cen = {}
    pat = re.compile(tag + r' CENTRE sec= (-?1)  stage= (\d+)  chart= (C\d*)  pt= \[(.*)\]\s*$')
    for line in open(path):
        mm = pat.match(line.rstrip('\n'))
        if mm:
            cen[(int(mm.group(1)), mm.group(3))] = [sage_eval(s, locals=loc) for s in mm.group(4).split(',')]
    return cen
cenG = readcentres(wlog, 'EN-R5-W2', {'m1': m1, 'm2': m2, 'i': i})
cenF = readcentres(clog, 'EN-R5-WS', {'u': u, 'i': i})
print("EN-R5-W2-SAGE centres read: G", len(cenG), " F (curve v3)", len(cenF))
grand = True; nblow = 0
for sec in [1, -1]:
    # chart tree: label -> current G-chart polynomial; stage-4 charts are leaves (no further blow-up)
    charts = {"C": WG}
    order = ["C", "C1", "C3", "C11", "C13", "C31", "C33", "C111", "C113", "C131", "C133", "C311", "C313", "C331", "C333"]
    for lab in order:
        f = charts[lab]; pt = [G(cc) for cc in cenG[(sec, lab)]]
        singG = is_sing(f, pt)
        reg = all(regC(cc) for cc in pt)
        spec_ok = [specG(cc) for cc in pt] == [F(cc) for cc in cenF[(sec, lab)]]
        nblow += 1
        st = len(lab)
        print("EN-R5-W2-SAGE section", sec, "stage", st, "chart", lab, "G-centre singular on the G-chart (evaluation):", singG, " regular along C:", reg, " s(G-centre) == F-centre (curve v3):", spec_ok)
        grand = grand and singG and reg and spec_ok
        if st <= 3:
            for j in range(3):
                ft, m = blowup1(f, pt, j)
                newlab = lab + str(j+1)
                print("EN-R5-W2-SAGE section", sec, "stage", st, "chart", newlab, "T-adic order of the G blow-up = 2:", m == 2, " #terms", len(ft.dict()))
                grand = grand and (m == 2)
                if newlab in order: charts[newlab] = ft
print("EN-R5-W2-SAGE ALL PREMISES (30 G-centres singular + regular along C + specialise to the curve-v3 F-centres; stages 1-3 order 2):", grand, " blow-ups", nblow)
print("EN-R5-W2-SAGE DONE")
