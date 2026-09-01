# en_r5_ws_curve_sage.sage -- SECOND LEG (Sage 10.8, logos) for en_r5_ws_curve_v2.m: the curve C: lambda = (1, 3+u, 7),
# generic fibre over F = Q(i)(u), special fibre u = 0 (= (1,3,7) over K = Q(i)).
# Sage cannot run Groebner bases over Q(i)(u) (Singular has no such coefficient field; the generic fallback is a toy implementation),
# so this leg is a CHECKER of the Magma certificate on the F side and an INDEPENDENT RECOMPUTATION on the K side:
#   K side: full recomputation as in en_r5_gr_resolution_sage.sage (singular points by Groebner over K, blow-ups, strict transforms).
#   F side: the 30 centres are read from the Magma log (CENTRE lines); each centre is verified to be a singular point of the current
#           F-chart by evaluation (f = f_X = f_Y = f_x = 0), the blow-up charts and the exact division by T^m are recomputed, and the
#           predicates (a) m_F == m_K, (b) coefficient denominators nonzero at u = 0, (c) spec_{u->0}(Wt_F) == Wt_K (the K-side strict
#           transform recomputed here), spec(Wt_F) != 0, and "spec(centre_F) == centre_K" are checked.
# Under design B (ledger GR_PHASE_MINUS1 sec 3.3) these are exactly the load-bearing predicates; completeness of the F-singular locus
# (Magma (d)) is not load-bearing and is not rechecked here. Usage: sage en_r5_ws_curve_sage.sage <magma v2 log>. Anchor EN-R5-WS-SAGE.
import sys, re
logpath = sys.argv[1]
print("EN-R5-WS-SAGE START checker leg on", logpath)
K.<i> = QuadraticField(-1)
Fu = PolynomialRing(K, 'u'); F = FractionField(Fu); u = F.gen()
def specF(c):
    c = F(c); n = c.numerator(); d = c.denominator()
    assert d(0) != 0, "not u-integral: %s" % c
    return K(n(0)) / K(d(0))
# ---- model over F and over K ----
def weier(Fld, l1):
    Rx = PolynomialRing(Fld, 'x0'); x0 = Rx.gen(); Rxt = PolynomialRing(Rx, 't'); t = Rxt.gen()
    Pq = 1*x0*(1+t^2) + l1*t*(1+x0^2); Qb = 7*(1+x0^2)*(1+t^2)
    q = (Qb+2*Pq)*(Qb-2*Pq)
    a, b, c, d, e = [q[j] for j in [4,3,2,1,0]]
    Iq = 12*a*e - 3*b*d + c^2
    Jq = 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*b^2*e - 2*c^3
    R = PolynomialRing(Fld, 3, names=('X','Y','x'), order='degrevlex')
    X, Y, x = R.gens()
    W = Y^2 - X^3 - (-27*Iq)(x)*X - (-27*Jq)(x)
    return R, W, Iq.degree(), Jq.degree()
RF, WF, dIF, dJF = weier(F, F(3) + u)
RK, WK, dIK, dJK = weier(K, K(3))
print("EN-R5-WS-SAGE deg I, J over F:", dIF, dJF, " over K:", dIK, dJK)
def specpoly(f):
    g = RK(0); gK = RK.gens()
    for e, cc in f.dict().items():
        g += specF(cc) * gK[0]^e[0] * gK[1]^e[1] * gK[2]^e[2]
    return g
def denlcm(f):
    D = Fu(1)
    for cc in f.coefficients(): D = D.lcm(F(cc).denominator())
    return D
def divT(R, f, j):
    d = f.dict()
    if not d or any(e[j] == 0 for e in d): return f, False
    return R({tuple(e[:j]) + (e[j]-1,) + tuple(e[j+1:]): c for e, c in d.items()}), True
def blowup(R, f, pt):
    out = []; g = R.gens()
    for j in range(3):
        T = g[j]; sub = {g[j]: T + pt[j]}
        for l in range(3):
            if l != j: sub[g[l]] = T*g[l] + pt[l]
        fc = f.subs(sub); m = 0
        while fc != 0:
            fc2, ok = divT(R, fc, j)
            if not ok: break
            fc = fc2; m += 1
        out.append((fc, m, sub))
    return out
def sing_points_K(f, extra=None):   # Groebner over K (Singular): all singular points, degree-1 components
    gens = [f] + [f.derivative(v) for v in RK.gens()]
    if extra is not None: gens.append(extra)
    I = RK.ideal(gens); dm = I.dimension()
    if dm < 0: return (-1, [], True)
    if dm > 0: return (dm, [], False)
    Ir = I.radical(); deg = Ir.vector_space_dimension(); V = Ir.variety()
    pts = [tuple(K(sol[v]) for v in RK.gens()) for sol in V]
    return (0, pts, len(pts) == deg)
def is_sing_F(f, pt):   # evaluation only
    sub = {v: pt[k] for k, v in enumerate(RF.gens())}
    vals = [F(f.subs(sub))] + [F(f.derivative(v).subs(sub)) for v in RF.gens()]
    return all(vv == 0 for vv in vals)
# ---- read the Magma centres ----
cen = {}
pat = re.compile(r'EN-R5-WS CENTRE sec= (-?1)  stage= (\d+)  chart= (C\d*)  pt= \[(.*)\]\s*$')
for line in open(logpath):
    mm = pat.match(line.rstrip('\n'))
    if mm:
        sec, st, ch, body = int(mm.group(1)), int(mm.group(2)), mm.group(3), mm.group(4)
        coords = [F(sage_eval(s, locals={'u': u, 'i': i})) for s in body.split(',')]
        assert len(coords) == 3
        cen[(sec, ch)] = coords
print("EN-R5-WS-SAGE centres read from the Magma log:", len(cen))
# ---- stage 0 ----
s0K = sing_points_K(WK)
print("EN-R5-WS-SAGE stage0 special(K) singular points (Groebner):", sorted(map(str, s0K[1])), " all rational:", s0K[2])
grand = True; nchart = 0; totalblow = 0; totalleaf = 0; irr = set()
for sec in [1, -1]:
    keepF = lambda p, back: F(back[2].subs({RF.gens()[0]: p[0], RF.gens()[1]: p[1], RF.gens()[2]: p[2]})) + sec*i != 0
    keepK = lambda p, back: K(back[2].subs({RK.gens()[0]: p[0], RK.gens()[1]: p[1], RK.gens()[2]: p[2]})) + sec*i != 0
    p0K = [p for p in s0K[1] if keepK(p, list(RK.gens()))]
    print("EN-R5-WS-SAGE section", sec, "stage0 special points in U:", sorted(map(str, p0K)))
    work = [("C", WF, WK, p0K, list(RF.gens()), list(RK.gens()))]
    finished = 0; nblow = 0; stage = 0
    while work and stage < 8:
        stage += 1; newwork = []
        for (lab, fF, fK, ptsK, back, backK) in work:
            assert len(ptsK) == 1, (lab, ptsK)
            ptK = ptsK[0]
            assert (sec, lab) in cen, "no Magma centre for %s %s" % (sec, lab)
            pt = cen[(sec, lab)]
            singF = is_sing_F(fF, pt)
            specpt = tuple(specF(c) for c in pt)
            print("EN-R5-WS-SAGE section", sec, "stage", stage, "chart", lab, "Magma centre is a singular point of the F-chart (f=f_X=f_Y=f_x=0):", singF, " spec(centre) == Sage K-centre:", specpt == ptK, " K-centre", ptK)
            grand = grand and singF and (specpt == ptK)
            chF = blowup(RF, fF, pt); chK = blowup(RK, fK, ptK)
            nblow += 1
            for j in range(3):
                ftF, mF, subF = chF[j]; ftK, mK, subK = chK[j]
                newlab = lab + str(j+1)
                D = denlcm(ftF); integral = D(0) != 0
                for g, e in D.factor(): irr.add(g)
                spft = specpoly(ftF)
                commute = (spft == ftK) and (mF == mK)
                nback = [bb.subs(subF) for bb in back]; nbackK = [bb.subs(subK) for bb in backK]
                eK = sing_points_K(ftK, extra=RK.gens()[j])
                assert eK[0] <= 0
                newK = [p for p in eK[1] if keepK(p, nbackK)]
                nchart += 1
                print("EN-R5-WS-SAGE section", sec, "stage", stage, "chart", newlab, "m generic/special:", mF, mK, " Wt u-integral (denominator nonzero at u=0):", integral, " denominator degree:", D.degree(), " spec(Wt) nonzero:", spft != 0, " spec(Wt) == (1,3,7) strict transform (commutation):", commute, " special sing on E dim", eK[0], " #special sing pts in U:", len(newK), " all rational:", eK[2])
                grand = grand and integral and (spft != 0) and commute
                if newK:
                    newwork.append((newlab, ftF, ftK, newK, nback, nbackK))
                else:
                    finished += 1
        work = newwork
        print("EN-R5-WS-SAGE section", sec, "stage", stage, "done; special side still singular:", [w[0] for w in work], " leaves so far", finished)
    print("EN-R5-WS-SAGE section", sec, "final: blow-ups", nblow, " special side still singular", len(work), " leaf charts", finished)
    grand = grand and len(work) == 0
    totalblow += nblow; totalleaf += finished
irrs = sorted(irr, key=lambda g: (g.degree(), str(g)))
print("EN-R5-WS-SAGE irreducible denominator factors along C:", [str(g) for g in irrs], " values at u=0:", [str(g(0)) for g in irrs], " all nonzero:", all(g(0) != 0 for g in irrs))
print("EN-R5-WS-SAGE ALL PREDICATES (centres singular + spec(centre)=K-centre + m + u-integrality + commutation + spec(Wt)!=0, special fibre smooth by Groebner over K):", grand, " charts checked", nchart, " blow-ups", totalblow, " leaf charts", totalleaf, " centres used", len(cen))
print("EN-R5-WS-SAGE DONE")
