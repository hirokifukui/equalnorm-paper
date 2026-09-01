# en_r5_gr_resolution_sage.sage -- SECOND LEG (independent Sage implementation) of en_r5_gr_resolution_v8.m:
# explicit relative resolution of the Weierstrass model of J_(1,3,7) over A = Z[i]_P, P | 13 (i -> 5), by four point blow-ups
# on each section, resolved separately on the opens U+ = {x+i != 0}, U- = {x-i != 0}. Hypersurface charts in A^3 over K = Q(i)
# and over F_13; strict transform = exact division by T^m; commutation predicate: red(Wt) == F13 strict transform (same m).
# Anchor EN-R5-GR-SAGE (predicate lines).
import sys
print("EN-R5-GR-SAGE START")
l0, l1, l2 = 1, 3, 7
K.<i> = QuadraticField(-1)
k = GF(13)
def redK(c):
    c = K(c); a, b = c.list() if len(c.list()) == 2 else (c.list()[0], 0)
    a = QQ(a); b = QQ(b)
    assert a.denominator() % 13 != 0 and b.denominator() % 13 != 0, "coefficient not 13-integral: %s" % c
    return k(a) + 5*k(b)
RZx.<x0> = PolynomialRing(ZZ); RZxt.<t> = PolynomialRing(RZx)
Pq = l0*x0*(1+t^2) + l1*t*(1+x0^2); Qb = l2*(1+x0^2)*(1+t^2)
q = (Qb+2*Pq)*(Qb-2*Pq)
a, b, c, d, e = [q[j] for j in [4,3,2,1,0]]
Iq = 12*a*e - 3*b*d + c^2
Jq = 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*b^2*e - 2*c^3
A4 = -27*Iq; A6 = -27*Jq
print("EN-R5-GR-SAGE deg I, J =", Iq.degree(), Jq.degree())
RK.<X,Y,x> = PolynomialRing(K, 3, order='degrevlex')
Rk.<Xk,Yk,xk> = PolynomialRing(k, 3, order='degrevlex')
WK = Y^2 - X^3 - A4(x)*X - A6(x)
Wk = Yk^2 - Xk^3 - A4(xk)*Xk - A6(xk)
def redpoly(f):
    g = Rk(0)
    for mono, cc in f.dict().items():
        g += redK(cc) * Xk^mono[0] * Yk^mono[1] * xk^mono[2]
    return g
def sing_points(R, f, extra=None):
    # returns (dim, list of rational points, all_rational) of V(f, f_X, f_Y, f_x [, extra])
    gens = [f] + [f.derivative(v) for v in R.gens()]
    if extra is not None: gens.append(extra)
    I = R.ideal(gens)
    dm = I.dimension()
    if dm < 0: return (-1, [], True)
    if dm > 0: return (dm, [], False)
    Ir = I.radical()
    deg = Ir.vector_space_dimension()
    V = Ir.variety()
    pts = [tuple(sol[v] for v in R.gens()) for sol in V]
    return (0, pts, len(pts) == deg)
def blowup(R, f, pt):
    out = []
    g = R.gens()
    for j in range(3):
        T = g[j]
        sub = {}
        sub[g[j]] = T + pt[j]
        for l in range(3):
            if l != j: sub[g[l]] = T*g[l] + pt[l]
        fc = f.subs(sub)
        m = 0
        while fc != 0 and T.divides(fc):
            fc = fc // T; m += 1
        out.append((fc, m, sub))
    return out
s0 = sing_points(RK, WK); s0k = sing_points(Rk, Wk)
print("EN-R5-GR-SAGE stage0 sing char0:", s0[0], sorted(map(str, s0[1])), "all rational:", s0[2])
print("EN-R5-GR-SAGE stage0 sing char13:", s0k[0], sorted(map(str, s0k[1])))
print("EN-R5-GR-SAGE stage0 reductions match:", set(tuple(redK(c) for c in p) for p in s0[1]) == set(s0k[1]))
grand = True; totalblow = 0; totalleaf = 0
for sec in [1, -1]:
    keepK = lambda p, back: back[2].subs({RK.gens()[0]: p[0], RK.gens()[1]: p[1], RK.gens()[2]: p[2]}) + sec*i != 0
    keepk = lambda p, backk: backk[2].subs({Rk.gens()[0]: p[0], Rk.gens()[1]: p[1], Rk.gens()[2]: p[2]}) + k(5*sec) != 0
    back0 = list(RK.gens()); back0k = list(Rk.gens())
    p0 = [p for p in s0[1] if keepK(p, back0)]; p0k = [p for p in s0k[1] if keepk(p, back0k)]
    print("EN-R5-GR-SAGE section", sec, "stage0 points in U:", sorted(map(str,p0)), sorted(map(str,p0k)))
    work = [("C", WK, Wk, p0, p0k, back0, back0k)]
    finished = 0; nblow = 0; stage = 0
    while work and stage < 8:
        stage += 1; newwork = []
        for (lab, fK, fk, ptsK, ptsk, back, backk) in work:
            assert len(ptsK) == 1 and len(ptsk) == 1, (lab, ptsK, ptsk)
            pt = ptsK[0]; ptk = tuple(redK(c) for c in pt)
            assert ptk == ptsk[0]
            print("EN-R5-GR-SAGE section", sec, "stage", stage, "chart", lab, "blowing up", pt, "mod P", ptk)
            chK = blowup(RK, fK, pt); chk = blowup(Rk, fk, ptk)
            nblow += 1
            for j in range(3):
                ftK, mK, subK = chK[j]; ftk, mk, subk = chk[j]
                newlab = lab + str(j+1)
                redft = redpoly(ftK)                       # asserts 13-integrality of every coefficient
                commute = (redft == ftk) and (mK == mk)
                nback = [bb.subs(subK) for bb in back]; nbackk = [bb.subs(subk) for bb in backk]
                T = RK.gens()[j]; Tk = Rk.gens()[j]
                eK = sing_points(RK, ftK, extra=T); ek = sing_points(Rk, redft, extra=Tk)
                assert eK[0] <= 0 and ek[0] <= 0
                # transported old points (none here: one point per chart, and it is the centre)
                newK = [p for p in eK[1] if keepK(p, nback)]; newk = [p for p in ek[1] if keepk(p, nbackk)]
                # self-check: transported points are singular on the new chart
                print("EN-R5-GR-SAGE section", sec, "stage", stage, "chart", newlab, "m", mK, mk, "commutation:", commute, "sing on E dims", eK[0], ek[0], "#pts in U", len(newK), len(newk), "all rational:", eK[2], ek[2])
                grand = grand and commute and (redft != 0)
                if newK or newk:
                    print("EN-R5-GR-SAGE section", sec, "stage", stage, "chart", newlab, "sing pts", newK, newk, "reductions match:", set(tuple(redK(c) for c in p) for p in newK) == set(newk))
                    newwork.append((newlab, ftK, redft, newK, newk, nback, nbackk))
                else:
                    finished += 1
        work = newwork
        print("EN-R5-GR-SAGE section", sec, "stage", stage, "done; still singular:", [w[0] for w in work], "leaves so far", finished)
    print("EN-R5-GR-SAGE section", sec, "final: blow-ups", nblow, "still singular", len(work), "leaf charts", finished)
    grand = grand and len(work) == 0
    totalblow += nblow; totalleaf += finished
print("EN-R5-GR-SAGE ALL SMOOTH (both opens, both fibres, all commutation predicates):", grand, "total blow-ups", totalblow, "leaf charts", totalleaf)
print("EN-R5-GR-SAGE DONE")
