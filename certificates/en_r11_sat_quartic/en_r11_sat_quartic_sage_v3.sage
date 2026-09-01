import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r11_sat_quartic_sage_v3.sage -- second (Sage) leg (v3 = Hensel/Pade primary criterion; ECF only on factors of degree <= 2 of the targets and self-controls) of en_r11_sat_quartic (r12, 2026-08-27, Sage 10.8 on logos). From scratch: the quartic -> Weierstrass
# construction and the point map are those of en_r4_shioda_exact/en_r4_shioda_sage.sage l.34-71 (t = t0 + 1/s, completion of the square; involution test),
# transcribed; no Magma data is used. Claim: on E/K(x) at lambda = (1,3,7), K = Q(i,a0), a0^2 = -11/15, none of the six R in {T, T+T2, S, S+T2, T+S, T+S+T2}
# is 2Q for a Q over Kbar(x). Test: duplication quartic F_R(U) (general Weierstrass model, b-invariants; verified on four points against Sage's own 2P),
# factor over K(x), exact constant field of K(x)[U]/(h) for each irreducible factor h (Sage FunctionField.exact_constant_field, an implementation
# independent of Magma's ExactConstantField) for factors of degree <= 2 (v1 hung on an irreducible quartic factor, > 4 min), and for every factor the
# HENSEL/PADE criterion (E-R12-2, independent of exact constant fields): a root r = p/q in Kbar(x) of G = delta*F_R in K[x][U] has q | lc_U(G), p | G(0),
# so deg q <= deg lc, deg p <= deg G(0); at a point x0 with delta(x0) != 0 and G(x0,U) squarefree, r(x0) = u0 is a simple root of G(x0,U) in K(u0), the
# Hensel lift of u0 in K(u0)[[x-x0]] is the unique series root with constant term u0 and equals the expansion of r, so r is recovered by the Pade approximant
# with the degree bounds and verified exactly by G(x, r) == 0. Hence: a root in Kbar(x) exists iff some irreducible factor phi of G(x0,U) over K yields a
# verified rational lift. Auxiliary: P.division_points(2) over K(x).
# Controls: positive R = 2T, 2S; planted sign errors at x(T) and x(S); SELFCTRL c1/c2/c3 of the detection function. Anchor EN-R11-SATSG (predicate lines).
from sage.all import *
y = polygen(QQ,'y')
K0 = NumberField([y^2+1, y^2+11/15], 'i,al'); K = K0.absolute_field('w'); fr, to = K.structure()
i = to(K0.gen(0)); a = to(K0.gen(1)); dK = K.absolute_degree()
print("EN-R11-SATSG constant field K = Q(i,a0): a0^2 =", a^2, " i^2 =", i^2, " [K:Q] =", dK)
Kx = PolynomialRing(K,'x'); x = Kx.gen(); F = Kx.fraction_field()
R = PolynomialRing(F,'t'); t = R.gen()
l0,l1,l2 = 1,3,7
P = l0*x*(1+t^2) + l1*t*(1+x^2); Qb = l2*(1+x^2)*(1+t^2)
q = (Qb+2*P)*(Qb-2*P)
zO = F(2*l1*(1+x^2))
tS = F((a*x+1)/(x-a)); H = (a^2*(l0-l1)+l0+l1)*(x^2-1) - 4*a*l1*x; zS = F((x^2+1)*H/(x-a)^2)
print("EN-R11-SATSG fidelity S on curve:", q(tS) == zS^2, " O,T on curve:", q(i) == zO^2)
t0 = F(i)
qT = q(t + t0); cq = qT.list() + [F(0)]*(5 - len(qT.list()))
A2c, Bc, Cc, Dc, Ec = cq[0], cq[1], cq[2], cq[3], cq[4]
assert A2c == zO^2
A = -zO
Rw = PolynomialRing(F,'w'); w_ = Rw.gen()
alpha = 2*A*w_ + Bc^2/(4*A^2) - Cc; beta = (Bc/A)*w_ - Dc; gamma = w_^2 - Ec
cub = beta^2 - 4*alpha*gamma
assert cub.degree() == 3
c3, c2, c1, c0 = cub[3], cub[2], cub[1], cub[0]
E0 = EllipticCurve(F, [0, c2, 0, c1*c3, c0*c3^2])
def to_E(tpt, zpt):
    if tpt == t0:
        assert zpt == zO or zpt == -zO
        if zpt == zO: return E0(0)
        wT = Cc/(2*A) - Bc^2/(8*A^3); assert alpha(wT) == 0
        return E0(c3*wT, -c3*beta(wT))
    sv = 1/(tpt - t0); Yv = sv^2*zpt; assert Yv^2 == A^2*sv^4 + Bc*sv^3 + Cc*sv^2 + Dc*sv + Ec
    wv = Yv - A*sv^2 - (Bc/(2*A))*sv; vv = 2*alpha(wv)*sv + beta(wv)
    assert vv^2 == cub(wv)
    return E0(c3*wv, c3*vv)
eT = to_E(t0, -zO); eS = to_E(tS, zS)
print("EN-R11-SATSG involution test iota(S) == T - S:", to_E(tS, -zS) == eT - eS)
print("EN-R11-SATSG j-invariant of E0 (for cross-leg comparison):", E0.j_invariant())
# 2-torsion over K(x)
dp2 = E0.division_polynomial(2)
r2 = [rt for rt, m in dp2.roots(F)]
print("EN-R11-SATSG 2-torsion x-coordinates over K(x):", len(r2), " == 1 (torsion Z/2 over K(x)):", len(r2) == 1)
T2 = E0.lift_x(r2[0]); assert 2*T2 == E0(0) and T2 != E0(0)
print("EN-R11-SATSG T2 has order 2:", True)
b2, b4, b6, b8 = E0.b_invariants()
RU = PolynomialRing(F,'U'); U = RU.gen()
def DupQuartic(xR): return (U^4 - b4*U^2 - 2*b6*U - b8) - xR*(4*U^3 + b2*U^2 + 2*b4*U + b6)
def xc(pt): return pt[0]
fc = True
for lab, pt in [("T", eT), ("S", eS), ("T+S", eT+eS), ("2T", 2*eT)]:
    v = DupQuartic(xc(2*pt))(xc(pt)); print("EN-R11-SATSG formula check F_{2P}(x(P)) = 0 for P =", lab, ":", v == 0); fc = fc and (v == 0)
print("EN-R11-SATSG duplication formula verified on 4 points:", fc)
# exact-constant-field test
FF = FunctionField(K, 'X'); X = FF.gen()
def toFF(f):
    f = F(f); return Kx(f.numerator())(X) / Kx(f.denominator())(X)
def HenselPadeRoots(FR, x0=QQ(2), extra=2):
    """Return the list of verified roots r in Kbar(x) of FR (as elements of K(u0)(x)), via Hensel lifting + Pade at x = x0. Raises if x0 is bad."""
    den = lcm([F(c).denominator() for c in FR.list()])
    G = FR * F(den)                                  # coefficients in K[x]
    gk = [Kx(F(c).numerator()) if F(c).denominator() == 1 else None for c in G.list()]
    assert all(g is not None for g in gk)
    lc = gk[-1]; g0 = gk[0]
    dq = lc.degree(); dp = g0.degree() if g0 != 0 else 0
    Nprec = dp + dq + 2 + extra
    RUK = PolynomialRing(K, 'u'); u = RUK.gen()
    G0 = sum(gk[k](x0) * u^k for k in range(len(gk)))
    assert gk[-1](x0) != 0 and G0.discriminant() != 0, "bad x0"
    roots = []
    for phi, m in G0.factor():
        f = phi.degree()
        if f == 1:
            Ku = K; u0 = -phi[0]/phi[1]
        else:
            Ku = K.extension(phi, 'u0'); u0 = Ku.gen()
        S = PowerSeriesRing(Ku, 's', default_prec=Nprec); sser = S.gen()
        Gs = [ (Kx(gk[k])(x0 + sser)) for k in range(len(gk)) ]     # coefficients as series in s
        def Gev(z): return sum(Gs[k] * z^k for k in range(len(Gs)))
        def Gdev(z): return sum(k * Gs[k] * z^(k-1) for k in range(1, len(Gs)))
        z = S(u0)
        for it in range(8):
            z = (z - Gev(z)/Gdev(z)).add_bigoh(Nprec)
        assert Gev(z).valuation() >= Nprec, "Hensel did not converge"
        try:
            pade = z.pade(dp, dq)
        except Exception:
            continue
        Kux = PolynomialRing(Ku, 'xx'); xx = Kux.gen(); Fu = Kux.fraction_field()
        r = pade.numerator()(xx - x0) / pade.denominator()(xx - x0)
        Gr = sum(Fu(Kx(gk[k]).change_ring(Ku)(xx)) * r^k for k in range(len(gk)))
        if Gr == 0:
            roots.append((f, r))
    return roots
def HalfSectionTest(FR, use_ecf=True):
    fac = FR.factor()
    nlin = 0; nsplit = 0; det = []
    for h, m in fac:
        e = h.degree()
        if e == 1:
            nlin += 1; det.append((e, 1, 0)); continue
        rel = None; g = None
        if use_ecf and e <= 2:
            RV = PolynomialRing(FF, 'V'); V = RV.gen()
            hV = sum(toFF(h[k]) * V^k for k in range(e+1))
            L = FF.extension(hV, 'v')
            ecf, emb = L.exact_constant_field()
            rel = ecf.absolute_degree() // dK; g = L.genus()
        det.append((e, rel, g))
    hroots = None
    for x0c in [QQ(2), QQ(3), QQ(5), QQ(7), QQ(-2), QQ(11)]:
        try:
            hroots = HenselPadeRoots(FR, x0=x0c); break
        except AssertionError as err:
            if "bad x0" in str(err): continue
            raise
    assert hroots is not None, "no good x0"
    nsplit = len(hroots)                              # verified roots in Kbar(x) (each root found once, in its own K(u0))
    return nlin, nsplit, det, [h.degree() for h, m in fac], [f for f, r in hroots]
# SELFCTRL
Gc1 = (U^2 + 3*(x^2+1)^2)*(U^2 + 5*x^2)
nl1, ns1, det1, dg1, hf1 = HalfSectionTest(Gc1)
print("EN-R11-SATSG SELFCTRL split-only-over-Kbar: factor degrees", dg1, " <deg,[K':K],genus> (ECF)", det1, " nlin", nl1, " Hensel/Pade roots in Kbar(x)", ns1, " (degrees of K(u0) over K:", hf1, ") == (0, 2: one lift per Galois orbit) and ECF every factor (2,2,0):", nl1 == 0 and ns1 == 2 and all(d == (2,2,0) for d in det1))
Gc2 = U^2 - x*(x^2+1)
nl2, ns2, det2, dg2, hf2 = HalfSectionTest(Gc2)
print("EN-R11-SATSG SELFCTRL non-split genus-1: <deg,[K':K],genus> (ECF)", det2, " Hensel/Pade roots", ns2, " == 0 and factor (2,1,1):", ns2 == 0 and det2 == [(2,1,1)])
Gc3 = (U - x)*(U^2 + 5*x^2)*(U^2 - x*(x^2+1))
nl3, ns3, det3, dg3, hf3 = HalfSectionTest(Gc3)
print("EN-R11-SATSG SELFCTRL mixed: factor degrees", dg3, " <deg,[K':K],genus> (ECF)", det3, " nlin", nl3, " Hensel/Pade roots", ns3, " == (1, 2):", nl3 == 1 and ns3 == 2)
# six targets
targets = [("T", eT), ("T+T2", eT+T2), ("S", eS), ("S+T2", eS+T2), ("T+S", eT+eS), ("T+S+T2", eT+eS+T2)]
nfound = 0
for lab, Rp in targets:
    FR = DupQuartic(xc(Rp))
    nlin, nsplit, det, degs, hfs = HalfSectionTest(FR)
    print("EN-R11-SATSG target", lab, " quartic degree", FR.degree(), " leading coeff", FR.leading_coefficient())
    print("EN-R11-SATSG target", lab, " factor degrees over K(x):", degs, " <deg, [K':K], genus> per factor (ECF, deg<=2 only):", det, " Hensel/Pade roots in Kbar(x):", nsplit)
    dpts = Rp.division_points(2)
    print("EN-R11-SATSG target", lab, " division_points(2) over K(x):", len(dpts))
    print("EN-R11-SATSG target", lab, " half-section over Kbar(x) exists:", nsplit > 0, " (linear factors over K(x):", nlin, ")")
    if nsplit > 0: nfound += 1
print("EN-R11-SATSG targets with a half-section over Kbar(x):", nfound, " of 6")
print("EN-R11-SATSG VERDICT index-2 overlattice of <T,S> + torsion at (1,3,7): ", "EXISTS" if nfound > 0 else "NONE  (d = 1 at (1,3,7))")
# positive controls
for lab, Rp, Pp in [("2T", 2*eT, eT), ("2S", 2*eS, eS)]:
    FR = DupQuartic(xc(Rp)); nlin, nsplit, det, degs, hfs = HalfSectionTest(FR, use_ecf=False)   # v3: ECF skipped on the controls (v2 hung > 4 min on the 2S quadratic factor)
    nd = len(Rp.division_points(2))
    print("EN-R11-SATSG POSCTRL R =", lab, ": F_R(x(P)) = 0:", FR(xc(Pp)) == 0, " linear factors over K(x):", nlin, " >= 2 (P and P+T2):", nlin >= 2, " Hensel/Pade roots:", nsplit, " >= 2:", nsplit >= 2, " division_points:", nd, " == 2:", nd == 2)
# planted negatives, tested at x(T) and x(S) (E-R11-7)
print("EN-R11-SATSG x(T) =", xc(eT), " x(S) =", xc(eS))
plants = [("+2 b6 U", U^4 - b4*U^2 + 2*b6*U - b8), ("+b4 U^2", U^4 + b4*U^2 - 2*b6*U - b8), ("+b8", U^4 - b4*U^2 - 2*b6*U + b8)]
for lab, pl in plants:
    badT = pl - xc(2*eT)*(4*U^3 + b2*U^2 + 2*b4*U + b6); badS = pl - xc(2*eS)*(4*U^3 + b2*U^2 + 2*b4*U + b6)
    vT = badT(xc(eT)) == 0; vS = badS(xc(eS)) == 0
    print("EN-R11-SATSG NEGCTRL planted", lab, ": F_{2T}(x(T)) = 0:", vT, " F_{2S}(x(S)) = 0:", vS, " detected on at least one control:", not (vT and vS))
print("EN-R11-SATSG NEGCTRL wrong target: F_{2T}(x(S)) = 0:", DupQuartic(xc(2*eT))(xc(eS)) == 0, " F_{2S}(x(T)) = 0:", DupQuartic(xc(2*eS))(xc(eT)) == 0, " (both must be false)")
print("EN-R11-SATSG DONE")
