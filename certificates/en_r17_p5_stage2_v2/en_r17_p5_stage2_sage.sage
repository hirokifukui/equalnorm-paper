import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r17_p5_stage2_sage.sage -- r17 (2026-08-27), Sage 10.8 on logos: independent second leg of P5 Stage 2 (GPT R16 items 35-44).
# From scratch: our fibration J_lambda as the completion-of-the-square Weierstrass model of z^2 = q(t; x) (model() of en_r14_pair_torsion_sage, no Magma data),
# moved to the 2-torsion form Y^2 = X (X^2 + a X + b); the Kuwata-Shioda J1 model Y^2 = X (X^2 + A(u) X + B(u)), A = (al-1)^2 u^4 - 2(al+1)(be+1) u^2 + (be-1)^2,
# B = 16 al be u^4 (KS 2.1, ledger sec 10 (KS2)), pulled back by u = c (x - i)/(x + i); (al, be) = the roots of q_lambda(z) = l1^2 z^2 - (l1^2 + l2^2 - l0^2) z + l2^2 and
# c = i (l1/l0)(1 - be) from the CLOSED FORM of Prop. K3 (ledger sec 10(d)), not from the Magma solve. Checks: b/a^2 = B/A^2; a/A a square in L(x) (even exponents +
# square leading constant), m constructed; a = m^2 A, b = m^4 B; KS->our (X,Y)->(m^2 X, m^3 Y) and our->KS (X,Y)->(m^-2 X, m^-3 Y) by substitution; compositions.
# Controls: (P) synthetic positive: KS scaled by m0 = x + 2 is recovered; (N1) sign of the middle coefficient of A flipped; (N2) b scaled by 4 (invariant); (N3) c -> 2c.
# Anchor prefix EN-R17-P5S2S.
from sage.all import *
y = polygen(QQ, 'y'); K = NumberField(y^2 + 1, 'i'); i = K.gen()

def model(F, l0, l1, l2, xv, iv):
    R = PolynomialRing(F, 't'); t = R.gen()
    P = l0*xv*(1+t^2) + l1*t*(1+xv^2); Qb = l2*(1+xv^2)*(1+t^2)
    q = (Qb+2*P)*(Qb-2*P)
    zO = F(2*l1*(1+xv^2)); t0 = F(iv)
    assert q(t0) == zO^2
    qT = q(t + t0); cq = qT.list() + [F(0)]*(5 - len(qT.list()))
    A2c, Bc, Cc, Dc, Ec = cq[0], cq[1], cq[2], cq[3], cq[4]
    assert A2c == zO^2
    A = -zO
    Rw = PolynomialRing(F, 'w'); w_ = Rw.gen()
    alpha = 2*A*w_ + Bc^2/(4*A^2) - Cc; beta = (Bc/A)*w_ - Dc; gamma = w_^2 - Ec
    cub = beta^2 - 4*alpha*gamma
    assert cub.degree() == 3
    c3, c2, c1, c0 = cub[3], cub[2], cub[1], cub[0]
    return EllipticCurve(F, [0, c2, 0, c1*c3, c0*c3^2])

def sqrt_in_Fx(r, Lx):
    """r in Frac(L[x]); return (True, m) with m^2 == r, or (False, None)."""
    num = Lx(r.numerator()); den = Lx(r.denominator())
    fn = num.factor(); fd = den.factor()
    if any(e % 2 for (_, e) in fn) or any(e % 2 for (_, e) in fd): return False, None
    lc = fn.unit() / fd.unit()
    ok = lc.is_square()
    if not ok: return False, None
    m = sqrt(lc) * prod(p^(e//2) for (p, e) in fn) / prod(p^(e//2) for (p, e) in fd)
    assert m^2 == r
    return True, m

def two_torsion_form(E, Lx):
    a1, a2, a3, a4, a6 = E.a_invariants(); assert a1 == 0 and a3 == 0
    Fx = Lx.fraction_field(); RX = PolynomialRing(Fx, 'X'); X = RX.gen()
    rts = (X^3 + a2*X^2 + a4*X + a6).roots(multiplicities=False)
    assert len(rts) == 1, rts
    xi = rts[0]
    a = 3*xi + a2; b = 3*xi^2 + 2*a2*xi + a4
    E2 = EllipticCurve(Fx, [0, a, 0, b, 0])
    assert E2.j_invariant() == E.j_invariant()
    return a, b

def check(label, aa, bb, A, B, Lx, RXY, tagpre):
    X, Y = RXY.gens()
    Fo = Y^2 - X*(X^2 + aa*X + bb); Fk = Y^2 - X*(X^2 + A*X + B)
    inv = (bb/aa^2 == B/A^2)
    issq, m = sqrt_in_Fx(aa/A, Lx)
    if not issq:
        print("%s %s: invariant b/a^2 = B/A^2: %s ; a/A square in L(x): False" % (tagpre, label, inv)); return inv, False, False, False, None
    eq1 = (aa == m^2*A); eq2 = (bb == m^4*B)
    fwd = (Fo(m^2*X, m^3*Y) == m^6*Fk)      # KS -> our
    bwd = (Fk(X/m^2, Y/m^3) == Fo/m^6)      # our -> KS
    comp = ((m^2*X)(X/m^2, Y/m^3) == X) and ((m^3*Y)(X/m^2, Y/m^3) == Y)
    print("%s %s: invariant b/a^2 = B/A^2: %s ; a/A square in L(x): True ; a = m^2 A: %s ; b = m^4 B: %s ; KS->our (m^2X,m^3Y) lands on our curve: %s ; our->KS (m^-2X,m^-3Y) lands on KS: %s ; compositions identity: %s" % (tagpre, label, inv, eq1, eq2, fwd, bwd, comp))
    return inv, eq1 and eq2, fwd, bwd, m

print("EN-R17-P5S2S START (Sage second leg of P5 Stage 2; closed-form (al, be, c); K = Q(i))")
allok = True
for (l0, l1, l2, D) in [(1, 3, 7, 165), (2, 5, 11, 14)]:
    z = polygen(K, 'z')
    qz = l1^2*z^2 - (l1^2 + l2^2 - l0^2)*z + l2^2
    disc = qz.discriminant()
    Lrel = K.extension(z^2 - D, 's'); L = Lrel.absolute_field('w'); fr, to = L.structure()
    iL = to(Lrel(i)); sL = to(Lrel.gen())
    wall = prod(l0 + e1*l1 + e2*l2 for e1 in (1, -1) for e2 in (1, -1))
    print("EN-R17-P5S2S (%d,%d,%d): disc q_lambda = %s ; wall product D_lambda = %s ; disc = 4 l1^2 ... check disc/(wall product) is a square in Q: %s" % (l0, l1, l2, disc, wall, QQ(disc/wall).is_square()))
    zL = polygen(L, 'z')
    qL = l1^2*zL^2 - (l1^2 + l2^2 - l0^2)*zL + l2^2
    roots = qL.roots(multiplicities=False)
    assert len(roots) == 2
    Lx = PolynomialRing(L, 'x'); x = Lx.gen(); Fx = Lx.fraction_field()
    E = model(Fx, l0, l1, l2, Fx(x), iL)
    aa, bb = two_torsion_form(E, Lx)
    print("EN-R17-P5S2S (%d,%d,%d): our 2-torsion form built from scratch: deg a = %d/%d, deg b = %d/%d" % (l0, l1, l2, aa.numerator().degree(), aa.denominator().degree(), bb.numerator().degree(), bb.denominator().degree()))
    RXY = PolynomialRing(Fx, ['X', 'Y'])
    nok = 0
    for (al, be) in [(roots[0], roots[1]), (roots[1], roots[0])]:
        c = iL*(QQ(l1)/QQ(l0))*(1 - be)
        u = c*(x - iL)/(x + iL)
        A = (al-1)^2*u^4 - 2*(al+1)*(be+1)*u^2 + (be-1)^2; B = 16*al*be*u^4
        inv, eqs, fwd, bwd, m = check("(%d,%d,%d) (al,be) = (%s, %s)" % (l0, l1, l2, al, be), aa, bb, A, B, Lx, RXY, "EN-R17-P5S2S")
        if inv and eqs and fwd and bwd: nok += 1
        if m is not None and (al, be) == (roots[0], roots[1]):
            # controls at the first pair
            Ap = (al-1)^2*u^4 + 2*(al+1)*(be+1)*u^2 + (be-1)^2
            n1 = check("(%d,%d,%d) NEGCTRL sign of the middle coefficient of A flipped" % (l0, l1, l2), aa, bb, Ap, B, Lx, RXY, "EN-R17-P5S2S")
            n2 = check("(%d,%d,%d) NEGCTRL b scaled by 4" % (l0, l1, l2), aa, 4*bb, A, B, Lx, RXY, "EN-R17-P5S2S")
            u3 = 2*c*(x - iL)/(x + iL); A3 = (al-1)^2*u3^4 - 2*(al+1)*(be+1)*u3^2 + (be-1)^2; B3 = 16*al*be*u3^4
            n3 = check("(%d,%d,%d) NEGCTRL c -> 2c" % (l0, l1, l2), aa, bb, A3, B3, Lx, RXY, "EN-R17-P5S2S")
            negfail = all(not (r[0] and r[1] and r[2] and r[3]) for r in (n1, n2, n3))
            m0 = Fx(x + 2)
            p = check("(%d,%d,%d) POSCTRL synthetic: KS scaled by m0 = x + 2" % (l0, l1, l2), m0^2*A, m0^4*B, A, B, Lx, RXY, "EN-R17-P5S2S")
            posok = p[0] and p[1] and p[2] and p[3] and (p[4] == m0 or p[4] == -m0)
            print("EN-R17-P5S2S (%d,%d,%d) CONTROLS: all three negative controls fail: %s ; synthetic positive control recovers m0 up to sign: %s" % (l0, l1, l2, negfail, posok))
            allok = allok and negfail and posok
    print("EN-R17-P5S2S (%d,%d,%d) VERDICT: closed-form pairs verified (invariant, a = m^2 A, b = m^4 B, both directions by substitution): %d / 2 == 2: %s" % (l0, l1, l2, nok, nok == 2))
    allok = allok and (nok == 2)
print("EN-R17-P5S2S OVERALL: both fibres, both orderings, all controls as expected: %s" % allok)
print("EN-R17-P5S2S DONE")
