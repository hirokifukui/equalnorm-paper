import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r14_pair_torsion_sage.sage -- r14 (2026-08-27), Sage 10.8 on logos: second leg of en_r3_pair_torsion (A)(B) and of the symbolic order-4 section (GPT R13 Q46 priority A, items 50-51).
# From scratch: the genus-one quartic z^2 = q(t; x) = (Qb + 2P)(Qb - 2P) and the completion-of-the-square Weierstrass model of en_r4_shioda_exact/en_r11_sat_quartic (Sage leg),
# no Magma data.  (A) at the pair weights (3,1,+-1) and the good fibres x0 = 2, 5 (and x0 = 3, where the torsion grows): E_{x0}(Q(i))_tors and the order of T, via Sage's
# torsion_subgroup over the number field Q(i) (independent of Magma's TorsionSubgroup); (B) on the wall (1,2,3), (2,1,3), (1,2,-3) over Q(i)(x): k(S - T) = O exactly for k = 4,
# with S the contact section at a = 0 (t = 1/x); control: at (1,3,7) the a = 0 point is not on the curve.  Anchor prefix EN-R14-PTS.
from sage.all import *
y = polygen(QQ, 'y'); K = NumberField(y^2 + 1, 'i'); i = K.gen()

def model(F, l0, l1, l2, xv):
    """Weierstrass model E0/F of the Jacobian of z^2 = q(t; x = xv) with origin O = (t = i, z = zO); returns (E0, to_E, q, zO)."""
    R = PolynomialRing(F, 't'); t = R.gen()
    P = l0*xv*(1+t^2) + l1*t*(1+xv^2); Qb = l2*(1+xv^2)*(1+t^2)
    q = (Qb+2*P)*(Qb-2*P)
    zO = F(2*l1*(1+xv^2)); t0 = F(i)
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
    return E0, to_E, q, zO

print("EN-R14-PTS START (Sage second leg of en_r3_pair_torsion; K = Q(i))")
# (A) fibre torsion at the pair weights
resA = []
for (l0, l1, l2) in [(3, 1, 1), (3, 1, -1)]:
    for x0 in [2, 3, 5]:
        E0, to_E, q, zO = model(K, l0, l1, l2, K(x0))
        good = (q.discriminant() != 0)
        eT = to_E(K(i), -zO)
        Tor = E0.torsion_subgroup(); inv = list(Tor.invariants())
        oT = eT.order()
        print("EN-R14-PTS pair (%d,%d,%d) x0=%d good fibre: %s  order(T)=%s  E(Q(i))_tors invariants: %s  #=%d" % (l0, l1, l2, x0, good, oT, inv, Tor.order()))
        resA.append((x0, good, oT, inv))
predA = all(good and oT == 4 and inv == [4] for (x0, good, oT, inv) in resA if x0 in (2, 5)) and \
        all(good and oT == 4 and inv == [8] for (x0, good, oT, inv) in resA if x0 == 3)
print("EN-R14-PTS (A) at x0 in {2,5}: good fibre, T of order 4, torsion exactly Z/4 (x0 = 3: Z/8, T of order 4)  == True: %s" % predA)
print("EN-R14-PTS (A) consequence: J(Q(i)(x))_tors at (3,1,+-1) injects into Z/4 at a good fibre and contains T of order 4, hence = Z/4 (specialisation of torsion is injective at a good fibre; the same at the generic point of each pair component)")
# (B) wall: contact section at a = 0 over Q(i)(x)
Kx = PolynomialRing(K, 'x'); x = Kx.gen(); F = Kx.fraction_field()
resB = []
for (l0, l1, l2) in [(1, 2, 3), (2, 1, 3), (1, 2, -3), (1, 3, 7)]:
    E0, to_E, q, zO = model(F, l0, l1, l2, F(x))
    tS = F(1/x); H = (l0+l1)*(x^2-1); zS = F((x^2+1)*H/x^2)
    onc = (q(tS) == zS^2)
    print("EN-R14-PTS weight (%d,%d,%d): a = 0 point (t = 1/x) on the curve: %s" % (l0, l1, l2, onc))
    if onc:
        eT = to_E(F(i), -zO); eS = to_E(tS, zS); D = eS - eT
        ks = [ (k*D).is_zero() for k in range(1, 5) ]
        print("EN-R14-PTS wall (%d,%d,%d) over Q(i)(x): k*(S-T) == O for k=1..4: %s  2T == O: %s  4T == O: %s" % (l0, l1, l2, ks, (2*eT).is_zero(), (4*eT).is_zero()))
        resB.append(((l0, l1, l2), ks, (2*eT).is_zero(), (4*eT).is_zero()))
    else:
        resB.append(((l0, l1, l2), None, None, None))
predB = all(ks == [False, False, False, True] and not z2 and not z4 for (lam, ks, z2, z4) in resB if lam != (1, 3, 7)) and resB[-1][1] is None
print("EN-R14-PTS (B) S - T has exact order 4 on the three wall representatives, T non-torsion there, and the a = 0 point is NOT a section at (1,3,7) (control)  == True: %s" % predB)
# NEGCTRL: planted wrong z-coordinate for S on the wall (1,2,3) is rejected by the on-curve test
E0, to_E, q, zO = model(F, 1, 2, 3, F(x))
tS = F(1/x); zbad = F((x^2+1)*(3)*(x^2-1)/x^2) + 1
print("EN-R14-PTS NEGCTRL planted z_S + 1 on the wall (1,2,3): on curve == False (detected): %s" % (q(tS) != zbad^2))
# (C) symbolic order-4 section on the pair locus (second leg of en_r2_pair_Z4): over Q(i)(a)(x), at (a, 1, +-1), 2T != O and 4T == O
Kax = PolynomialRing(K, ['a', 'x']); av, xv = Kax.gens(); Fax = Kax.fraction_field()
resC = []
for sgn in (1, -1):
    E0, to_E, q, zO = model(Fax, Fax(av), Fax(1), Fax(sgn), Fax(xv))
    eT = to_E(Fax(i), -zO)
    z2 = (2*eT).is_zero(); z4 = (4*eT).is_zero()
    print("EN-R14-PTS (C) pair locus (a,1,%d) over Q(i)(a)(x): 2T == O: %s  4T == O: %s" % (sgn, z2, z4))
    resC.append((z2, z4))
print("EN-R14-PTS (C) T has exact order 4 at the generic point of both pair components  == True: %s" % all((not z2) and z4 for (z2, z4) in resC))
print("EN-R14-PTS DONE")
