# en_r20_ks21_hecke_sage v3 -- r23 (2026-08-29). Mathematics identical to the r20
# script; the ONLY change is the printing (GPT R22 item 6, claim granularity).
import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r20_ks21_hecke_sage.sage -- r20 (2026-08-28), Sage 10.8 on logos: second leg of en_r20_ks21_hecke.m (v2).
# KS sec 2.1 at the generic point of the two H2 orbit representatives, alpha/beta rational in the parameter m
# (conic via t = 2(3+m)/(1-m^2), s = 1+mt; quartic via the recon2 parametrisation with sqrt(D) = (4/9)*guess).
# (I) identity + FIDELITY Phi2(j(alpha), j(beta)) = 0 symbolic; (II) fibre length 1 at three rational m per
# component (same method as en_r18_ks21_divisors_sage). Anchor EN-R20-KS21HS.
from sage.all import *
R = PolynomialRing(QQ, ['m', 'x1', 'x2']); mg, x1, x2 = R.gens(); F = R.fraction_field()
m = F(mg); x1 = F(x1); x2 = F(x2)
def jf(z): return 256*(z**2 - z + 1)**3 / (z**2*(z - 1)**2)
def Phi2(X, Y):
    return (X**3 + Y**3 - X**2*Y**2 + 1488*(X**2*Y + X*Y**2) - 162000*(X**2 + Y**2)
            + 40773375*X*Y + 8748000000*(X + Y) - 157464000000000)
def conic_pair(mm):
    t = 2*(3+mm)/(1-mm**2); s = 1 + mm*t
    e1 = 1 + t**2 - 4*t; e2 = t**2
    return ((e1 + (t-1)*s)/2, (e1 - (t-1)*s)/2)
def quartic_pair(mm):
    w0 = QQ(2401)/576432081*mm**4 + QQ(5488)/576432081*mm**3 - QQ(2349746)/576432081*mm**2 - QQ(112)/24009*mm + 1
    w1 = -QQ(7203)/64048009*mm**4 - QQ(16464)/64048009*mm**3 + QQ(2340338)/64048009*mm**2 - QQ(184368184)/576432081*mm + QQ(2924207)/3625359
    w2 = -QQ(76832)/576432081*mm**4 + QQ(1525664)/576432081*mm**3 + QQ(307328)/64048009*mm**2 + QQ(1609216)/576432081*mm + QQ(2048)/3817431
    e1 = (w1 + w2 - w0)/w1; e2 = w2/w1
    sq = QQ(4)/9*(mm + QQ(4)/7)*(mm**2 - 21*mm + QQ(6778)/7) / ((mm - QQ(143)/21)**2*(mm + QQ(159)/7))
    return ((e1 + sq)/2, (e1 - sq)/2, e1, e2, sq)
# symbolic sanity: quartic sqrt exact + fidelity both components
alC, beC = conic_pair(m)
print("CONIC FIDELITY symbolic:", Phi2(jf(alC), jf(beC)) == 0)
alQ, beQ, e1q, e2q, sq = quartic_pair(m)
print("QUARTIC sqrt(D) exact symbolic:", sq**2 == e1q**2 - 4*e2q)
print("QUARTIC FIDELITY symbolic:", Phi2(jf(alQ), jf(beQ)) == 0)
cases = [("conic w0^2=16w1w2", alC, beC, lambda v: conic_pair(v)[:2], [QQ(2), QQ(1)/3, QQ(-5)]),
         ("quartic Q0", alQ, beQ, lambda v: quartic_pair(v)[:2], [QQ(2), QQ(1)/3, QQ(-5)])]
nall = 0
for nm, l1, l2, pairf, mvals in cases:
    f1 = x1*(x1-1)*(x1-l1); f2 = x2*(x2-1)*(x2-l2); t2 = f2/f1
    X = 4*t2*x1**3/x2; Y = 4*t2*x1**3*(t2*x1*(x1**2-l1) + x2*(x2**2-l2))/x2**3; u2 = t2*x1**2/x2**2
    A = (l1-1)**2*u2**2 - 2*(l1+1)*(l2+1)*u2 + (l2-1)**2; B = 16*l1*l2*u2**2
    idok = (Y**2 - (X**3 + A*X**2 + B*X) == 0)
    An = (l1-1)**2*u2**2 + 2*(l1+1)*(l2+1)*u2 + (l2-1)**2
    neg = (Y**2 - (X**3 + An*X**2 + B*X) == 0)
    degs = []
    for mv in mvals:
        lam1, lam2 = pairf(mv)
        for (p1, p2) in [(QQ(2)/3, QQ(9)/5)]:
            g1 = p1*(p1-1)*(p1-lam1); g2 = p2*(p2-1)*(p2-lam2)
            Kf = NumberField(polygen(QQ)**2 - g2/g1, 's'); s = Kf.gen()
            S = PolynomialRing(Kf, ['a1', 'a2', 'tt'], order='lex'); a1, a2, tt = S.gens()
            u0 = s*p1/p2; X0 = 4*s**2*p1**3/p2; Y0 = 4*s**2*p1**3*(s**2*p1*(p1**2-lam1) + p2*(p2**2-lam2))/p2**3
            h1 = a1*(a1-1)*(a1-lam1); h2 = a2*(a2-1)*(a2-lam2)
            I = S.ideal([tt**2*h1 - h2, u0*a2 - tt*a1, X0*a2 - 4*tt**2*a1**3, Y0*a2**3 - 4*tt**2*a1**3*(tt**2*a1*(a1**2-lam1) + a2*(a2**2-lam2))])
            J = I.saturation(S.ideal(a1*a2*tt))[0]
            dim = J.dimension(); n = J.vector_space_dimension()
            back = (a1 - p1 in J) and (a2 - p2 in J) and (tt - s in J)
            degs.append((dim, n, back))
    okII = all(d == 0 and n == 1 and b for (d, n, b) in degs)
    # r23 (GPT R22 item 6): one predicate per line, so that the symbolic identity
    # can carry its own claim (and become the second leg of the identity claim).
    # The legacy combined line is kept verbatim so earlier anchors still resolve.
    print("EN-R20-KS21HS-V3 %s (I) identity: %s" % (nm, idok))
    print("EN-R20-KS21HS-V3 %s (I) NEGCTRL identity sign-flip (expect False): %s" % (nm, neg))
    print("EN-R20-KS21HS-V3 %s (II) three m-points: fibre dim 0, length 1, recovers the point: %s" % (nm, okII))
    print("EN-R20-KS21HS %s: (I) identity: %s ; NEGCTRL (expect False): %s ; (II) three m-points: fibre dim 0, length 1, recovers the point: %s" % (nm, idok, neg, okII))
    if idok and (not neg) and okII: nall += 1
print("EN-R20-KS21HS VERDICT: fidelity + KS 2.1 identity symbolic and length-1 fibres at points of both H2 representatives: %s" % (nall == 2))
print("R23 KS21HS V3 DONE")
