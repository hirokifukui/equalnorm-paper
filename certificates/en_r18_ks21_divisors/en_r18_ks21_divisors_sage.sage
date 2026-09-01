import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r18_ks21_divisors_sage.sage -- r18 (2026-08-27), Sage 10.8 on logos: second leg of en_r18_ks21_divisors.m. Kuwata-Shioda sec 2.1 change of variables
# specialised to l2 = sigma(l1) on each diagonal divisor (walls, three lines, conic both branches): (I) identity symbolic in l1; (II) fibre length 1 at
# random points ON the divisor (lam2 = sigma(lam1) rational) -- same method as en_r17_ks21_cov_sage. Anchor EN-R18-KS21DS.
from sage.all import *
R = PolynomialRing(QQ, ['l1', 'x1', 'x2']); l1, x1, x2 = R.gens(); F = R.fraction_field(); l1 = F(l1); x1 = F(x1); x2 = F(x2)
cases = [("walls l2 = l1", lambda t: t), ("line w1=w2: l2 = 1/l1", lambda t: 1/t), ("line w0=w2: l2 = 1-l1", lambda t: 1-t), ("line w0=w1: l2 = l1/(l1-1)", lambda t: t/(t-1)), ("conic: l2 = 1/(1-l1)", lambda t: 1/(1-t)), ("conic: l2 = (l1-1)/l1", lambda t: (t-1)/t)]
nall = 0
for nm, sig in cases:
    l2 = sig(l1)
    f1 = x1*(x1-1)*(x1-l1); f2 = x2*(x2-1)*(x2-l2); t2 = f2/f1
    X = 4*t2*x1^3/x2; Y = 4*t2*x1^3*(t2*x1*(x1^2-l1) + x2*(x2^2-l2))/x2^3; u2 = t2*x1^2/x2^2
    A = (l1-1)^2*u2^2 - 2*(l1+1)*(l2+1)*u2 + (l2-1)^2; B = 16*l1*l2*u2^2
    idok = (Y^2 - (X^3 + A*X^2 + B*X) == 0)
    An = (l1-1)^2*u2^2 + 2*(l1+1)*(l2+1)*u2 + (l2-1)^2
    neg = (Y^2 - (X^3 + An*X^2 + B*X) == 0)
    degs = []
    for (lam1, p1, p2) in [(QQ(3)/7, QQ(2)/3, QQ(9)/5), (QQ(-4)/9, QQ(7)/2, QQ(-3)/4), (QQ(11)/3, QQ(-5)/6, QQ(8)/3)]:
        lam2 = sig(lam1)
        g1 = p1*(p1-1)*(p1-lam1); g2 = p2*(p2-1)*(p2-lam2)
        Kf = NumberField(polygen(QQ)^2 - g2/g1, 's'); s = Kf.gen()
        S = PolynomialRing(Kf, ['a1', 'a2', 'tt'], order='lex'); a1, a2, tt = S.gens()
        u0 = s*p1/p2; X0 = 4*s^2*p1^3/p2; Y0 = 4*s^2*p1^3*(s^2*p1*(p1^2-lam1) + p2*(p2^2-lam2))/p2^3
        h1 = a1*(a1-1)*(a1-lam1); h2 = a2*(a2-1)*(a2-lam2)
        I = S.ideal([tt^2*h1 - h2, u0*a2 - tt*a1, X0*a2 - 4*tt^2*a1^3, Y0*a2^3 - 4*tt^2*a1^3*(tt^2*a1*(a1^2-lam1) + a2*(a2^2-lam2))])
        J = I.saturation(S.ideal(a1*a2*tt))[0]
        dim = J.dimension(); n = J.vector_space_dimension()
        back = (a1 - p1 in J) and (a2 - p2 in J) and (tt - s in J)
        degs.append((dim, n, back))
    okII = all(d == 0 and n == 1 and b for (d, n, b) in degs)
    print("EN-R18-KS21DS %s: (I) identity: %s ; NEGCTRL (expect False): %s ; (II) three points on the divisor: fibre dim 0, length 1, recovers the point: %s" % (nm, idok, neg, okII))
    if idok and (not neg) and okII: nall += 1
print("EN-R18-KS21DS VERDICT: KS 2.1 identity and length-1 fibres at points of every diagonal divisor (6 of 6): %s" % (nall == 6))
print("EN-R18-KS21DS DONE")
