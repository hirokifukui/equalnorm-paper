import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r17_ks21_cov_sage.sage -- r17 (2026-08-27), Sage 10.8 on logos. Kuwata-Shioda sec 2.1 (arXiv:math/0609473v3, artifact PDF, read verbatim): on Km(C1 x C2) with
# C_i : y_i^2 = x_i (x_i - 1)(x_i - lambda_i), k(Km) = k(x1, x2, t), t = y2/y1 (sec 1.3), the J1 parameter u = t x1/x2 and the change of variables
# X = 4 t^2 x1^3 / x2,  Y = 4 t^2 x1^3 (t^2 x1 (x1^2 - lambda1) + x2 (x2^2 - lambda2)) / x2^3  give the Weierstrass equation
# Y^2 = X^3 + ((lambda1-1)^2 u^4 - 2(lambda1+1)(lambda2+1) u^2 + (lambda2-1)^2) X^2 + 16 lambda1 lambda2 u^4 X.
# (I)  the identity holds in k(x1, x2, t) (only t^2 = f2(x2)/f1(x1) enters); NEGCTRL: middle sign flipped.
# (II) degree: the fibre of (u, X, Y) at a point (x1, x2, t) has length 1 (after saturating the denominators x1 x2 t) at random points and random lambda,
#      so k(u, X, Y) = k(x1, x2, t): the map is birational and KS(lambda1, lambda2)/k(u) IS the generic fibre of u : Km -> P^1 (no isogeny, no twist hidden).
# This closes the residue of hypothesis (H-KS) of ledger/KUMMER_R16.md (E-R17-5, Q52). Anchor prefix EN-R17-KS21.
from sage.all import *
R = PolynomialRing(QQ, ['l1', 'l2', 'x1', 'x2']); l1, l2, x1, x2 = R.gens(); F = R.fraction_field()
f1 = x1*(x1-1)*(x1-l1); f2 = x2*(x2-1)*(x2-l2)
t2 = f2/f1
X = 4*t2*x1^3/x2
Y = 4*t2*x1^3*(t2*x1*(x1^2-l1) + x2*(x2^2-l2))/x2^3
u2 = t2*x1^2/x2^2
A = (l1-1)^2*u2^2 - 2*(l1+1)*(l2+1)*u2 + (l2-1)^2
B = 16*l1*l2*u2^2
idok = (Y^2 - (X^3 + A*X^2 + B*X) == 0)
print("EN-R17-KS21 (I) identity Y^2 == X^3 + A X^2 + B X in k(x1,x2,t) with t^2 = f2/f1: %s" % idok)
An = (l1-1)^2*u2^2 + 2*(l1+1)*(l2+1)*u2 + (l2-1)^2
print("EN-R17-KS21 (I) NEGCTRL middle sign of A flipped, identity holds (expect False): %s" % (Y^2 - (X^3 + An*X^2 + B*X) == 0))
degs = []
for (lam1, lam2, p1, p2) in [(QQ(3)/7, QQ(-5)/11, QQ(2)/3, QQ(9)/5), (QQ(-4)/9, QQ(13)/5, QQ(7)/2, QQ(-3)/4), (QQ(11)/3, QQ(2)/7, QQ(-5)/6, QQ(8)/3)]:
    g1 = p1*(p1-1)*(p1-lam1); g2 = p2*(p2-1)*(p2-lam2)
    Kf = NumberField(polygen(QQ)^2 - g2/g1, 's'); s = Kf.gen()
    S = PolynomialRing(Kf, ['a1', 'a2', 'tt'], order='lex'); a1, a2, tt = S.gens()
    u0 = s*p1/p2; X0 = 4*s^2*p1^3/p2; Y0 = 4*s^2*p1^3*(s^2*p1*(p1^2-lam1) + p2*(p2^2-lam2))/p2^3
    h1 = a1*(a1-1)*(a1-lam1); h2 = a2*(a2-1)*(a2-lam2)
    I = S.ideal([tt^2*h1 - h2, u0*a2 - tt*a1, X0*a2 - 4*tt^2*a1^3, Y0*a2^3 - 4*tt^2*a1^3*(tt^2*a1*(a1^2-lam1) + a2*(a2^2-lam2))])
    J = I.saturation(S.ideal(a1*a2*tt))[0]
    dim = J.dimension(); n = J.vector_space_dimension(); G = J.groebner_basis()
    back = (a1 - p1 in J) and (a2 - p2 in J) and (tt - s in J)
    print("EN-R17-KS21 (II) lambda = (%s, %s), point (x1,x2) = (%s, %s): saturated fibre dim %d, length %s, Groebner basis %s, recovers the point: %s" % (lam1, lam2, p1, p2, dim, n, G, back))
    degs.append((dim, n, back))
print("EN-R17-KS21 (II) VERDICT: all three fibres have dimension 0 and length 1 and recover the point (k(u,X,Y) = k(x1,x2,t), degree 1): %s" % all(d == 0 and n == 1 and b for (d, n, b) in degs))
print("EN-R17-KS21 OVERALL: %s" % (idok and all(d == 0 and n == 1 and b for (d, n, b) in degs)))
print("EN-R17-KS21 DONE")
