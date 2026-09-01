import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r18_m2_degree_sage_pts.sage -- r18 (2026-08-27), Sage 10.8 on logos: second leg of en_r18_m2_degree_v2.m at three random rational (s1, s2)
# (exact arithmetic over QQ; the Magma leg is at the generic point). Fibre of [w] -> (j1+j2, j1 j2) in the chart w1 = 1, saturated: length, reducedness, S3-freeness. Anchor EN-R18-M2DP.
from sage.all import *
P = PolynomialRing(QQ, ['x0', 'x2'], order='lex'); x0, x2 = P.gens(); FP = P.fraction_field()
e2 = FP(x2); e1 = FP(1 + x2 - x0)
Pq = PolynomialRing(FP, 'q'); q = Pq.gen()
Qe = Pq.quotient(q^2 - e1*q + e2, 'r'); r = Qe.gen()
def qinv(elt):
    c = elt.lift().list() + [FP(0)]*2; p, qq = c[0], c[1]
    conj = p + qq*(e1 - r); n = (elt*conj).lift().list() + [FP(0)]*2
    assert n[1] == 0
    return conj * (1/n[0])
jr = 256*(r^2 - r + 1)^3 * qinv(r^2*(r-1)^2); sr = e1 - r; js = 256*(sr^2 - sr + 1)^3 * qinv(sr^2*(sr-1)^2)
S2 = (jr + js).lift().list() + [FP(0)]*2; P2 = (jr*js).lift().list() + [FP(0)]*2
print("EN-R18-M2DP j1+j2, j1 j2 rational in (x0, x2): %s" % (S2[1] == 0 and P2[1] == 0))
jsum = S2[0]; jprod = P2[0]
nn = P(jsum.numerator()); dn = P(jsum.denominator()); np_ = P(jprod.numerator()); dp = P(jprod.denominator())
res = []
for (s1, s2) in [(QQ(1234567)/89, QQ(-98765)/43), (QQ(31415926)/271, QQ(2718281)/113), (QQ(-7777777)/1009, QQ(5555555)/2003)]:
    I = P.ideal([nn - s1*dn, np_ - s2*dp])
    J = I.saturation(P.ideal(x0*x2*dn*dp))[0]
    dim = J.dimension(); n = J.vector_space_dimension(); red = (J.radical() == J)
    free = all((J + P.ideal([fx])).dimension() < 0 for fx in [x0 - x2, x2 - 1, x0 - 1])
    print("EN-R18-M2DP (s1, s2) = (%s, %s): fibre dim %d, length %d, reduced %s, misses the transposition fixed loci %s" % (s1, s2, dim, n, red, free))
    res.append(dim == 0 and n == 36 and red and free)
print("EN-R18-M2DP VERDICT: at three rational points, fibre of length 36, reduced, S3 free (degree 36 / 6): %s" % all(res))
print("EN-R18-M2DP DONE")
