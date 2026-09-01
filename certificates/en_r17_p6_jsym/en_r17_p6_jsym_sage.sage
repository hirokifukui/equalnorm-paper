import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r17_p6_jsym_sage.sage -- r17 (2026-08-27), Sage 10.8 on logos: P6 items 69-74 (GPT R16). j(al) + j(be) and j(al) j(be) for al, be the roots of
# q_lambda(z) = l1^2 z^2 - (l1^2 + l2^2 - l0^2) z + l2^2, reduced to the elementary symmetric functions s = al + be, p = al be by Groebner reduction, then to lambda.
# Closed forms, weight symmetry, and the factorisation of (j1 - j2)^2 (the diagonal locus j1 = j2 in weight space). Anchor prefix EN-R17-P6JS.
from sage.all import *
R = PolynomialRing(QQ, ['l0', 'l1', 'l2']); l0, l1, l2 = R.gens(); F = R.fraction_field()
z = polygen(F, 'z')
q = l1^2*z^2 - (l1^2+l2^2-l0^2)*z + l2^2
s = (l1^2+l2^2-l0^2)/l1^2; p = l2^2/l1^2
Q = PolynomialRing(F, ['a', 'b']); a, b = Q.gens()
def j(t): return 256*(t^2-t+1)^3/(t^2*(t-1)^2)
ja = j(a); jb = j(b)
T = PolynomialRing(F, ['A', 'B', 'SS', 'PP'], order='lex'); A, B, SS, PP = T.gens()
I = T.ideal([A+B-SS, A*B-PP])
def to_sp(pol):
    g = I.reduce(pol(A, B)); assert g.degree(A) == 0 and g.degree(B) == 0, g
    return g.subs({SS: s, PP: p})
def reduce_sym(expr): return F(to_sp(expr.numerator())) / F(to_sp(expr.denominator()))
jsum = reduce_sym(ja + jb); jprod = reduce_sym(ja*jb)
expS = 256*(l0^8*l1^4 - 2*l0^6*l1^6 + l0^4*l1^8 - l0^6*l1^4*l2^2 - l0^4*l1^6*l2^2 + l0^8*l2^4 - l0^6*l1^2*l2^4 + 6*l0^4*l1^4*l2^4 - l0^2*l1^6*l2^4 + l1^8*l2^4 - 2*l0^6*l2^6 - l0^4*l1^2*l2^6 - l0^2*l1^4*l2^6 - 2*l1^6*l2^6 + l0^4*l2^8 + l1^4*l2^8) / (l0^4*l1^4*l2^4)
expP = 65536*(l0^4 - l0^2*l1^2 + l1^4 - l0^2*l2^2 - l1^2*l2^2 + l2^4)^3 / (l0^4*l1^4*l2^4)
print("EN-R17-P6JS j1+j2 equals the closed form: %s ; j1*j2 = 65536 (l0^4+l1^4+l2^4 - l0^2 l1^2 - l0^2 l2^2 - l1^2 l2^2)^3 / (l0 l1 l2)^4: %s" % (jsum == expS, jprod == expP))
wall = prod(l0+e1*l1+e2*l2 for e1 in (1, -1) for e2 in (1, -1))
print("EN-R17-P6JS disc q_lambda == wall product D_lambda: %s" % (q.discriminant() == wall))
D2 = jsum^2 - 4*jprod
hid = l0^2*l1^2 + l0^2*l2^2 + l1^2*l2^2
pairs = (l0-l1)*(l0+l1)*(l1-l2)*(l1+l2)*(l0-l2)*(l0+l2)
print("EN-R17-P6JS (j1-j2)^2 = 65536 * (wall product) * prod_{i<j}(l_i^2 - l_j^2)^2 * (l0^2 l1^2 + l0^2 l2^2 + l1^2 l2^2)^2 / (l0 l1 l2)^8: %s" % (D2 == 65536*wall*pairs^2*hid^2/(l0^4*l1^4*l2^4)^2))
print("EN-R17-P6JS (j1-j2)^2 numerator factorisation: %s" % factor(D2.numerator()))
sym = all(jsum == jsum.subs(d) and jprod == jprod.subs(d) for d in [{l0: l1, l1: l0}, {l1: l2, l2: l1}, {l0: -l0}, {l1: -l1}, {l2: -l2}])
print("EN-R17-P6JS full S3 x (Z/2)^3 weight symmetry of j1+j2 and j1*j2: %s" % sym)
print("EN-R17-P6JS NEGCTRL: (j1-j2)^2 with the hidden quartic replaced by l0^2 l1^2 + l0^2 l2^2 - l1^2 l2^2 (expect False): %s" % (D2 == 65536*wall*pairs^2*(l0^2*l1^2 + l0^2*l2^2 - l1^2*l2^2)^2/(l0^4*l1^4*l2^4)^2))
def ev(e, v): return e.subs({l0: v[0], l1: v[1], l2: v[2]})
print("EN-R17-P6JS specialisations: (1,1,1) j1+j2 = %s, j1 j2 = %s ; wall (1,2,3) = (2*21952/9, (21952/9)^2): %s ; pair (3,1,1) = (2*2^17/9, (2^17/9)^2): %s ; (1,3,7): j1+j2 = %s, j1 j2 = %s" % (ev(jsum,(1,1,1)), ev(jprod,(1,1,1)), ev(jsum,(1,2,3)) == 2*21952/9 and ev(jprod,(1,2,3)) == (QQ(21952)/9)^2, ev(jsum,(3,1,1)) == 2*2^17/9 and ev(jprod,(3,1,1)) == (QQ(2^17)/9)^2, ev(jsum,(1,3,7)), ev(jprod,(1,3,7))))
print("EN-R17-P6JS DONE")
