import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r17_k4_symbolic_sage.sage -- r17 (2026-08-27), Sage 10.8 on logos: second leg of en_r17_k4_symbolic (K4 at the generic weight, GPT R16 items 55-68).
# Independent implementation: F = Q(i)(m1, m2, x) (l0 = 1); Theorem D1 model Y^2 = X^3 - 27 I X - 27 J with I, J the invariants of the binary quartic q(t; x);
# T2 root xi by factoring the cubic over F (Singular); 2-torsion form a = 3 xi, b = 3 xi^2 - 27 I. The quadratic extension F(sqrt D) is implemented BY HAND as pairs
# (p, q) = p + q sqrt(D) with D the wall product (class Q2 below; inverse via the norm). KS(al, be) with al, be = (S +- sqrt(D)/m1^2)/2, c = i m1 (1 - be),
# u = c (x - i)/(x + i); m from the closed form m = 3 i m1^2 (1 - al)(x + i)^2 (read off the Magma leg; here it is VERIFIED, not searched):
# checks b/a^2 = B/A^2, a = m^2 A, b = m^4 B, and KS->our / our->KS by substitution; both orderings; planted controls c -> 2c and m -> 2m. Anchor EN-R17-K4SS.
from sage.all import *
y = polygen(QQ, 'y'); K = NumberField(y^2 + 1, 'i'); i = K.gen()
Rp = PolynomialRing(K, ['m1', 'm2', 'x']); m1, m2, x = Rp.gens(); F = Rp.fraction_field()
l0 = F(1); l1 = F(m1); l2 = F(m2)
D = prod(l0 + e1*l1 + e2*l2 for e1 in (1, -1) for e2 in (1, -1))
class Q2:
    def __init__(self, p, q=None): self.p = F(p); self.q = F(0) if q is None else F(q)
    def __add__(self, o): o = Q2c(o); return Q2(self.p + o.p, self.q + o.q)
    def __radd__(self, o): return self.__add__(o)
    def __sub__(self, o): o = Q2c(o); return Q2(self.p - o.p, self.q - o.q)
    def __rsub__(self, o): return Q2c(o).__sub__(self)
    def __neg__(self): return Q2(-self.p, -self.q)
    def __mul__(self, o): o = Q2c(o); return Q2(self.p*o.p + self.q*o.q*D, self.p*o.q + self.q*o.p)
    def __rmul__(self, o): return self.__mul__(o)
    def inv(self):
        n = self.p^2 - self.q^2*D; assert n != 0
        return Q2(self.p/n, -self.q/n)
    def __truediv__(self, o): return self * Q2c(o).inv()
    def __rtruediv__(self, o): return Q2c(o) * self.inv()
    def __pow__(self, n):
        r = Q2(1); b = self
        for _ in range(n): r = r*b
        return r
    def __eq__(self, o): o = Q2c(o); return self.p == o.p and self.q == o.q
    def __ne__(self, o): return not self.__eq__(o)
def Q2c(o): return o if isinstance(o, Q2) else Q2(o)
s = Q2(0, 1)   # sqrt(D)
print("EN-R17-K4SS sqrt(D)^2 == D in the hand-made quadratic extension: %s" % (s*s == Q2(D)))
# quartic and the Theorem D1 model
Rt = PolynomialRing(F, 't'); t = Rt.gen()
P = l0*x*(1+t^2) + l1*t*(1+x^2); Qb = l2*(1+x^2)*(1+t^2)
q = (Qb + 2*P)*(Qb - 2*P)
cs = q.list() + [F(0)]*(5 - len(q.list()))
a0, a1, a2, a3, a4 = cs
I = 12*a4*a0 - 3*a3*a1 + a2^2
J = 72*a4*a2*a0 + 9*a3*a2*a1 - 27*a4*a1^2 - 27*a0*a3^2 - 2*a2^3
RX = PolynomialRing(F, 'XX'); XX = RX.gen()
cub = XX^3 - 27*I*XX - 27*J
# factor over F by clearing denominators
den = lcm([c.denominator() for c in cub.list()])
cubZ = PolynomialRing(Rp, 'XX')( [ (c*den).numerator() for c in cub.list() ] )
fac = cubZ.factor()
lin = [ff for (ff, e) in fac if ff.degree() == 1]
print("EN-R17-K4SS cubic X^3 - 27 I X - 27 J over Q(i)(m1,m2,x): factor degrees %s ; exactly one linear factor (T2): %s" % (sorted(ff.degree() for (ff, e) in fac), len(lin) == 1))
xi = -F(lin[0][0])/F(lin[0][1])
assert xi^3 - 27*I*xi - 27*J == 0
aa = 3*xi; bb = 3*xi^2 - 27*I
print("EN-R17-K4SS 2-torsion form: xi is a root: True ; j preserved: %s" % ((256*(aa^2 - 3*bb)^3/(bb^2*(aa^2 - 4*bb))) == (6912*I^3/(4*I^3 - J^2))))
S = (l1^2 + l2^2 - l0^2)/l1^2
print("EN-R17-K4SS disc q_lambda == D: %s" % ((l1^2 + l2^2 - l0^2)^2 - 4*l1^2*l2^2 == D))
roots = [ (Q2(S) + s/l1^2) * F(1/2), (Q2(S) - s/l1^2) * F(1/2) ]
print("EN-R17-K4SS both roots satisfy q_lambda: %s" % all( Q2(l1^2)*r*r - Q2(l1^2+l2^2-l0^2)*r + Q2(l2^2) == Q2(0) for r in roots ))
iq = Q2(F(i)); xq = Q2(F(x)); one = Q2(1)
nok = 0; nctl = 0
for ordr in ((0, 1), (1, 0)):
    al = roots[ordr[0]]; be = roots[ordr[1]]
    for scale, mscale in ((1, 1), (2, 1), (1, 2)):
        c = (iq * Q2(l1/l0) * (one - be)) * F(scale)
        uu = c * (xq - iq) / (xq + iq)
        A = (al - one)^2 * uu^4 - (al + one)*(be + one)*uu^2*F(2) + (be - one)^2
        B = al*be*uu^4*F(16)
        aq = Q2(aa); bq = Q2(bb)
        inv = (bq / (aq*aq) == B / (A*A))
        m = (iq * Q2(l1/l0)^2 * (one - al) * (xq + iq)^2) * F(3*mscale)
        e1 = (aq == m^2 * A); e2 = (bq == m^4 * B)
        # substitution: Fo(m^2 X, m^3 Y) = m^6 Fk(X, Y) as polynomials in X, Y over Q2 -- compare coefficientwise
        # Fo(m^2X, m^3Y) = m^6 Y^2 - m^2 X (m^4 X^2 + a m^2 X + b) = m^6 Y^2 - m^6 X^3 - a m^4 X^2 - b m^2 X ; m^6 Fk = m^6 Y^2 - m^6 X^3 - m^6 A X^2 - m^6 B X
        fwd = (aq * m^4 == m^6 * A) and (bq * m^2 == m^6 * B)
        # Fk(X/m^2, Y/m^3) = Y^2/m^6 - X^3/m^6 - A X^2/m^4 - B X/m^2 ; Fo/m^6 = Y^2/m^6 - X^3/m^6 - a X^2/m^6 - b X/m^6
        bwd = (A / m^4 == aq / m^6) and (B / m^2 == bq / m^6)
        tag = "scale c x%d, m x%d" % (scale, mscale)
        print("EN-R17-K4SS ordering %s %s: invariant b/a^2 = B/A^2: %s ; a = m^2 A: %s ; b = m^4 B: %s ; KS->our by substitution: %s ; our->KS by substitution: %s" % (ordr, tag, inv, e1, e2, fwd, bwd))
        if scale == 1 and mscale == 1 and inv and e1 and e2 and fwd and bwd: nok += 1
        if (scale, mscale) != (1, 1) and inv and e1 and e2 and fwd and bwd: nctl += 1
print("EN-R17-K4SS VERDICT: generic weight, both orderings, with the closed-form m = 3 i (l1/l0)^2 (1 - al)(x + i)^2: invariant, a = m^2 A, b = m^4 B, both directions: %s ; planted controls (c -> 2c, m -> 2m) pass %d (expect 0)" % (nok == 2, nctl))
print("EN-R17-K4SS DONE")
