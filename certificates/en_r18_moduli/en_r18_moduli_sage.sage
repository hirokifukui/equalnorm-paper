import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r18_moduli_sage.sage -- r18 (2026-08-27), Sage 10.8 on logos: second leg of en_r18_moduli_v2.m (Theorems M1/M2/M3, GPT R17 items 23-56).
# Independent implementation: (M) [w0:w1:w2] = [(1-al)(1-be) : 1 : al be]; coefficient map and inverse; S3 equivariance table; six graphs -> divisors;
# (j1-j2)^2 and j1 j2 in w; j non-constant on each diagonal divisor (lines by substitution, conic by a Q(i)-parametrisation, walls by t);
# denominators of the K4 identity (specialisation). Anchor EN-R18-MS.
from sage.all import *
y = polygen(QQ, 'y'); K = NumberField(y^2 + 1, 'i'); i = K.gen()
Rab = PolynomialRing(K, ['al', 'be']); al, be = Rab.gens(); Fab = Rab.fraction_field(); al = Fab(al); be = Fab(be)
def Mw(a, b): return [(1-a)*(1-b), Fab(1), a*b]
def projeq(u, v): return u[0]*v[1] == u[1]*v[0] and u[0]*v[2] == u[2]*v[0] and u[1]*v[2] == u[2]*v[1]
w = Mw(al, be); w0, w1, w2 = w
A, B, C = w1, w0 - w1 - w2, w2
print("EN-R18-MS M1 coefficient map [w1 : w0-w1-w2 : w2] = [1 : -(al+be) : al be]: %s ; inverse [A+B+C : A : C] = w: %s" % (A == 1 and B == -(al+be) and C == al*be, A+B+C == w0 and A == w1 and C == w2))
Pz = PolynomialRing(Fab, 'z'); z = Pz.gen()
print("EN-R18-MS M1 w1 z^2 + (w0-w1-w2) z + w2 = w1 (z-al)(z-be): %s ; disc = w1^2 (al-be)^2: %s" % (w1*z^2 + (w0-w1-w2)*z + w2 == w1*(z-al)*(z-be), (w0-w1-w2)^2 - 4*w1*w2 == w1^2*(al-be)^2))
Rl = PolynomialRing(K, ['l0', 'l1', 'l2']); l0, l1, l2 = Rl.gens()
D = prod(l0 + e1*l1 + e2*l2 for e1 in (1, -1) for e2 in (1, -1))
print("EN-R18-MS M1 (w0-w1-w2)^2 - 4 w1 w2 = D_lambda under w_i = l_i^2: %s" % ((l0^2-l1^2-l2^2)^2 - 4*l1^2*l2^2 == D))
# M2
tab = [("(w0 w2)", [w2, w1, w0], Mw(1-al, 1-be), "t -> 1-t"), ("(w1 w2)", [w0, w2, w1], Mw(1/al, 1/be), "t -> 1/t"), ("(w0 w1)", [w1, w0, w2], Mw(al/(al-1), be/(be-1)), "t -> t/(t-1)"),
       ("[w0:w1:w2]->[w1:w2:w0]", [w1, w2, w0], Mw((al-1)/al, (be-1)/be), "t -> (t-1)/t"), ("[w0:w1:w2]->[w2:w0:w1]", [w2, w0, w1], Mw(1/(1-al), 1/(1-be)), "t -> 1/(1-t)")]
ok2 = True
for nm, perm, img, anh in tab:
    r = projeq(perm, img); ok2 = ok2 and r
    print("EN-R18-MS M2 %s <-> %s: %s" % (nm, anh, r))
print("EN-R18-MS M2 VERDICT: all five permutation/anharmonic correspondences hold: %s" % ok2)
# M3 six graphs
Ra = PolynomialRing(K, 'a'); a = Ra.fraction_field()(Ra.gen()); Fa = a.parent()
def Mw1(s, t): return [(1-s)*(1-t), Fa(1), s*t]
sig = [(a, "disc"), (1-a, "w0=w2"), (1/a, "w1=w2"), (a/(a-1), "w0=w1"), (1/(1-a), "conic"), ((a-1)/a, "conic")]
ok3 = True
for s_, loc in sig:
    v0, v1, v2 = Mw1(a, s_)
    vals = {"disc": (v0-v1-v2)^2 - 4*v1*v2, "w0=w2": v0 - v2, "w1=w2": v1 - v2, "w0=w1": v0 - v1, "conic": v0*v1 + v0*v2 + v1*v2}
    zero = [k for k in vals if vals[k] == 0]
    r = (zero == [loc]); ok3 = ok3 and r
    print("EN-R18-MS M3 graph be = %s lies exactly on %s (expected %s): %s" % (s_, zero, loc, r))
jj = lambda t: 256*(t^2-t+1)^3/(t^2*(t-1)^2)
lhs = (jj(al) - jj(be))^2
rhs = 2^16 * ((w0-w1-w2)^2 - 4*w1*w2) * (w0-w1)^2*(w0-w2)^2*(w1-w2)^2 * (w0*w1+w0*w2+w1*w2)^2 / (w0*w1*w2)^4
print("EN-R18-MS M3 (j(al)-j(be))^2 = 2^16 disc prod(w_i-w_j)^2 (sum w_i w_j)^2 / (w0w1w2)^4 under (M): %s ; j(al) j(be) = 2^16 (sum w_i^2 - sum w_i w_j)^3/(w0w1w2)^2: %s" % (lhs == rhs, jj(al)*jj(be) == 2^16*(w0^2+w1^2+w2^2-w0*w1-w0*w2-w1*w2)^3/(w0*w1*w2)^2))
print("EN-R18-MS M3 VERDICT six graphs: %s" % ok3)
# j1 + j2 as a rational function of w: from (M) normalised w1 = 1, e1 = al + be = 1 + e2 - w0, e2 = w2 (with w1 = 1)
Rw = PolynomialRing(K, ['x0', 'x1', 'x2']); x0, x1, x2 = Rw.gens(); Fw = Rw.fraction_field(); x0 = Fw(x0); x1 = Fw(x1); x2 = Fw(x2)
e2 = x2/x1; e1 = 1 + e2 - x0/x1
# power sums of j over the roots of z^2 - e1 z + e2, via the explicit symmetric reduction: j(t) = 256 (t^2-t+1)^3/(t^2 (t-1)^2)
# j(al)+j(be) = 256 [ N(al) (be^2 (be-1)^2) + N(be) (al^2 (al-1)^2) ] / (e2^2 (e2 - e1 + 1)^2), N(t) = (t^2-t+1)^3. Compute with a symbolic quadratic extension.
Pq = PolynomialRing(Fw, 'q'); q = Pq.gen()
Qe = Pq.quotient(q^2 - e1*q + e2, 'r'); r = Qe.gen()
jr = 256*(r^2 - r + 1)^3 * ((r^2*(r-1)^2)^-1 if False else 1)   # placeholder, replaced below
# inverses in the quotient ring: use the norm trick for the denominators
def qinv(elt):
    c = elt.lift().list() + [Fw(0)]*2; p, qq = c[0], c[1]      # elt = p + qq r, with r^2 = e1 r - e2
    conj = p + qq*(e1 - r)                                       # conjugate
    n = (elt*conj).lift().list() + [Fw(0)]*2
    assert n[1] == 0
    return conj * (1/n[0])
den_r = r^2*(r-1)^2; jr = 256*(r^2 - r + 1)^3 * qinv(den_r)
s_ = e1 - r; den_s = s_^2*(s_-1)^2; js = 256*(s_^2 - s_ + 1)^3 * qinv(den_s)
S2 = (jr + js).lift().list() + [Fw(0)]*2; P2 = (jr*js).lift().list() + [Fw(0)]*2
print("EN-R18-MS M3 j1+j2, j1 j2 rational in w (no r-component): %s ; j1 j2 in w agrees with K3(b): %s" % (S2[1] == 0 and P2[1] == 0, P2[0] == 2^16*(x0^2+x1^2+x2^2-x0*x1-x0*x2-x1*x2)^3/(x0*x1*x2)^2))
jsumw = S2[0]
Rs = PolynomialRing(K, 's'); s = Rs.fraction_field()(Rs.gen()); Fs = s.parent()
def ev(f, pt): return Fs(f.numerator()(*pt)) / Fs(f.denominator()(*pt))
jl12 = ev(jsumw, [s, Fs(1), Fs(1)])/2; jl02 = ev(jsumw, [s, Fs(1), s])/2; jl01 = ev(jsumw, [Fs(1), Fs(1), s])/2
nonconst = lambda f: f.numerator().degree() > 0 or f.denominator().degree() > 0
print("EN-R18-MS M3 j on line w1=w2 non-constant: %s (j = %s ; j(9,1,1) = 2^17/9: %s ; j(1,1,1) = 0: %s) ; w0=w2: %s ; w0=w1: %s" % (nonconst(jl12), jl12, jl12(s=9) == 2^17/9, jl12(s=1) == 0, nonconst(jl02), nonconst(jl01)))
# conic parametrisation through (1, i, -(1+i)/2) along (0,1,s)
p0 = [K(1), i, -(1+i)/2]
Pu = PolynomialRing(Fs, 'u'); u = Pu.gen()
wl = [Pu(p0[0]), p0[1] + u, p0[2] + s*u]
cq = wl[0]*wl[1] + wl[0]*wl[2] + wl[1]*wl[2]
cq1 = cq // u
assert cq == u*cq1 and cq1.degree() == 1
u1 = -cq1[0]/cq1[1]
wc = [f(u1) for f in wl]
print("EN-R18-MS M3 conic point and parametrisation: on the conic: %s" % (wc[0]*wc[1] + wc[0]*wc[2] + wc[1]*wc[2] == 0))
jc = ev(jsumw, wc)/2
print("EN-R18-MS M3 j on the conic non-constant: %s ; degree in the parameter: %d" % (nonconst(jc), max(jc.numerator().degree(), jc.denominator().degree())))
jw = ev(jsumw, [(1-s)^2, Fs(1), s^2])/2
print("EN-R18-MS M3 on the discriminant conic (al = be = t): j = j(t): %s ; j(t = 3/2) = 21952/9: %s" % (jw == jj(s), jw(s=3/2) == 21952/9))
# K4 identity denominators (specialisation), reusing the r18 construction
Rp = PolynomialRing(K, ['l0', 'l1', 'l2', 'x']); L0, L1, L2, X_ = Rp.gens(); F = Rp.fraction_field()
L0 = F(L0); L1 = F(L1); L2 = F(L2); X_ = F(X_)
DD = prod(L0 + e1*L1 + e2*L2 for e1 in (1, -1) for e2 in (1, -1))
Rt = PolynomialRing(F, 't'); t = Rt.gen()
P = L0*X_*(1+t^2) + L1*t*(1+X_^2); Qb = L2*(1+X_^2)*(1+t^2)
qq = (Qb + 2*P)*(Qb - 2*P)
cs = qq.list() + [F(0)]*(5 - len(qq.list())); a0, a1, a2, a3, a4 = cs
I = 12*a4*a0 - 3*a3*a1 + a2^2; J = 72*a4*a2*a0 + 9*a3*a2*a1 - 27*a4*a1^2 - 27*a0*a3^2 - 2*a2^3
RX = PolynomialRing(F, 'XX'); XX = RX.gen()
cub = XX^3 - 27*I*XX - 27*J
den = lcm([c.denominator() for c in cub.list()])
cubZ = PolynomialRing(Rp, 'XX')([(c*den).numerator() for c in cub.list()])
lin = [ff for (ff, e) in cubZ.factor() if ff.degree() == 1]
xi = -F(lin[0][0])/F(lin[0][1]); aa = 3*xi; bb = 3*xi^2 - 27*I
class Q2:
    def __init__(self, p, q=None): self.p = F(p); self.q = F(0) if q is None else F(q)
    def __add__(self, o): o = Q2c(o); return Q2(self.p + o.p, self.q + o.q)
    def __radd__(self, o): return self.__add__(o)
    def __sub__(self, o): o = Q2c(o); return Q2(self.p - o.p, self.q - o.q)
    def __rsub__(self, o): return Q2c(o).__sub__(self)
    def __mul__(self, o): o = Q2c(o); return Q2(self.p*o.p + self.q*o.q*DD, self.p*o.q + self.q*o.p)
    def __rmul__(self, o): return self.__mul__(o)
    def inv(self):
        n = self.p^2 - self.q^2*DD; return Q2(self.p/n, -self.q/n)
    def __truediv__(self, o): return self * Q2c(o).inv()
    def __pow__(self, n):
        rr = Q2(1); b = self
        for _ in range(n): rr = rr*b
        return rr
    def __eq__(self, o): o = Q2c(o); return self.p == o.p and self.q == o.q
def Q2c(o): return o if isinstance(o, Q2) else Q2(o)
sq = Q2(0, 1); S = (L1^2 + L2^2 - L0^2)/L1^2
alq = (Q2(S) + sq*(1/L1^2)) * F(1/2); beq = (Q2(S) - sq*(1/L1^2)) * F(1/2)
iq = Q2(F(i)); xq = Q2(X_); one = Q2(1)
c = iq * Q2(L1/L0) * (one - beq); uu = c * (xq - iq) / (xq + iq)
AA = (alq - one)^2 * uu^4 - (alq + one)*(beq + one)*uu^2*F(2) + (beq - one)^2; BB = alq*beq*uu^4*F(16)
mm = (iq * Q2(L1^2/L0) * (one - alq) * (xq + iq)^2) * F(3)
print("EN-R18-MS K4 identity a = m^2 A, b = m^4 B: %s" % ((Q2(aa) == mm^2*AA) and (Q2(bb) == mm^4*BB)))
facs = set()
for e in [aa, bb, alq.p, alq.q, uu.p, uu.q, AA.p, AA.q, BB.p, BB.q, mm.p, mm.q]:
    if e != 0:
        for (g, m_) in F(e).denominator().factor(): facs.add(g)
facs = sorted(str(g) for g in facs)
print("EN-R18-MS K4 identity: irreducible denominator factors of xi, a, b, al, u, A, B, m: %s" % facs)
divs = [("w0=w1", L0.numerator()^2 - L1.numerator()^2), ("w0=w2", L0.numerator()^2 - L2.numerator()^2), ("w1=w2", L1.numerator()^2 - L2.numerator()^2), ("conic", (L0^2*L1^2 + L0^2*L2^2 + L1^2*L2^2).numerator()), ("walls (D)", DD.numerator())]
allg = [Rp(g) for g in facs]
for nm, dv in divs:
    bad = [g for g in allg if (dv % g == 0) or (g % dv == 0)]
    print("EN-R18-MS K4 identity specialises to %s (no denominator factor shares a component): %s" % (nm, len(bad) == 0))
print("EN-R18-MS DONE")
