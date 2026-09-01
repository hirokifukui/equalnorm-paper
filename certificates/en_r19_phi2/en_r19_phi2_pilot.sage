
# en_r19_phi2_pilot — Phi_2 Hecke-divisor kill test (GPT R18 Q68, items 57-63). One round; STOP rule item 63.
import sys
sys.stdout.reconfigure(line_buffering=True)
print("EN-R19-PHI2 START")

# ---- step 0: Phi_2, with fidelity checks (do not trust memory: verify numerically + symmetry) ----
R2.<X,Y> = PolynomialRing(QQ)
Phi2 = (X^3 + Y^3 - X^2*Y^2 + 1488*(X^2*Y + X*Y^2) - 162000*(X^2 + Y^2)
        + 40773375*X*Y + 8748000000*(X + Y) - 157464000000000)
try:
    from sage.modular.modpoly import classical_modular_polynomial
    Phi2_db = classical_modular_polynomial(2)
    Phi2_db = R2(Phi2_db)
    print("PHI2 SOURCE: sage builtin; matches hardcode:", Phi2_db == Phi2)
    Phi2 = Phi2_db
except Exception as e:
    print("PHI2 SOURCE: hardcode (builtin unavailable: %s)" % type(e).__name__)
print("PHI2 SYMMETRY Phi2(X,Y)==Phi2(Y,X):", Phi2 == Phi2(Y,X))
CF = ComplexField(200)
tau = CF(0.1234567, 1.7654321)
qq1 = exp(2*CF.pi()*CF(0,1)*tau); qq2 = exp(2*CF.pi()*CF(0,1)*(2*tau))
def jq(q, N=40):
    E4 = 1 + 240*sum(n^3*q^n/(1-q^n) for n in range(1, N))
    dl = q*prod((1-q^n)^24 for n in range(1, N))
    return E4^3/dl
j1n, j2n = jq(qq1), jq(qq2)
val = Phi2(j1n, j2n)
scale = max(abs(j1n), abs(j2n))^4
print("PHI2 NUMERIC FIDELITY |Phi2(j(t),j(2t))|/scale < 1e-30:", abs(val)/scale < 1e-30)

# ---- step 1: j1+j2, j1*j2 as rational functions on the chart w1 = 1 ----
K.<w0,w2> = PolynomialRing(QQ)
F = Frac(K)
# q_w(z) = w1 z^2 + (w0 - w1 - w2) z + w2, chart w1 = 1
e1 = F(1 + w2 - w0)      # alpha + beta
e2 = F(w2)               # alpha * beta
L.<a> = F[]
Lq = L.quotient(a^2 - e1*a + e2)   # alpha = a, beta = e1 - a
al = Lq.gen(); be = Lq(e1) - al
def jt(t):
    return 256*(t^2 - t + 1)^3 / (t^2*(t - 1)^2)
# careful: t lives in the quotient ring; denominators t^2 (t-1)^2 must be inverted.
# work with numerator/denominator separately: j(t) = N(t)/D(t)
def NT(t): return 256*(t^2 - t + 1)^3
def DT(t): return t^2*(t - 1)^2
Na, Da = NT(al), DT(al)
Nb, Db = NT(be), DT(be)
# j1 + j2 = (Na*Db + Nb*Da)/(Da*Db);  j1*j2 = Na*Nb/(Da*Db)
num_s = Na*Db + Nb*Da
num_p = Na*Nb
den   = Da*Db
def toF(x):
    xl = x.lift()
    assert xl.degree() <= 0 or xl[1] == 0, "not symmetric: %s" % xl
    return F(xl[0])
S1 = toF(num_s); P1 = toF(num_p); DD = toF(den)
j_sum  = S1/DD
j_prod = P1/DD
# fidelity against Prop. K3(b): (j1-j2)^2 = j_sum^2 - 4 j_prod should equal 2^16 * disc * prod(wi-wj)^2 * (sum wiwj)^2 / (w0*w1*w2)^4 at w1=1
disc = e1^2 - 4*e2          # (alpha-beta)^2 = disc of q at w1=1 -> equals D_w / w1^2; wall product in w: disc(q_w) = (w0-w1-w2)^2 - 4 w1 w2
Dw = (w0 - 1 - w2)^2 - 4*w2
lhs = j_sum^2 - 4*j_prod
rhs = F(2^16) * F(Dw) * F((w0-1)^2*(w0-w2)^2*(1-w2)^2) * F((w0 + w0*w2 + w2)^2) / F((w0*w2)^4)
print("K3(b) FIDELITY (j1-j2)^2 formula on the chart:", lhs == rhs)

# ---- step 2: Phi_2(j1, j2), clear denominators, factor ----
val2 = Phi2(j_sum, j_prod)   # WRONG on purpose? no -- Phi2 is a polynomial in X,Y, we need Phi2(j1,j2), symmetric.
# Phi2(j1,j2) is symmetric in (j1,j2) so it is a polynomial in (j1+j2, j1*j2):
Rsym.<Ss,Pp> = PolynomialRing(QQ)
# rewrite Phi2(X,Y) in terms of S = X+Y, P = XY
RXY.<Xv,Yv,Sv,Pv> = PolynomialRing(QQ, order='lex')
I = RXY.ideal([Sv - Xv - Yv, Pv - Xv*Yv])
Phi2_l = RXY(Phi2(Xv,Yv)).reduce(I.groebner_basis())
assert Phi2_l.degree(Xv) == 0 and Phi2_l.degree(Yv) == 0, "symmetrisation failed"
Phi2_SP = Rsym(Phi2_l(0,0,Ss,Pp))
# check
print("SYMMETRISATION CHECK:", R2(Phi2_SP(X+Y, X*Y)) == Phi2)
phi2_val = Phi2_SP(j_sum, j_prod)
num = phi2_val.numerator(); denf = phi2_val.denominator()
print("NUMERATOR total degree:", num.degree(), " DENOM factors:", [str(f[0]) for f in denf.factor()])
fac = num.factor()
print("FACTORISATION (unit %s):" % fac.unit())
for f, m in fac:
    print("  deg", f.degree(), " mult", m, ":", str(f)[:180])

# ---- step 3: known diagonal factors must NOT divide (item 61) ----
known = {"walls disc": K(Dw), "L01 w0-1": K(w0-1), "L02 w0-w2": K(w0-w2), "L12 1-w2": K(1-w2),
         "conic sum": K(w0 + w0*w2 + w2), "coord w0": K(w0), "coord w2": K(w2)}
for name, g in known.items():
    print("KNOWN FACTOR", name, "divides numerator:", g.divides(K(num)))
print("EN-R19-PHI2 DONE")
