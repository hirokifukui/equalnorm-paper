import sys; sys.stdout.reconfigure(line_buffering=True)
R = PolynomialRing(QQ, 'l0,l1,l2,a,x,t'); l0,l1,l2,a,x,t = R.gens()
P = l0*x*(1+t^2) + l1*t*(1+x^2)
Q = l2*(1+x^2)*(1+t^2)
Dp = Q + 2*P; Dm = Q - 2*P
Delta = Dp*Dm
# --- (S) contact identity (GPT R2 sec 8) ---
Am = (l0-l1)^2 - l2^2
Ap = (l0+l1)^2 - l2^2
H = (a^2*(l0-l1) + l0 + l1)*(x^2-1) - 4*a*l1*x
F = R.fraction_field()
tt = (a*x+1)/(x-a)
lhs = F(Delta)(t=tt) * (x-a)^4
lhs = R(lhs)   # must be polynomial
lhs2 = lhs - (x^2+1)^2*H^2
rhs = -(a^2+1)*(x^2+1)^4*(Am*a^2 + Ap)
print("S_IDENTITY", lhs2 == rhs)
print("S_deg_check lhs2:", lhs2.degree(x), " rhs:", rhs.degree(x))
# --- Core B 4.1: D_s(i,t) and D_s(x,i) ---
S = PolynomialRing(QuadraticField(-1,'i'), 'l0,l1,l2,x,t'); i = S.base_ring().gen()
L0,L1,L2,X,T = S.gens()
Ps = L0*X*(1+T^2) + L1*T*(1+X^2); Qs = L2*(1+X^2)*(1+T^2)
for s in [1,-1]:
    Ds = Qs + 2*s*Ps
    print("CoreB D_s(i,t) s=",s,":", Ds(X=i), "   == 2 s l0 i (1+t^2):", Ds(X=i) == 2*s*L0*i*(1+T^2))
    print("CoreB D_s(x,i) s=",s,":", Ds(T=i), "   == 2 s l1 i (1+x^2):", Ds(T=i) == 2*s*L1*i*(1+X^2))
# --- Core A 3.1: leading coefficients at x=inf, y=inf ---
for s in [1,-1]:
    Ds = Q + 2*s*P
    cx = Ds.coefficient({x:2}); cy = Ds.coefficient({t:2})
    print("CoreA lead x^2 s=",s,":", cx, " == l2(1+t^2)+2 s l1 t:", cx == l2*(1+t^2)+2*s*l1*t)
    print("CoreA lead t^2 s=",s,":", cy, " == l2(1+x^2)+2 s l0 x:", cy == l2*(1+x^2)+2*s*l0*x)
# --- Core B 4.2: P,Q linearly independent (disjoint monomial support) ---
print("CoreB P,Q disjoint monomials:", set(P.monomials()).isdisjoint(set(Q.monomials())))
# --- specialisations of (S): (1,3,7): a^2 = -11/15 ; (1,1,1): a^2 = 3 ; wall a=0 ; a^2=-1
for lam,name in [((1,3,7),"137"),((1,1,1),"111"),((1,2,3),"wall123")]:
    Amv = (lam[0]-lam[1])^2-lam[2]^2; Apv = (lam[0]+lam[1])^2-lam[2]^2
    print(name, "A-=",Amv," A+=",Apv, " a^2=", (-Apv/Amv if Amv!=0 else 'inf'))
# (1,3,7) exact: work over Q(sqrt(-11/15))
K.<al> = NumberField(x.parent().base_ring()['y'].gen()^2 + 11/15) if False else (QQ['y'].gen()^2 + QQ(11)/15).parent().base_ring().extension(QQ['y'].gen()^2 + QQ(11)/15, 'al')
Rx = PolynomialRing(K,'x'); xx = Rx.gen()
lam=(1,3,7)
Pk = lam[0]*xx*(1+ ((al*xx+1)/(xx-al))^2) + lam[1]*((al*xx+1)/(xx-al))*(1+xx^2)
Qk = lam[2]*(1+xx^2)*(1+((al*xx+1)/(xx-al))^2)
Dk = Rx((Qk^2-4*Pk^2)*(xx-al)^4)
print("(1,3,7) a^2=-11/15: (x-a)^4 Delta is square:", Dk.is_square(), " sqrt:", Dk.sqrt() if Dk.is_square() else None)
Hk = (al^2*(lam[0]-lam[1]) + lam[0]+lam[1])*(xx^2-1) - 4*al*lam[1]*xx
print("   equals ((x^2+1)H)^2:", Dk == ((xx^2+1)*Hk)^2)
print("EN-R3 CONTACT IDENTITY SAGE DONE")
