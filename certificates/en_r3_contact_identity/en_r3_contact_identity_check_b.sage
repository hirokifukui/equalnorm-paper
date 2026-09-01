import sys; sys.stdout.reconfigure(line_buffering=True)
R = PolynomialRing(QQ, 'l0,l1,l2,a,x,t'); l0,l1,l2,a,x,t = R.gens()
P = l0*x*(1+t^2) + l1*t*(1+x^2)
Q = l2*(1+x^2)*(1+t^2)
# --- Core B 4.1: D_s(i,t) and D_s(x,i) over Q(i) ---
Fi = QuadraticField(-1,'i'); i = Fi.gen()
S = PolynomialRing(Fi, 'L0,L1,L2,X,T'); L0,L1,L2,X,T = S.gens()
Ps = L0*X*(1+T^2) + L1*T*(1+X^2); Qs = L2*(1+X^2)*(1+T^2)
for s in [1,-1]:
    Ds = Qs + 2*s*Ps
    v1 = Ds.subs({X:i}); v2 = Ds.subs({T:i})
    print("CoreB D_s(i,t) s=",s,":", v1, "  == 2 s l0 i (1+t^2):", v1 == 2*s*L0*i*(1+T^2), " ; text's 2 s l1 i(1+t^2):", v1 == 2*s*L1*i*(1+T^2))
    print("CoreB D_s(x,i) s=",s,":", v2, "  == 2 s l1 i (1+x^2):", v2 == 2*s*L1*i*(1+X^2), " ; text's 2 s l0 i(1+x^2):", v2 == 2*s*L0*i*(1+X^2))
# --- Core A 3.1 leading coefficients ---
for s in [1,-1]:
    Ds = Q + 2*s*P
    cx = Ds.coefficient({x:2}); cy = Ds.coefficient({t:2})
    print("CoreA lead x^2 s=",s,":", cx, " == l2(1+t^2)+2 s l1 t:", cx == l2*(1+t^2)+2*s*l1*t)
    print("CoreA lead t^2 s=",s,":", cy, " == l2(1+x^2)+2 s l0 x:", cy == l2*(1+x^2)+2*s*l0*x)
print("CoreB P,Q disjoint monomials:", set(P.monomials()).isdisjoint(set(Q.monomials())))
# --- specialisations of a^2 = -A+/A- ---
for lam,name in [((1,3,7),"137"),((1,1,1),"111"),((1,2,3),"wall123"),((3,1,1),"pair311"),((2,5,11),"2511")]:
    Amv = (lam[0]-lam[1])^2-lam[2]^2; Apv = (lam[0]+lam[1])^2-lam[2]^2
    print(name, "A-=",Amv," A+=",Apv, " a^2=", (QQ(-Apv)/Amv if Amv!=0 else 'inf'), " mod13:", (Mod(-Apv,13)/Mod(Amv,13) if Amv%13 else 'x'), " mod29:", (Mod(-Apv,29)/Mod(Amv,29) if Amv%29 else 'x'))
# --- (1,3,7) exact over Q(al), al^2 = -11/15 ---
y = polygen(QQ,'y')
K = NumberField(y^2 + QQ(11)/15, 'al'); al = K.gen()
Rx = PolynomialRing(K,'x'); xx = Rx.gen()
lam=(1,3,7)
tt = (al*xx+1)/(xx-al)
Pk = lam[0]*xx*(1+tt^2) + lam[1]*tt*(1+xx^2)
Qk = lam[2]*(1+xx^2)*(1+tt^2)
Dk = Rx((Qk^2-4*Pk^2)*(xx-al)^4)
Hk = (al^2*(lam[0]-lam[1]) + lam[0]+lam[1])*(xx^2-1) - 4*al*lam[1]*xx
print("(1,3,7) a^2=-11/15: (x-a)^4 Delta is a square:", Dk.is_square(), "  equals ((x^2+1)H_a)^2:", Dk == ((xx^2+1)*Hk)^2)
# --- (1,1,1) a^2=3 ---
K3 = NumberField(y^2 - 3, 'b'); b = K3.gen()
Rx3 = PolynomialRing(K3,'x'); x3 = Rx3.gen()
tt3 = (b*x3+1)/(x3-b)
P3 = x3*(1+tt3^2) + tt3*(1+x3^2); Q3 = (1+x3^2)*(1+tt3^2)
D3 = Rx3((Q3^2-4*P3^2)*(x3-b)^4)
print("(1,1,1) a^2=3: square:", D3.is_square())
# --- wall (1,2,3): A+=0 so a=0, t=1/x ---
lamw=(1,2,3)
Rq = PolynomialRing(QQ,'x'); xq = Rq.gen()
ttw = 1/xq
Pw = lamw[0]*xq*(1+ttw^2) + lamw[1]*ttw*(1+xq^2); Qw = lamw[2]*(1+xq^2)*(1+ttw^2)
Dw = Rq((Qw^2-4*Pw^2)*xq^4)
print("wall (1,2,3) t=1/x: square:", Dw.is_square())
print("EN-R3 CONTACT IDENTITY SAGE DONE")
