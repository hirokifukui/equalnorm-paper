# en_r8_crep_inf.sage -- Lemma D2-crep(a'): the residue 2-form omega = dX^dx/(2Y) in the chart at infinity of the
# Weierstrass surface (w = 1/x, X_inf = w^4 X, Y_inf = w^6 Y). Anchor EN-R8-CREPINF (predicate lines). Sage leg (logos).
# (P1) coefficient of dX_inf^dw in dX^dx is -w^-6; (P2) omega = -dX_inf^dw/(2 Y_inf);
# (P3) deg_x I = 8, deg_x J = 12 for generic weights (leading coefficients nonzero in Q[l0,l1,l2]) and at (1,3,7);
# (P4) w^12 (Y^2 - X^3 - A4 X - A6) = Y_inf^2 - X_inf^3 - A4inf X_inf - A6inf with A4inf = w^8 A4(1/w), A6inf = w^12 A6(1/w) polynomials;
# (P5) Disc_inf(0) != 0 at (1,3,7) over Q and mod 13 (smooth fibre at infinity); (NEGCTRL) weights (2,3) do not give a w-free ratio.
print("EN-R8-CREPINF START sage")
# --- (P1)(P2): formal 2-form transformation (no field dependence)
F = FractionField(PolynomialRing(QQ, 'w,Xi,Yi')); w, Xi, Yi = F.gens()
X = w**-4 * Xi; Y = w**-6 * Yi; x = 1/w
# dX^dx = (dX/dXi dXi + dX/dw dw) ^ (dx/dw dw) = (dX/dXi)(dx/dw) dXi^dw  (dw^dw = 0)
coef = X.derivative(Xi) * x.derivative(w)
print("EN-R8-CREPINF P1 coefficient of dXi^dw in dX^dx == -w^-6:", coef == -w**-6)
ratio = (coef / (2*Y)) / (1/(2*Yi))
print("EN-R8-CREPINF P2 omega / (dXi^dw/(2Yi)) == -1:", ratio == -1)
# --- NEGCTRL: wrong weights
Xb = w**-2 * Xi; Yb = w**-3 * Yi
coefb = Xb.derivative(Xi) * x.derivative(w); ratiob = (coefb/(2*Yb))/(1/(2*Yi))
print("EN-R8-CREPINF NEGCTRL weights (2,3): ratio == -1:", ratiob == -1, " ratio =", ratiob)
# --- (P3)(P4): I, J for generic weights (same construction as en_r5_gr_stage01.m)
L = PolynomialRing(QQ, 'l0,l1,l2'); l0, l1, l2 = L.gens()
Lx = PolynomialRing(L, 'x'); xx = Lx.gen(); Lxt = PolynomialRing(Lx, 't'); t = Lxt.gen()
P = l0*xx*(1+t**2) + l1*t*(1+xx**2); Qb = l2*(1+xx**2)*(1+t**2)
q = (Qb+2*P)*(Qb-2*P)
a,b,c,d,e = [q[i] for i in (4,3,2,1,0)]
I = 12*a*e - 3*b*d + c**2
J = 72*a*c*e + 9*b*c*d - 27*a*d**2 - 27*b**2*e - 2*c**3
print("EN-R8-CREPINF P3 generic deg_x I == 8 and deg_x J == 12:", I.degree() == 8 and J.degree() == 12,
      " leading coefficients:", I.leading_coefficient().factor(), ";", J.leading_coefficient().factor())
A4 = -27*I; A6 = -27*J
Lw = PolynomialRing(L, 'w'); ww = Lw.gen()
A4inf = sum(A4[i]*ww**(8-i) for i in range(9)); A6inf = sum(A6[i]*ww**(12-i) for i in range(13))
# identity check in the fraction field with formal X, Y
S = FractionField(PolynomialRing(L, 'w,X,Y')); sw, sX, sY = S.gens()
A4w = sum(A4[i]*sw**(8-i) for i in range(9)); A6w = sum(A6[i]*sw**(12-i) for i in range(13))
A4x = sum(A4[i]*sw**(-i) for i in range(9)); A6x = sum(A6[i]*sw**(-i) for i in range(13))  # A4(1/w), A6(1/w)
lhs = sw**12 * (sY**2 - sX**3 - A4x*sX - A6x)
Xi_ = sw**4*sX; Yi_ = sw**6*sY
rhs = Yi_**2 - Xi_**3 - A4w*Xi_ - A6w
print("EN-R8-CREPINF P4 w^12(Y^2-X^3-A4 X-A6) == Yinf^2-Xinf^3-A4inf Xinf-A6inf (generic weights):", lhs == rhs)
# --- (P5): (1,3,7)
def spec(pol, ring):
    return sum(ring(pol[i].subs(l0=1,l1=3,l2=7))*ring.gen()**i for i in range(pol.degree()+1))
Qw = PolynomialRing(QQ, 'w'); A4i = spec(A4inf, Qw); A6i = spec(A6inf, Qw)
Disc_inf = -16*(4*A4i**3 + 27*A6i**2)
print("EN-R8-CREPINF P5 (1,3,7): deg A4inf =", A4i.degree(), " deg A6inf =", A6i.degree(), " Disc_inf(0) =", Disc_inf(0),
      " nonzero over Q:", Disc_inf(0) != 0, " mod 13:", GF(13)(Disc_inf(0)), " nonzero mod 13:", GF(13)(Disc_inf(0)) != 0)
Ix = spec(I, PolynomialRing(QQ,'x')); Jx = spec(J, PolynomialRing(QQ,'x'))
print("EN-R8-CREPINF P3 (1,3,7): deg I =", Ix.degree(), " deg J =", Jx.degree())
print("EN-R8-CREPINF ALL:", all([coef == -w**-6, ratio == -1, I.degree()==8, J.degree()==12, lhs == rhs, Disc_inf(0) != 0, GF(13)(Disc_inf(0)) != 0]))
print("EN-R8-CREPINF DONE sage")
