# en_r9_crep_zero.sage -- Lemma D2-crep(a)/(a'): the residue 2-form omega = dX^dx/(2Y) is a unit multiple of ds^dx at the zero section O,
# computed in the chart (x, s, t) = (x, X/Y, 1/Y) of the atlas that contains O. Sage leg (logos, from scratch). Anchor EN-R9-CREPZERO. ASCII only.
# A4, A6 are indeterminates standing for A4(x), A6(x) (affine chart) or A4inf(w), A6inf(w) (chart at infinity): the algebra is identical.
# (P1) Jacobian det d(X,Y)/d(s,t) = -t^-3; (P2) f * t^3 = g := t - s^3 - A4 s t^2 - A6 t^3 (polynomial, = the chart equation);
# (P3) dg/dt = 1 - 2 A4 s t - 3 A6 t^2, equal to 1 at O = (s,t) = (0,0); (P4) (dX^dY^dx)/f = -(ds^dt^dx)/g, i.e. J*t^3 = -1;
# (P5) O lies on V(g) and V(g) is smooth at O; (NEGCTRL) with the wrong chart (X,Y) = (s/t, 1/t^2) the origin is not on the surface
# and f*t^3 is not a polynomial.
print("EN-R9-CREPZERO START sage")
R = PolynomialRing(QQ, 's,t,A4,A6', order='lex')
s,t,A4,A6 = R.gens()
F = R.fraction_field()
X = F(s)/F(t); Y = F(1)/F(t)
f = Y**2 - X**3 - A4*X - A6
g = t - s**3 - A4*s*t**2 - A6*t**3
J = matrix(F, [[X.derivative(s), X.derivative(t)],[Y.derivative(s), Y.derivative(t)]]).det()
P1 = (J == -1/F(t)**3)
print("EN-R9-CREPZERO P1 jacobian d(X,Y)/d(s,t) == -t^-3:", P1)
P2 = (f*F(t)**3 == F(g))
print("EN-R9-CREPZERO P2 f*t^3 == g (polynomial chart equation):", P2)
dgdt = g.derivative(t)
P3 = (dgdt == 1 - 2*A4*s*t - 3*A6*t**2) and (dgdt(s=0,t=0,A4=A4,A6=A6) == 1)
print("EN-R9-CREPZERO P3 dg/dt == 1 - 2 A4 s t - 3 A6 t^2 and == 1 at O:", P3)
P4 = (J*F(t)**3 == -1)
print("EN-R9-CREPZERO P4 threeform factor J*t^3 == -1:", P4)
P5 = (g(s=0,t=0,A4=A4,A6=A6) == 0) and (dgdt(s=0,t=0,A4=A4,A6=A6) != 0)
print("EN-R9-CREPZERO P5 O on V(g) and V(g) smooth at O:", P5)
Xw = F(s)/F(t); Yw = F(1)/F(t)**2
fw = Yw**2 - Xw**3 - A4*Xw - A6
gw = fw*F(t)**4
N1 = (gw(s=0,t=0,A4=A4,A6=A6) != 0)
N2 = ((fw*F(t)**3).denominator() != 1)
print("EN-R9-CREPZERO NEGCTRL wrong chart (s/t, 1/t^2): origin not on surface:", N1, " f*t^3 not polynomial:", N2)
print("EN-R9-CREPZERO ALL:", P1 and P2 and P3 and P4 and P5)
print("EN-R9-CREPZERO DONE sage")
