// en_r8_crep_inf.m -- Lemma D2-crep(a'): the residue 2-form omega = dX^dx/(2Y) in the chart at infinity of the Weierstrass surface
// (w = 1/x, X_inf = w^4 X, Y_inf = w^6 Y). Magma leg (A9). Anchor EN-R8-CREPINF (predicate lines). ASCII only. v2 (Derivative takes the variable INDEX).
// (P1) coefficient of dX_inf^dw in dX^dx is -w^-6; (P2) omega = -dX_inf^dw/(2 Y_inf);
// (P3) deg_x I = 8, deg_x J = 12 for generic weights and at (1,3,7); (P4) w^12 (Y^2 - X^3 - A4 X - A6) = Y_inf^2 - X_inf^3 - A4inf X_inf - A6inf,
// A4inf = w^8 A4(1/w), A6inf = w^12 A6(1/w); (P5) Disc_inf(0) != 0 at (1,3,7) over Q and mod 13; (NEGCTRL) weights (2,3) give a w-dependent ratio.
SetColumns(0);
print "EN-R8-CREPINF START magma";
F<w,Xi,Yi> := FunctionField(Rationals(), 3);
X := w^-4*Xi; Y := w^-6*Yi; x := 1/w;
coef := Derivative(X, 2) * Derivative(x, 1);
print "EN-R8-CREPINF P1 coefficient of dXi^dw in dX^dx == -w^-6:", coef eq -w^-6;
ratio := (coef/(2*Y)) / (1/(2*Yi));
print "EN-R8-CREPINF P2 omega / (dXi^dw/(2Yi)) == -1:", ratio eq -1;
Xb := w^-2*Xi; Yb := w^-3*Yi;
coefb := Derivative(Xb, 2) * Derivative(x, 1); ratiob := (coefb/(2*Yb))/(1/(2*Yi));
print "EN-R8-CREPINF NEGCTRL weights (2,3): ratio == -1:", ratiob eq -1, " ratio =", Sprint(ratiob);
L<l0,l1,l2> := PolynomialRing(Rationals(), 3);
Lx<xx> := PolynomialRing(L); Lxt<t> := PolynomialRing(Lx);
P := l0*xx*(1+t^2) + l1*t*(1+xx^2); Qb := l2*(1+xx^2)*(1+t^2);
q := (Qb+2*P)*(Qb-2*P);
a := Coefficient(q,4); b := Coefficient(q,3); c := Coefficient(q,2); d := Coefficient(q,1); e := Coefficient(q,0);
I := 12*a*e - 3*b*d + c^2;
J := 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*b^2*e - 2*c^3;
print "EN-R8-CREPINF P3 generic deg_x I == 8 and deg_x J == 12:", (Degree(I) eq 8) and (Degree(J) eq 12);
print "EN-R8-CREPINF P3 leading coefficient of I factors:", Sprint([f[1] : f in Factorization(LeadingCoefficient(I))]);
print "EN-R8-CREPINF P3 leading coefficient of J factors:", Sprint([f[1] : f in Factorization(LeadingCoefficient(J))]);
A4 := -27*I; A6 := -27*J;
S<sw,sX,sY> := FunctionField(L, 3);
A4w := &+[Coefficient(A4,i)*sw^(8-i) : i in [0..8]]; A6w := &+[Coefficient(A6,i)*sw^(12-i) : i in [0..12]];
A4x := &+[Coefficient(A4,i)*sw^(-i) : i in [0..8]]; A6x := &+[Coefficient(A6,i)*sw^(-i) : i in [0..12]];
lhs := sw^12*(sY^2 - sX^3 - A4x*sX - A6x);
Xi_ := sw^4*sX; Yi_ := sw^6*sY;
rhs := Yi_^2 - Xi_^3 - A4w*Xi_ - A6w;
print "EN-R8-CREPINF P4 w^12(Y^2-X^3-A4 X-A6) == Yinf^2-Xinf^3-A4inf Xinf-A6inf (generic weights):", lhs eq rhs;
Qw<qw> := PolynomialRing(Rationals());
spec := func<pol, deg | &+[Evaluate(Coefficient(pol,i), [1,3,7])*qw^i : i in [0..deg]]>;
Lw<lw> := PolynomialRing(L);
A4inf := &+[Coefficient(A4,i)*lw^(8-i) : i in [0..8]]; A6inf := &+[Coefficient(A6,i)*lw^(12-i) : i in [0..12]];
A4i := spec(A4inf, 8); A6i := spec(A6inf, 12);
Discinf := -16*(4*A4i^3 + 27*A6i^2);
d0 := Evaluate(Discinf, 0);
print "EN-R8-CREPINF P5 (1,3,7): deg A4inf =", Degree(A4i), " deg A6inf =", Degree(A6i), " Disc_inf(0) =", d0, " nonzero over Q:", d0 ne 0, " mod 13:", GF(13)!d0, " nonzero mod 13:", GF(13)!d0 ne 0;
Ix := spec(I, 8); Jx := spec(J, 12);
print "EN-R8-CREPINF P3 (1,3,7): deg I =", Degree(Ix), " deg J =", Degree(Jx);
print "EN-R8-CREPINF ALL:", (coef eq -w^-6) and (ratio eq -1) and (Degree(I) eq 8) and (Degree(J) eq 12) and (lhs eq rhs) and (d0 ne 0) and (GF(13)!d0 ne 0);
print "EN-R8-CREPINF DONE magma";
print "R8 EN_R8_CREP_INF DONE";
