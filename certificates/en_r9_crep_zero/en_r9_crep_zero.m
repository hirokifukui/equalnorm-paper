// en_r9_crep_zero.m -- Lemma D2-crep(a)/(a'): the residue 2-form omega = dX^dx/(2Y) is a unit multiple of ds^dx at the zero section O,
// computed in the chart (x, s, t) = (x, X/Y, 1/Y) of the atlas that contains O. Magma leg (A9). Anchor EN-R9-CREPZERO. ASCII only.
// A4, A6 are indeterminates standing for A4(x), A6(x) (affine chart) or A4inf(w), A6inf(w) (chart at infinity): the algebra is identical.
// (P1) Jacobian det d(X,Y)/d(s,t) = -t^-3; (P2) f * t^3 = g := t - s^3 - A4 s t^2 - A6 t^3 (polynomial chart equation);
// (P3) dg/dt = 1 - 2 A4 s t - 3 A6 t^2, equal to 1 at O; (P4) (dX^dY^dx)/f = -(ds^dt^dx)/g, i.e. J*t^3 = -1;
// (P5) O lies on V(g) and V(g) is smooth at O; (NEGCTRL) wrong chart (s/t, 1/t^2): origin not on the surface, f*t^3 not a polynomial.
SetColumns(0);
print "EN-R9-CREPZERO START magma";
P<s,t,A4,A6> := PolynomialRing(Rationals(), 4);
F := FieldOfFractions(P);
X := F!s/F!t; Y := F!1/F!t;
f := Y^2 - X^3 - A4*X - A6;
g := t - s^3 - A4*s*t^2 - A6*t^3;
J := Derivative(X,1)*Derivative(Y,2) - Derivative(X,2)*Derivative(Y,1);
P1 := J eq -1/(F!t)^3;
print "EN-R9-CREPZERO P1 jacobian d(X,Y)/d(s,t) == -t^-3:", P1;
P2 := f*(F!t)^3 eq F!g;
print "EN-R9-CREPZERO P2 f*t^3 == g (polynomial chart equation):", P2;
dgdt := Derivative(g,2);
dgdtO := Evaluate(dgdt, [0,0,A4,A6]);
P3 := (dgdt eq 1 - 2*A4*s*t - 3*A6*t^2) and (dgdtO eq 1);
print "EN-R9-CREPZERO P3 dg/dt == 1 - 2 A4 s t - 3 A6 t^2 and == 1 at O:", P3;
P4 := J*(F!t)^3 eq -1;
print "EN-R9-CREPZERO P4 threeform factor J*t^3 == -1:", P4;
P5 := (Evaluate(g, [0,0,A4,A6]) eq 0) and (dgdtO ne 0);
print "EN-R9-CREPZERO P5 O on V(g) and V(g) smooth at O:", P5;
Xw := F!s/F!t; Yw := F!1/(F!t)^2;
fw := Yw^2 - Xw^3 - A4*Xw - A6;
gw := fw*(F!t)^4;
N1 := Evaluate(Numerator(gw), [0,0,A4,A6]) ne 0;
N2 := Degree(Denominator(fw*(F!t)^3)) gt 0;
print "EN-R9-CREPZERO NEGCTRL wrong chart (s/t, 1/t^2): origin not on surface:", N1, " f*t^3 not polynomial:", N2;
print "EN-R9-CREPZERO ALL:", P1 and P2 and P3 and P4 and P5;
print "EN-R9-CREPZERO DONE magma";
print "R9 EN_R9_CREP_ZERO DONE";
quit;

quit;
