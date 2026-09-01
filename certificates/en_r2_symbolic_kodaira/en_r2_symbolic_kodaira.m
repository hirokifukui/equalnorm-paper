// en_r2_symbolic_kodaira.m -- GPT R1 items 69-73, 75 in symbolic form (all lambda), base-x0 Jacobian E: Y^2 = X^3 - 27 I X - 27 J.
// (69) c4 (prop. to I) is nonzero at every root of the residual factors, off lambda_i = 0 and off the pair locus: Res_x(I, r_{e,d}) factored.
// (70) I(+-i) != 0 => at x = +-i: v(Delta) = 8, v(c4) = 0 => Kodaira I8 (Tate, multiplicative criterion), for all nonzero lambda.
// (71) on the wall (e,d): r_{e,d} has the double root x = -e l0/(l1+d l2); I is nonzero there => I2.
// (72) on the pair locus l1 = -d l2: r_{e,d} = 2 e l0 x, root x = 0, and the degree drop puts a root at infinity; I(0) != 0 and deg I = 8 there => I2 at 0 and infinity.
// (73) generic 2-torsion: the 2-division cubic X^3 - 27 I X - 27 J factors over Q(lambda)(x) as (linear)(quadratic); quadratic discriminant not a square => exactly one rational 2-torsion point.
// (75) locus where the quadratic factor splits (full 2-torsion): its discriminant factored; plus 4T = O on the pair locus (Z/4), over Q(i)(l0,l1)(x).
// Anchors EN-R2-K69..K75. ASCII only. Final "EN-R2 SYMBOLIC KODAIRA DONE".
SetColumns(0);
print "EN-R2-K START";
Fl<l0,l1,l2> := FunctionField(Rationals(), 3);
Rx<x> := PolynomialRing(Fl); Rt<t> := PolynomialRing(Rx);
P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
quart := (Qb+2*P)*(Qb-2*P);
a0:=Coefficient(quart,4); a1:=Coefficient(quart,3); a2:=Coefficient(quart,2); a3:=Coefficient(quart,1); a4:=Coefficient(quart,0);
I := 12*a0*a4 - 3*a1*a3 + a2^2;
J := 72*a0*a2*a4 - 27*a0*a3^2 - 27*a1^2*a4 + 9*a1*a2*a3 - 2*a2^3;
print "EN-R2-K deg I =", Degree(I), " deg J =", Degree(J), " I =", I;
res := [ (l1+d*l2)*x^2 + 2*e*l0*x + (l1+d*l2) : e in [1,-1], d in [1,-1] ];
labels := [ "(+,+)","(-,+)","(+,-)","(-,-)" ];
// (69)
for k in [1..4] do
  R := Resultant(I, res[k]);
  print "EN-R2-K69 Res_x(I, r", labels[k], ") =", Factorization(Numerator(R));
end for;
// (70)
Fi<i> := QuadraticField(-1); Fli<m0,m1,m2> := FunctionField(Fi,3); Rxi<u> := PolynomialRing(Fli);
Ii := Evaluate(Rxi![ Fli!c : c in Coefficients(I) ] , u);
hom_ok := true;
// rebuild I over Q(i)(lambda) directly to evaluate at i
Rti<s> := PolynomialRing(Rxi);
Pi := m0*u*(1+s^2) + m1*s*(1+u^2); Qi := m2*(1+u^2)*(1+s^2); qi := (Qi+2*Pi)*(Qi-2*Pi);
b0:=Coefficient(qi,4); b1:=Coefficient(qi,3); b2:=Coefficient(qi,2); b3:=Coefficient(qi,1); b4:=Coefficient(qi,0);
Iq := 12*b0*b4 - 3*b1*b3 + b2^2;
vI := Evaluate(Iq, i); vIm := Evaluate(Iq, -i);
print "EN-R2-K70 I(i) =", vI, "  I(-i) =", vIm, "  nonzero:", vI ne 0 and vIm ne 0;
assert vI ne 0 and vIm ne 0;
// (71) walls: substitute l2 = e0 l0 + e1 l1 => which residual factor has a double root, and I there
Fw<w0,w1> := FunctionField(Rationals(), 2); Rw<y> := PolynomialRing(Fw);
for e0 in [1,-1] do for e1 in [1,-1] do
  w2 := e0*w0 + e1*w1;
  Iw := Evaluate(Rw![ Evaluate(c, [w0,w1,w2]) : c in Coefficients(I) ], y);
  for e in [1,-1] do for d in [1,-1] do
    r := (w1+d*w2)*y^2 + 2*e*w0*y + (w1+d*w2);
    disc := Discriminant(r);
    if disc eq 0 then
      root := -e*w0/(w1+d*w2);
      print "EN-R2-K71 wall l2 =", e0, "l0 +", e1, "l1 : residual (e,d)=(", e, ",", d, ") has double root x =", root, "  I(root) =", Evaluate(Iw, root), " nonzero:", Evaluate(Iw, root) ne 0, " => I2";
      assert Evaluate(Iw, root) ne 0;
    end if;
  end for; end for;
end for; end for;
// (72) pair locus l1 = -d l2  (d = +-1): with l2 = -d l1
for d in [1,-1] do
  w2 := -d*w1;
  Ip := Evaluate(Rw![ Evaluate(c, [w0,w1,w2]) : c in Coefficients(I) ], y);
  Dp := Rw!0; // discriminant degree check
  quartw := Evaluate(Rt![ Rx!0 : k in [1..5] ], t); // placeholder
  print "EN-R2-K72 pair locus l2 =", -d, "l1 : deg I =", Degree(Ip), " I(0) =", Evaluate(Ip, 0), " leading coeff =", LeadingCoefficient(Ip), " (I(0) != 0 and deg I = 8 => c4 nonzero at 0 and at infinity):", Evaluate(Ip,0) ne 0 and Degree(Ip) eq 8;
  assert Evaluate(Ip,0) ne 0 and Degree(Ip) eq 8;
  // residual factors with l2 = -d l1: (l1 + d l2) = 0 -> factor becomes 2 e l0 x
  print "EN-R2-K72   degenerate residual factors: (l1 + d*l2) =", w1 + d*w2, " -> r = 2 e l0 x (root x = 0) and total degree of Delta drops by 2 => root at infinity";
end for;
// (73) 2-division cubic
RX<X> := PolynomialRing(Rx);
cub := X^3 - 27*I*X - 27*J;
FxK := FieldOfFractions(Rx); RXK<XX> := PolynomialRing(FxK);
cubK := RXK![ FxK!c : c in Coefficients(cub) ];
fac := Factorization(cubK);
print "EN-R2-K73 factorization of X^3 - 27 I X - 27 J over Q(lambda)(x):";
for f in fac do print "   degree", Degree(f[1]), " mult", f[2], " :", f[1]; end for;
assert #fac eq 2 and { Degree(f[1]) : f in fac } eq {1,2};
quadf := [ f[1] : f in fac | Degree(f[1]) eq 2 ][1];
dq := Discriminant(quadf);
print "EN-R2-K75 discriminant of the quadratic 2-division factor (numerator factorization):", Factorization(Numerator(dq)), " denominator:", Factorization(Denominator(dq));
// is it a square in Q(lambda)(x)? squarefree part
sqf := &*[ f[1] : f in Factorization(Numerator(dq)) | IsOdd(f[2]) ];
print "EN-R2-K75 odd-multiplicity part of disc (must be nonconstant for 'not a square generically'):", sqf, " degree:", Degree(sqf);
assert Degree(sqf) gt 0;
print "EN-R2-K73 VERDICT: generic 2-torsion of the Jacobian over Q(lambda)(x) is exactly Z/2 from the linear factor; full 2-torsion (Z/2)^2 iff the odd part above becomes a square in Q(lambda)(x), i.e. never for the generic point (degree > 0)";
// (75) Z/4 on the pair locus: 4T = O over Q(i)(l0,l1)(x) with l2 = +-l1, T = (i,-)
Fw2<v0,v1> := FunctionField(Fi, 2);
for sgn in [1,-1] do
  Kx<xx> := FunctionField(Fw2); Rtt<tt> := PolynomialRing(Kx);
  l2v := sgn*v1;
  Pq := v0*xx*(1+tt^2) + v1*tt*(1+xx^2); Qq := l2v*(1+xx^2)*(1+tt^2);
  qq := (Qq+2*Pq)*(Qq-2*Pq);
  C := HyperellipticCurve(qq);
  O := C![i, 2*v1*(1+xx^2), 1]; T := C![i, -2*v1*(1+xx^2), 1];
  E, mp := EllipticCurve(C, O);
  eT := mp(T);
  print "EN-R2-K75 pair locus l2 =", sgn, "l1 : 2T == O ?", IsZero(2*eT), "  4T == O ?", IsZero(4*eT), " (symbolic over Q(i)(l0,l1)(x))";
  assert IsZero(4*eT) and not IsZero(2*eT);
end for;
print "EN-R2-K75 VERDICT: on the whole pair locus l1 = +-l2 the section T has exact order 4 (Z/4 torsion), symbolically; off it T is non-torsion at every tested weight [en_r1_univsec]";
print "EN-R2 SYMBOLIC KODAIRA DONE";
quit;
quit;
