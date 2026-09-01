// en_r2_pair_Z4.m -- Z/4 on the pair locus l1 = +-l2, symbolically in the generic point (a,1,+-1) (scale-normalised), over Q(i)(a)(x).
// T = (i, -2 l1 (1+x^2)) with origin O = (i, +2 l1 (1+x^2)); claim: 2T != O and 4T = O. Anchor EN-R2-Z4. ASCII only.
SetColumns(0);
print "EN-R2-Z4 START";
Fi<i> := QuadraticField(-1);
Fa<a> := FunctionField(Fi);
for sgn in [1,-1] do
  Kx<x> := FunctionField(Fa); Rt<t> := PolynomialRing(Kx);
  l0 := a; l1 := Fa!1; l2 := Fa!sgn;
  P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
  q := (Qb+2*P)*(Qb-2*P);
  C := HyperellipticCurve(q);
  O := C![i, 2*l1*(1+x^2), 1]; T := C![i, -2*l1*(1+x^2), 1];
  E, mp := EllipticCurve(C, O);
  eT := mp(T);
  two := 2*eT; four := 4*eT;
  print "EN-R2-Z4 pair locus (a,1,", sgn, "): 2T == O ?", IsZero(two), "  4T == O ?", IsZero(four);
  assert (not IsZero(two)) and IsZero(four);
end for;
print "EN-R2-Z4 VERDICT: T has exact order 4 at the generic point of each component l1 = l2, l1 = -l2 of the pair locus (hence on the whole locus by specialisation of torsion, except possibly where it grows)";
print "EN-R2 PAIR Z4 DONE";
quit;
quit;
