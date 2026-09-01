// en_r18_ks21_divisors.m -- r18 (2026-08-27). Kuwata-Shioda sec 2.1 change of variables (en_r17_ks21_cov) SPECIALISED to the generic point of each
// diagonal divisor of Theorem M3: l2 = sigma(l1) for the five anharmonic relations (walls l2 = l1; lines l2 = 1/l1, 1-l1, l1/(l1-1); conic l2 = 1/(1-l1)).
// (I) identity in k(x1,x2,t); (II) fibre of (u,X,Y) at the generic point = one reduced point (degree 1, birational). ASCII only. Anchor EN-R18-KS21D.
SetColumns(0);
print "EN-R18-KS21D START";
C<l1, x1, x2> := RationalFunctionField(Rationals(), 3);
cases := [ <"walls l2 = l1", l1>, <"line w1=w2: l2 = 1/l1", 1/l1>, <"line w0=w2: l2 = 1-l1", 1-l1>, <"line w0=w1: l2 = l1/(l1-1)", l1/(l1-1)>, <"conic: l2 = 1/(1-l1)", 1/(1-l1)>, <"conic: l2 = (l1-1)/l1", (l1-1)/l1> ];
nall := 0;
for cs in cases do
  l2 := cs[2];
  f1 := x1*(x1-1)*(x1-l1); f2 := x2*(x2-1)*(x2-l2);
  t2 := f2/f1;
  X := 4*t2*x1^3/x2;
  Y := 4*t2*x1^3*(t2*x1*(x1^2-l1) + x2*(x2^2-l2))/x2^3;
  u2 := t2*x1^2/x2^2;
  A := (l1-1)^2*u2^2 - 2*(l1+1)*(l2+1)*u2 + (l2-1)^2;
  B := 16*l1*l2*u2^2;
  idok := (Y^2 - (X^3 + A*X^2 + B*X)) eq 0;
  An := (l1-1)^2*u2^2 + 2*(l1+1)*(l2+1)*u2 + (l2-1)^2;
  neg := (Y^2 - (X^3 + An*X^2 + B*X)) eq 0;
  P<t, tt, a1, a2> := PolynomialRing(C, 4, "lex");
  g1 := a1*(a1-1)*(a1-l1); g2 := a2*(a2-1)*(a2-l2);
  rel_t := t^2*f1 - f2; rel_tt := tt^2*g1 - g2;
  e_u := tt*a1*x2 - t*x1*a2;
  e_X := tt^2*a1^3*x2 - t^2*x1^3*a2;
  e_Y := tt^2*a1^3*(tt^2*a1*(a1^2-l1) + a2*(a2^2-l2))*x2^3 - t^2*x1^3*(t^2*x1*(x1^2-l1) + x2*(x2^2-l2))*a2^3;
  I := ideal< P | rel_t, rel_tt, e_u, e_X, e_Y >;
  J := Saturation(I, t*tt*a1*a2);
  Jexp := ideal< P | a1 - x1, a2 - x2, tt - t, rel_t >;
  ok := J eq Jexp;
  print "EN-R18-KS21D ", cs[1], ": (I) identity Y^2 = X^3 + A X^2 + B X: ", idok, " ; NEGCTRL sign flip (expect false): ", neg, " ; (II) fibre ideal = <a1-x1, a2-x2, tt-t, t^2 f1 - f2> (degree 1): ", ok;
  if idok and (not neg) and ok then nall +:= 1; end if;
end for;
print "EN-R18-KS21D VERDICT: KS 2.1 identity and degree 1 at the generic point of every diagonal divisor (walls, three lines, conic both branches): ", nall eq 6, " (", nall, " of 6)";
print "EN-R18-KS21D DONE";

quit;
