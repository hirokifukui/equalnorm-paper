// en_r5_gr_stage01.m -- Lemma D2-GR-prime pilot: Weierstrass model of J_(1,3,7) over Z_(13) and the FIRST relative blow-up
// along the singular curve Sigma_1 = {x^2+1 = 0, X = c(x), Y = 0}. Anchor EN-R5-GR (predicate lines). ASCII only.
// Method: flat model = Z-saturation of the total transform (strict transform over Z), reduced mod 13 for the special fibre;
// smoothness of both fibres by the Jacobian criterion (SingularSubscheme). No Q(i): x^2+1 is one irreducible curve over Z.
SetColumns(0);
print "EN-R5-GR START stage 0-1";
l0 := 1; l1 := 3; l2 := 7;
Z := IntegerRing();
Zx<x> := PolynomialRing(Z);
Zxt<t> := PolynomialRing(Zx);
P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
q := (Qb+2*P)*(Qb-2*P);
a := Coefficient(q,4); b := Coefficient(q,3); c := Coefficient(q,2); d := Coefficient(q,1); e := Coefficient(q,0);
Iq := 12*a*e - 3*b*d + c^2;
Jq := 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*b^2*e - 2*c^3;
print "EN-R5-GR deg I =", Degree(Iq), " deg J =", Degree(Jq), " (expect <= 8, <= 12)";
A4 := -27*Iq; A6 := -27*Jq;   // Y^2 = X^3 + A4 X + A6
Disc := -16*(4*A4^3 + 27*A6^2);
D1 := 4*Iq^3 - Jq^2;
print "EN-R5-GR Disc(Weierstrass) == 2^4*3^9*(4I^3-J^2):", Disc eq 2^4*3^9*D1;
K := 110592 * l1^4 * l2^4;
ok, rem := IsDivisibleBy(D1, K*(x^2+1)^8);
print "EN-R5-GR (4I^3-J^2) divisible by 110592*l1^4*l2^4*(x^2+1)^8:", ok;
print "EN-R5-GR residual degree:", Degree(rem), " factorisation over Q:", Factorization(PolynomialRing(Rationals())!rem);
print "EN-R5-GR residual mod 13 factorisation:", Factorization(PolynomialRing(GF(13))!rem);
print "EN-R5-GR residual squarefree over Q:", IsSquarefree(PolynomialRing(Rationals())!rem), " squarefree mod 13:", IsSquarefree(PolynomialRing(GF(13))!rem);
print "EN-R5-GR Res(residual, x^2+1) mod 13 nonzero:", Resultant(PolynomialRing(GF(13))!rem, PolynomialRing(GF(13))![1,0,1]) ne 0;
print "EN-R5-GR leading coeff of Disc mod 13 nonzero:", GF(13)!LeadingCoefficient(Disc) ne 0, "  deg Disc =", Degree(Disc), " (24 => fibre at infinity good)";
print "EN-R5-GR content of A4, A6 :", Content(A4), Content(A6), " I(x), J(x) mod 13 at x^2+1=0: I(5)=", GF(13)!Evaluate(Iq,5), " J(5)=", GF(13)!Evaluate(Jq,5), " (I(5) must be a unit: v(c4)=0)";
// double root c(x) of X^3 + A4 X + A6 on x^2+1 = 0: X0 = -3*A6/(2*A4) mod (x^2+1)
Qx<xq> := PolynomialRing(Rationals());
A4q := Qx!A4; A6q := Qx!A6; m := xq^2+1;
// invert A4 mod m over Q
g, s, tt := XGCD(A4q mod m, m);
print "EN-R5-GR gcd(A4 mod (x^2+1), x^2+1) is a constant:", Degree(g) eq 0;
invA4 := (Qx!(1/Rationals()!g) * s) mod m;
print "EN-R5-GR A4*invA4 == 1 mod (x^2+1):", ((A4q*invA4) mod m) eq 1;
c0 := (Qx!(-3/2) * A6q * invA4) mod m;
print "EN-R5-GR c(x) = X-coordinate of the node on x^2+1=0:", c0, "  13-integral:", &and[Valuation(Rationals()!cc, 13) ge 0 : cc in Coefficients(c0)];
chkv := (c0^3 + A4q*c0 + A6q) mod m; chkd := (3*c0^2 + A4q) mod m;
print "EN-R5-GR cubic(c)=0 and cubic'(c)=0 on Sigma:", chkv eq 0, chkd eq 0;
den := LCM([Denominator(cc) : cc in Coefficients(c0)]);
print "EN-R5-GR denominator of c(x):", den;
cZ := Zx!(den*c0);
// ---- Stage 0: singular locus of the Weierstrass surface, all charts, over Q and over F_13 ----
procedure singinfo(Fld, Rn, gens, label)
  Am := AffineSpace(Fld, Rn);
  PF := CoordinateRing(Am);
  S := Scheme(Am, [PF!g : g in gens]);
  Sg := SingularSubscheme(S);
  print "EN-R5-GR ", label, " dim(S)=", Dimension(S), " singular subscheme dim=", Dimension(Sg);
  if Dimension(Sg) ge 0 then
    print "EN-R5-GR ", label, " singular locus radical components:", [DefiningIdeal(C) : C in PrimeComponents(Sg)];
  end if;
end procedure;
R3<X,Y,xx> := PolynomialRing(Z, 3);
W := Y^2 - X^3 - Evaluate(A4, xx)*X - Evaluate(A6, xx);
// finite-x chart, affine part
singinfo(Rationals(), 3, [W], "stage0 chart(x,X,Y) char0");
singinfo(GF(13), 3, [W], "stage0 chart(x,X,Y) char13");
// zero-section chart: Z = X^3 + A4 X Z^2 + A6 Z^3 (Y=1)
R3z<Xz,Zz,xz> := PolynomialRing(Z, 3);
Wz := Zz - Xz^3 - Evaluate(A4, xz)*Xz*Zz^2 - Evaluate(A6, xz)*Zz^3;
singinfo(Rationals(), 3, [Wz], "stage0 chart(x,X,Z;Y=1) char0");
singinfo(GF(13), 3, [Wz], "stage0 chart(x,X,Z;Y=1) char13");
// chart at infinity of the base: w = 1/x, weights 4, 6: A4inf = w^8 A4(1/w), A6inf = w^12 A6(1/w)
A4inf := Zx!(Reverse(Coefficients(A4)) cat [0 : k in [1..8-Degree(A4)]]);  // w^8 * A4(1/w)
A6inf := Zx!(Reverse(Coefficients(A6)) cat [0 : k in [1..12-Degree(A6)]]);
R3w<Xw,Yw,w> := PolynomialRing(Z, 3);
Winf := Yw^2 - Xw^3 - Evaluate(A4inf, w)*Xw - Evaluate(A6inf, w);
print "EN-R5-GR Disc at infinity (w=0) mod 13:", GF(13)!Evaluate(-16*(4*A4inf^3+27*A6inf^2), 0), " (nonzero => smooth fibre at infinity in both chars)";
singinfo(Rationals(), 3, [Winf], "stage0 chart(w,X,Y) char0");
singinfo(GF(13), 3, [Winf], "stage0 chart(w,X,Y) char13");
R3wz<Xwz,Zwz,wz> := PolynomialRing(Z, 3);
Winfz := Zwz - Xwz^3 - Evaluate(A4inf, wz)*Xwz*Zwz^2 - Evaluate(A6inf, wz)*Zwz^3;
singinfo(Rationals(), 3, [Winfz], "stage0 chart(w,X,Z;Y=1) char0");
singinfo(GF(13), 3, [Winfz], "stage0 chart(w,X,Z;Y=1) char13");
// ---- Stage 1: blow up Sigma_1 = (x^2+1, den*X - cZ(x), Y) in chart (x,X,Y) ----
// generators g1 = x^2+1, g2 = den*X - cZ(x), g3 = Y   (den is a 13-unit, so this is the reduced ideal of Sigma over Z_(13))
g1 := xx^2+1; g2 := den*X - Evaluate(cZ, xx); g3 := Y;
gens := [g1, g2, g3];
print "EN-R5-GR Sigma_1 generators:", gens;
// sanity: Sigma_1 is contained in W and is the singular locus (over Q): W in radical of (gens)?
Sig := ideal<R3 | gens>;
print "EN-R5-GR W in Sigma_1 (over Z):", W in Sig, "  W in Sigma_1 over Q:", ChangeRing(W, Rationals()) in ChangeRing(Sig, Rationals());
t0 := Cputime();
for j in [1..3] do
  // chart j: g_l = g_j * v_l (l != j); ambient Z[X,Y,xx,v_a,v_b]
  R5<X5,Y5,x5,va,vb> := PolynomialRing(Z, 5);
  gg := [Evaluate(g, [X5,Y5,x5]) : g in gens];
  others := [l : l in [1..3] | l ne j];
  T := ideal<R5 | Evaluate(W,[X5,Y5,x5]), gg[others[1]] - gg[j]*va, gg[others[2]] - gg[j]*vb>;
  J := Saturation(T, gg[j]);
  print "EN-R5-GR stage1 chart", j, " (divisor g_", j, ") strict transform #gens=", #Basis(J), " time", Cputime(t0);
  Cchk := ColonIdeal(J, R5!13);
  print "EN-R5-GR stage1 chart", j, " (J:13)==J (13 nonzerodivisor on the chart ring):", Cchk eq J;
  singinfo(Rationals(), 5, Basis(J), Sprintf("stage1 chart%o char0", j));
  singinfo(GF(13), 5, Basis(J), Sprintf("stage1 chart%o char13", j));
  // van Luijk predicate (informative): does the F13-blow-up of the F13-fibre agree with the reduction of the flat model?
  R5f<X5f,Y5f,x5f,vaf,vbf> := PolynomialRing(GF(13), 5);
  ggf := [Evaluate(g, [X5f,Y5f,x5f]) : g in gens];
  Tf := ideal<R5f | Evaluate(W,[X5f,Y5f,x5f]), ggf[others[1]] - ggf[j]*vaf, ggf[others[2]] - ggf[j]*vbf>;
  Jf := Saturation(Tf, ggf[j]);
  Jred := ideal<R5f | [Evaluate(f, [X5f,Y5f,x5f,vaf,vbf]) : f in Basis(J)]>;
  print "EN-R5-GR stage1 chart", j, " reduction of flat model == blow-up of special fibre (vL04 pS cap I^n = pI^n):", Jred eq Jf;
end for;
print "EN-R5-GR total time", Cputime(t0);
print "EN-R5-GR STAGE01 DONE";
quit;
quit;
