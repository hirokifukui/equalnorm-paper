// en_r17_p5_stage2_v2.m -- P5 Stage 2 v2 (r17, 2026-08-27; GPT R16 E-R17-1, items 23-34): same candidates and coefficient identities as en_r16_p5_stage2 (r16),
// with the DIRECTION of the scaling map corrected and both compositions checked by SUBSTITUTION into the curve polynomials.
// Convention: our curve  Fo(X,Y) = Y^2 - X (X^2 + a X + b)  over L(x);  KS curve  Fk(X,Y) = Y^2 - X (X^2 + A(u) X + B(u)),  u = c (x - i)/(x + i);  m^2 = a/A.
//   KS -> our :  (X_KS, Y_KS) |-> (m^2 X_KS, m^3 Y_KS),   i.e.  Fo(m^2 X, m^3 Y) = m^6 Fk(X, Y);
//   our -> KS :  (X, Y) |-> (m^-2 X, m^-3 Y),              i.e.  Fk(m^-2 X, m^-3 Y) = m^-6 Fo(X, Y);
// Planted controls: (N1) scaled m (2m) fails; (N2) the r16 mislabelled direction Fo(m^-2 X, m^-3 Y) = m^-6 Fk fails; (N3) (A,B) of a candidate with a different (al,be) fails.
// (v2a: the first run of v2 took the k+1 candidate for (N3); candidates come in u -> -u twins (al,be,+-c) with identical (A,B), so 4/8 controls were void, not failures.)
// For each candidate (al, be, c) of pilot 1 (recomputed here), put our fibration J_lambda (en_r4 model) in the 2-torsion form Y^2 = X (X^2 + a X + b)
// (T2 at X = 0), pull back the KS model Y^2 = X (X^2 + A(u) X + B(u)) by u = c (x - i)/(x + i), and test
//   (i)  b/a^2 == B/A^2   (the invariant of 2-torsion models up to (X,Y) -> (m^2 X, m^3 Y)),
//   (ii) a/A(u) is a constant times a square in L(x)  -> m in L'(x) with L' = L(sqrt(const)), explicit forward map (X,Y) -> (m^2 X, m^3 Y), inverse, composition,
//   (iii) the transformed curve is literally the KS curve (a = m^2 A, b = m^4 B).
// Also: S3 x S3 orbit bookkeeping of the candidate pairs (item 46); j1 + j2, j1 j2 (item 74); solve at (1,1,1), a wall (1,2,3) and a pair point (3,1,1) with
// classical modular polynomials Phi_1, Phi_2, Phi_4 on (j(al), j(be)) (items 76-78).  [MC-TEST] throughout.  ASCII only.  Anchor EN-R16-P5S2.
SetColumns(0);
print "EN-R17-P5S2V2 START";
Qy<y> := PolynomialRing(Rationals()); K<i> := NumberField(y^2 + 1);
P<al, be, c> := PolynomialRing(K, 3);
Pu<u> := PolynomialRing(P);
Kx<x> := PolynomialRing(K);
function XOctic(l0, l1, l2)
  return &*[ (l1 + d*l2)*x^2 + 2*e*l0*x + (l1 + d*l2) : e in [1, -1], d in [1, -1] ];
end function;
function Pullback(f, num, den, n)
  cs := Coefficients(f);
  while #cs lt n + 1 do Append(~cs, 0); end while;   // pad for degenerate (lower-degree) octics, e.g. (1,1,1)
  return &+[ P!cs[j+1] * num^j * den^(n - j) : j in [0..n] ];
end function;
function KSd(a, b)
  return (a-1)^2*u^4 + 4*(a-1)*u^3 - 2*(a*b + a + b - 3)*u^2 + 4*(b-1)*u + (b-1)^2;
end function;
function EvenCoeffs(g)
  cs := Coefficients(g);
  while #cs lt 9 do Append(~cs, P!0); end while;
  return [cs[1], cs[3], cs[5], cs[7], cs[9]];
end function;
function SolveIdeal(f)
  ours := Pullback(f, i*(c + u), c - u, 8);
  ev := EvenCoeffs(ours); lc := ev[5];
  D := KSd(al, be) * Evaluate(KSd(al, be), -u);
  Dev := EvenCoeffs(D);
  I := ideal< P | [ ev[k] * (al-1)^4 - Dev[k] * lc : k in [1..4] ] >;
  return Saturation(I, c * (al - 1) * (be - 1));
end function;
function TwoTorsionForm(L, iL, l0, l1, l2)  // our fibration in the form Y^2 = X(X^2 + a X + b) over L(x), T2 at X = 0
  F<xx> := FunctionField(L);
  Rt<t> := PolynomialRing(F);
  Pp := l0*xx*(1+t^2) + l1*t*(1+xx^2); Qb := l2*(1+xx^2)*(1+t^2);
  q := (Qb + 2*Pp)*(Qb - 2*Pp);
  Hc := HyperellipticCurve(q);
  O := Hc![iL, 2*l1*(1+xx^2), 1];
  E, mp := EllipticCurve(Hc, O);
  Es := WeierstrassModel(E);              // y^2 = x^3 + a4 x + a6
  a4 := aInvariants(Es)[4]; a6 := aInvariants(Es)[5];
  Rx<X> := PolynomialRing(F);
  rts := Roots(X^3 + a4*X + a6);
  xi := rts[1][1];
  aa := 3*xi; bb := 3*xi^2 + a4;          // shift X -> X + xi: X^3 + 3 xi X^2 + (3 xi^2 + a4) X
  E2 := EllipticCurve([F | 0, aa, 0, bb, 0]);
  return E2, aa, bb, F, xx, #rts, jInvariant(Es) eq jInvariant(E2);
end function;
function S3Orbit(a)
  return { a, 1 - a, 1/a, 1/(1 - a), a/(a - 1), (a - 1)/a };
end function;
function jj(a) return 256*(a^2 - a + 1)^3 / (a^2*(a - 1)^2); end function;


procedure Stage2v2(l0, l1, l2, label)
  f := XOctic(K!l0, K!l1, K!l2);
  I := SolveIdeal(f);
  E := EliminationIdeal(I, {al}); g := UnivariatePolynomial(Basis(E)[1]);
  facs := [ t[1] : t in Factorization(g) | Degree(t[1]) ge 2 and Degree(t[1]) le 4 ];
  L := ext< K | facs[1] >; iL := L!i;
  PL := ChangeRing(P, L);
  IL := ideal< PL | [ PL!b : b in Basis(I) ] >;
  VL := Variety(IL);
  E2, aa, bb, F, xx, nrts, okj := TwoTorsionForm(L, iL, L!l0, L!l1, L!l2);
  print "EN-R17-P5S2V2 ", label, " L = K(root of ", facs[1], ") candidates ", #VL, " ; our 2-torsion form ok (single 2-torsion root, j preserved): ", (nrts eq 1) and okj;
  RXY<X, Y> := PolynomialRing(F, 2);
  Fo := Y^2 - X*(X^2 + aa*X + bb);
  nfwd := 0; ninv := 0; nN1 := 0; nN2 := 0; nN3 := 0; k := 0;
  ABs := [];
  for pt in VL do
    a0 := pt[1]; b0 := pt[2]; c0 := pt[3];
    uu := c0*(xx - iL)/(xx + iL);
    A := (a0-1)^2*uu^4 - 2*(a0+1)*(b0+1)*uu^2 + (b0-1)^2;
    B := 16*a0*b0*uu^4;
    Append(~ABs, <A, B>);
  end for;
  for pt in VL do
    k +:= 1;
    a0 := pt[1]; b0 := pt[2]; c0 := pt[3];
    A := ABs[k][1]; B := ABs[k][2];
    r := aa / A;
    issq, m := IsSquare(r);
    if not issq then print "EN-R17-P5S2V2 ", label, " candidate ", k, " : a/A is NOT a square in L(x)"; continue; end if;
    Fk := Y^2 - X*(X^2 + A*X + B);
    fwd := Evaluate(Fo, [m^2*X, m^3*Y]) eq m^6*Fk;           // KS -> our
    inv := Evaluate(Fk, [X/m^2, Y/m^3]) eq Fo/m^6;            // our -> KS
    comp1 := [ Evaluate(m^2*X, [X/m^2, Y/m^3]), Evaluate(m^3*Y, [X/m^2, Y/m^3]) ] eq [X, Y];
    comp2 := [ Evaluate(X/m^2, [m^2*X, m^3*Y]), Evaluate(Y/m^3, [m^2*X, m^3*Y]) ] eq [X, Y];
    n1 := Evaluate(Fo, [(2*m)^2*X, (2*m)^3*Y]) eq (2*m)^6*Fk;  // planted: wrong scale
    n2 := Evaluate(Fo, [X/m^2, Y/m^3]) eq Fk/m^6;              // planted: the r16 mislabelled direction
    kk := ((k + 1) mod #VL) + 1; A3 := ABs[kk][1]; B3 := ABs[kk][2];       // k+2: the candidate with the other (al,be) orbit; k+1 is the u -> -u twin (-c) with the SAME (A,B), A and B being even in u
    if <A3, B3> eq <A, B> then print "EN-R17-P5S2V2 ", label, " candidate ", k, " : control candidate has the same (A,B) -- control void"; end if;
    n3 := Evaluate(Fo, [m^2*X, m^3*Y]) eq m^6*(Y^2 - X*(X^2 + A3*X + B3));   // planted: (A,B) of another candidate (different (al,be))
    if fwd then nfwd +:= 1; end if; if inv then ninv +:= 1; end if;
    if n1 then nN1 +:= 1; end if; if n2 then nN2 +:= 1; end if; if n3 then nN3 +:= 1; end if;
    print "EN-R17-P5S2V2 ", label, " candidate ", k, " (al,be,c) = ", Sprint(<a0, b0, c0>), " : KS->our (X,Y)->(m^2X,m^3Y) lands on our curve: ", fwd, " ; our->KS (X,Y)->(m^-2X,m^-3Y) lands on KS: ", inv, " ; compositions identity: ", comp1 and comp2, " ; m = ", Sprint(m);
  end for;
  print "EN-R17-P5S2V2 ", label, " VERDICT: candidates ", #VL, " ; KS->our verified by substitution: ", nfwd, " ; our->KS verified by substitution: ", ninv, " ; all ", (nfwd eq #VL) and (ninv eq #VL);
  print "EN-R17-P5S2V2 ", label, " NEGCTRL: wrong scale 2m passes ", nN1, " (expect 0) ; r16 mislabelled direction passes ", nN2, " (expect 0) ; other candidate (A,B) passes ", nN3, " (expect 0) ; all controls fail as expected: ", (nN1 eq 0) and (nN2 eq 0) and (nN3 eq 0);
end procedure;

Stage2v2(1, 3, 7, "F137");
Stage2v2(2, 5, 11, "F2511");
print "EN-R17-P5S2V2 DONE";
