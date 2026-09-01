// en_r17_k4_pilot.m -- r17 (2026-08-27), K4 pilot (GPT R16 items 55-68, Dr. Fukui GO): Stage 2 at 8 further rational weights with the CLOSED-FORM candidate
// (al, be) = roots of q_lambda(z) = l1^2 z^2 - (l1^2 + l2^2 - l0^2) z + l2^2, c = i (l1/l0)(1 - be), L = Q(i, sqrt(D_lambda)), u = c (x - i)/(x + i).
// Test: our 2-torsion form Y^2 = X (X^2 + a X + b) vs KS(al, be): b/a^2 = B/A^2 ; a/A = m^2 with m in L(x) ; a = m^2 A, b = m^4 B (KS -> our (X,Y) -> (m^2 X, m^3 Y)).
// No solve: the closed form is the candidate. Both orderings of (al, be). Planted control per weight: c -> 2c fails. ASCII only. Anchor EN-R17-K4P.
SetColumns(0);
print "EN-R17-K4P START";
Qy<y> := PolynomialRing(Rationals()); K<i> := NumberField(y^2 + 1);
Kx<x> := PolynomialRing(K);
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
procedure K4Pilot(l0, l1, l2)
  D := &*[ l0 + e1*l1 + e2*l2 : e1 in [1,-1], e2 in [1,-1] ];
  z := PolynomialRing(K).1;
  q := l1^2*z^2 - (l1^2 + l2^2 - l0^2)*z + l2^2;
  fq := Factorization(q);
  if #fq eq 2 or Degree(fq[1][1]) eq 1 then L := K; else L := ext< K | fq[1][1] >; end if;
  iL := L!i;
  zL := PolynomialRing(L).1;
  qL := l1^2*zL^2 - (l1^2 + l2^2 - l0^2)*zL + l2^2;
  rts := [ r[1] : r in Roots(qL) ];
  E2, aa, bb, F, xx, nrts, okj := TwoTorsionForm(L, iL, L!l0, L!l1, L!l2);
  RXY<X, Y> := PolynomialRing(F, 2);
  Fo := Y^2 - X*(X^2 + aa*X + bb);
  nok := 0; nctl := 0;
  for ord in [[1,2],[2,1]] do
    al := rts[ord[1]]; be := rts[ord[2]];
    c := iL*(L!l1/L!l0)*(1 - be);
    for scale in [1, 2] do
      uu := scale*c*(xx - iL)/(xx + iL);
      A := (al-1)^2*uu^4 - 2*(al+1)*(be+1)*uu^2 + (be-1)^2; B := 16*al*be*uu^4;
      inv := (bb/aa^2) eq (B/A^2);
      issq, m := IsSquare(aa/A);
      iso := issq and (aa eq m^2*A) and (bb eq m^4*B) and (Evaluate(Fo, [m^2*X, m^3*Y]) eq m^6*(Y^2 - X*(X^2 + A*X + B)));
      if scale eq 1 then
        if inv and iso then nok +:= 1; end if;
        print "EN-R17-K4P weight (", l0, ",", l1, ",", l2, ") D =", D, " ordering ", ord, ": invariant b/a^2 = B/A^2: ", inv, " ; a/A square in L(x): ", issq, " ; a = m^2 A, b = m^4 B, KS->our by substitution: ", iso;
      else
        if inv and iso then nctl +:= 1; end if;
      end if;
    end for;
  end for;
  print "EN-R17-K4P weight (", l0, ",", l1, ",", l2, ") VERDICT: closed-form candidate gives the explicit isomorphism for both orderings: ", nok eq 2, " ; planted control c -> 2c passes ", nctl, " (expect 0) ; 2-torsion form ok: ", (nrts eq 1) and okj;
end procedure;

for w in [ [2,3,9], [5,2,4], [1,2,5], [3,1,7], [2,7,3], [4,9,7], [1,-3,7], [11,4,3] ] do
  K4Pilot(w[1], w[2], w[3]);
end for;
print "EN-R17-K4P DONE";
