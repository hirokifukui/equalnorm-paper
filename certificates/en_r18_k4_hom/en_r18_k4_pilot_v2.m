// en_r18_k4_pilot_v2.m -- r18 (2026-08-27). K4 homogeneity audit (GPT R17 P0 items 6-10).
// D1 MODEL (Y^2 = X^3 - 27 I X - 27 J from the quartic invariants, exactly as en_r17_k4_symbolic.m), NOT WeierstrassModel.
// For each weight: find m by IsSquare(a/A) on the D1 model, then compare directly with
//   m_old = 3 i (l1/l0)^2 (1 - al) (x+i)^2   (displayed in r17, degree 0 in lambda)   -- expected FALSE when l0 ne 1
//   m_new = 3 i  l1^2/l0  (1 - al) (x+i)^2   (homogeneous of degree 1)                -- expected TRUE
// Rescale control: weight (1,m1,m2) vs (2,2m1,2m2): m_found(2 lambda) = 2 m_found(lambda) (up to sign), a scales by 4, b by 16.
// ASCII only. Anchor EN-R18-K4H.
SetColumns(0);
print "EN-R18-K4H START";
Qy<y> := PolynomialRing(Rationals()); K<i> := NumberField(y^2 + 1);

function D1Model(L, iL, l0, l1, l2)
  F<xx> := FunctionField(L);
  Rt<t> := PolynomialRing(F);
  Pp := l0*xx*(1+t^2) + l1*t*(1+xx^2); Qb := l2*(1+xx^2)*(1+t^2);
  q := (Qb + 2*Pp)*(Qb - 2*Pp);
  cs := Coefficients(q); while #cs lt 5 do Append(~cs, F!0); end while;
  a0 := cs[1]; a1 := cs[2]; a2 := cs[3]; a3 := cs[4]; a4 := cs[5];
  I := 12*a4*a0 - 3*a3*a1 + a2^2;
  J := 72*a4*a2*a0 + 9*a3*a2*a1 - 27*a4*a1^2 - 27*a0*a3^2 - 2*a2^3;
  RX<XX> := PolynomialRing(F);
  rts := Roots(XX^3 - 27*I*XX - 27*J);
  xi := rts[1][1];
  aa := 3*xi; bb := 3*xi^2 - 27*I;
  // fidelity: same curve as Magma's own construction from the quartic (j-invariant)
  Hc := HyperellipticCurve(q); O := Hc![iL, 2*l1*(1+xx^2), 1];
  E, mp := EllipticCurve(Hc, O);
  okj := jInvariant(E) eq jInvariant(EllipticCurve([F | 0, aa, 0, bb, 0]));
  return aa, bb, F, xx, #rts, okj;
end function;

function Audit(l0, l1, l2)
  D := &*[ l0 + e1*l1 + e2*l2 : e1 in [1,-1], e2 in [1,-1] ];
  z := PolynomialRing(K).1;
  q := l1^2*z^2 - (l1^2 + l2^2 - l0^2)*z + l2^2;
  fq := Factorization(q);
  if #fq eq 2 or Degree(fq[1][1]) eq 1 then L := K; else L := ext< K | fq[1][1] >; end if;
  iL := L!i;
  zL := PolynomialRing(L).1;
  qL := l1^2*zL^2 - (l1^2 + l2^2 - l0^2)*zL + l2^2;
  rts := [ r[1] : r in Roots(qL) ];
  aa, bb, F, xx, nrts, okj := D1Model(L, iL, L!l0, L!l1, L!l2);
  res := [];   // per ordering: [iso, old, new]
  ms := [];
  for ord in [[1,2],[2,1]] do
    al := rts[ord[1]]; be := rts[ord[2]];
    c := iL*(L!l1/L!l0)*(1 - be);
    uu := c*(xx - iL)/(xx + iL);
    A := (al-1)^2*uu^4 - 2*(al+1)*(be+1)*uu^2 + (be-1)^2; B := 16*al*be*uu^4;
    inv := (bb/aa^2) eq (B/A^2);
    issq, m := IsSquare(aa/A);
    iso := issq and (aa eq m^2*A) and (bb eq m^4*B);
    mold := 3*iL*(L!l1/L!l0)^2*(1 - al)*(xx + iL)^2;
    mnew := 3*iL*(L!l1)^2/(L!l0)*(1 - al)*(xx + iL)^2;
    old := (m eq mold) or (m eq -mold);
    new := (m eq mnew) or (m eq -mnew);
    Append(~res, [inv and iso, old, new]);
    Append(~ms, m);
    print "EN-R18-K4H weight (", l0, ",", l1, ",", l2, ") D =", D, " ordering ", Sprint(ord), ": D1-model iso a=m^2A,b=m^4B: ", inv and iso, " ; m == +-3i(l1/l0)^2(1-al)(x+i)^2 [r17 displayed]: ", old, " ; m == +-3i l1^2/l0 (1-al)(x+i)^2 [homogeneous]: ", new;
  end for;
  print "EN-R18-K4H weight (", l0, ",", l1, ",", l2, ") VERDICT: iso both orderings ", &and[ r[1] : r in res ], " ; displayed formula ", &and[ r[2] : r in res ], " ; homogeneous formula ", &and[ r[3] : r in res ], " ; 2-torsion form ok ", (nrts eq 1) and okj;
  return aa, bb, ms;
end function;

// (i) the eight r17 pilot weights (six have l0 ne 1)
for w in [ [2,3,9], [5,2,4], [1,2,5], [3,1,7], [2,7,3], [4,9,7], [1,-3,7], [11,4,3] ] do
  _ := Audit(w[1], w[2], w[3]);
end for;

// (ii) rescale controls: (1,m1,m2) vs (2,2m1,2m2) and (3,1,7) vs (6,2,14); same L, same F -- compare a, b, m directly
for pr in [ [[1,2,5],[2,4,10]], [[3,1,7],[6,2,14]] ] do
  w := pr[1]; w2 := pr[2];
  a1, b1, m1s := Audit(w[1], w[2], w[3]);
  a2, b2, m2s := Audit(w2[1], w2[2], w2[3]);
  sa := a2 eq 4*a1; sb := b2 eq 16*b1;
  sm := &and[ (m2s[k] eq 2*m1s[k]) or (m2s[k] eq -2*m1s[k]) : k in [1,2] ];
  smold := &and[ (m2s[k] eq m1s[k]) or (m2s[k] eq -m1s[k]) : k in [1,2] ];
  print "EN-R18-K4H RESCALE ", Sprint(w), " -> ", Sprint(w2), ": a(2l) = 4 a(l): ", sa, " ; b(2l) = 16 b(l): ", sb, " ; m(2l) = +-2 m(l) [homogeneous, expect true]: ", sm, " ; m(2l) = +- m(l) [degree 0, expect false]: ", smold;
end for;
print "EN-R18-K4H DONE";

quit;
