// en_r18_k4_rescale.m -- r18. Rescale control on ONE function field: (l) vs (2l). D1 model. Anchor EN-R18-K4R.
SetColumns(0);
print "EN-R18-K4R START";
Qy<y> := PolynomialRing(Rationals()); K<i> := NumberField(y^2 + 1);

function D1ab(F, xx, l0, l1, l2)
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
  return 3*xi, 3*xi^2 - 27*I, #rts;
end function;

procedure Rescale(l0, l1, l2, cc)
  z := PolynomialRing(K).1;
  q := l1^2*z^2 - (l1^2 + l2^2 - l0^2)*z + l2^2;
  fq := Factorization(q);
  if #fq eq 2 or Degree(fq[1][1]) eq 1 then L := K; else L := ext< K | fq[1][1] >; end if;
  iL := L!i;
  zL := PolynomialRing(L).1;
  rts := [ r[1] : r in Roots(l1^2*zL^2 - (l1^2 + l2^2 - l0^2)*zL + l2^2) ];
  F<xx> := FunctionField(L);
  a1, b1, n1 := D1ab(F, xx, L!l0, L!l1, L!l2);
  a2, b2, n2 := D1ab(F, xx, L!(cc*l0), L!(cc*l1), L!(cc*l2));
  print "EN-R18-K4R weight ", Sprint([l0,l1,l2]), " c = ", cc, ": a(cl) = c^2 a(l): ", a2 eq cc^2*a1, " ; b(cl) = c^4 b(l): ", b2 eq cc^4*b1, " ; unique 2-torsion root both: ", (n1 eq 1) and (n2 eq 1);
  for ord in [[1,2],[2,1]] do
    al := rts[ord[1]]; be := rts[ord[2]];
    c := iL*(L!l1/L!l0)*(1 - be);          // ratio-only: same for l and cl
    uu := c*(xx - iL)/(xx + iL);
    A := (al-1)^2*uu^4 - 2*(al+1)*(be+1)*uu^2 + (be-1)^2; B := 16*al*be*uu^4;
    s1, m1 := IsSquare(a1/A); s2, m2 := IsSquare(a2/A);
    iso1 := s1 and (a1 eq m1^2*A) and (b1 eq m1^4*B); iso2 := s2 and (a2 eq m2^2*A) and (b2 eq m2^4*B);
    hom := (m2 eq cc*m1) or (m2 eq -cc*m1);
    deg0 := (m2 eq m1) or (m2 eq -m1);
    mnew1 := 3*iL*(L!l1)^2/(L!l0)*(1 - al)*(xx + iL)^2;
    mnew2 := 3*iL*(L!(cc*l1))^2/(L!(cc*l0))*(1 - al)*(xx + iL)^2;
    print "EN-R18-K4R weight ", Sprint([l0,l1,l2]), " c = ", cc, " ordering ", Sprint(ord), ": iso(l) ", iso1, " iso(cl) ", iso2, " ; m(cl) = +- c m(l) [expect true]: ", hom, " ; m(cl) = +- m(l) [expect false]: ", deg0, " ; homogeneous closed form at l and cl: ", ((m1 eq mnew1) or (m1 eq -mnew1)) and ((m2 eq mnew2) or (m2 eq -mnew2));
  end for;
end procedure;

Rescale(1, 2, 5, 2);
Rescale(3, 1, 7, 2);
Rescale(1, 3, 7, 3);
Rescale(2, 5, 11, 5);
print "EN-R18-K4R DONE";

quit;
