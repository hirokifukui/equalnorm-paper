// en_r18_k4_symbolic_hom.m -- r18 (2026-08-27). K4 at the FULLY GENERIC weight: l0, l1, l2, x all indeterminate (no normalisation).
// Same construction as en_r17_k4_symbolic.m (Theorem D1 model Y^2 = X^3 - 27 I X - 27 J, 2-torsion form a = 3 xi, b = 3 xi^2 - 27 I,
// Q2 = R[z]/(z^2 - D), KS(al,be), u = c (x-i)/(x+i), m via norm / half-trace). New tests:
//  (H1) the r17 displayed closed form m = +-3 i (l1/l0)^2 (1-al)(x+i)^2 (degree 0 in lambda)  -- expected FALSE
//  (H2) the homogeneous closed form   m = +-3 i  l1^2/l0  (1-al)(x+i)^2 (degree 1 in lambda)  -- expected TRUE
//  (H3) symbolic rescale lambda -> c lambda (c = 2): a -> c^2 a, b -> c^4 b, m -> +- c m (sqrt D -> c^2 sqrt D since D has degree 4)
// Planted control c_u -> 2 c_u (must fail). ASCII only. Anchor EN-R18-K4S.
SetColumns(0);
print "EN-R18-K4S START";
Qy<y> := PolynomialRing(Rationals()); K<i> := NumberField(y^2 + 1);
R<l0, l1, l2, x> := RationalFunctionField(K, 4);
D := &*[ l0 + e1*l1 + e2*l2 : e1 in [1,-1], e2 in [1,-1] ];
Rt<t> := PolynomialRing(R);
P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
q := (Qb + 2*P)*(Qb - 2*P);
cs := Coefficients(q); while #cs lt 5 do Append(~cs, R!0); end while;
a0 := cs[1]; a1 := cs[2]; a2 := cs[3]; a3 := cs[4]; a4 := cs[5];
I := 12*a4*a0 - 3*a3*a1 + a2^2;
J := 72*a4*a2*a0 + 9*a3*a2*a1 - 27*a4*a1^2 - 27*a0*a3^2 - 2*a2^3;
RX<XX> := PolynomialRing(R);
cub := XX^3 - 27*I*XX - 27*J;
fc := Factorization(cub);
print "EN-R18-K4S cubic factor degrees over Q(i)(l0,l1,l2,x): ", Sprint([ Degree(f[1]) : f in fc ]);
lin := [ f[1] : f in fc | Degree(f[1]) eq 1 ];
print "EN-R18-K4S exactly one rational root xi (T2): ", #lin eq 1;
xi := -Coefficient(lin[1], 0)/Coefficient(lin[1], 1);
aa := 3*xi; bb := 3*xi^2 - 27*I;
print "EN-R18-K4S shift check xi^3 - 27 I xi - 27 J = 0: ", xi^3 - 27*I*xi - 27*J eq 0, " ; j preserved: ", (256*(aa^2 - 3*bb)^3/(bb^2*(aa^2 - 4*bb))) eq (6912*I^3/(4*I^3 - J^2));
// homogeneity of the model itself (Lemma D2-scale in the 2-torsion form)
c2 := R!2;
sc := func< f | Evaluate(f, [c2*l0, c2*l1, c2*l2, x]) >;
print "EN-R18-K4S I, J homogeneous of degree 4, 6: ", sc(I) eq 2^4*I, sc(J) eq 2^6*J, " ; a, b homogeneous of degree 2, 4: ", sc(aa) eq 2^2*aa, sc(bb) eq 2^4*bb, " ; D homogeneous of degree 4: ", sc(D) eq 2^4*D;
Rz<z> := PolynomialRing(R);
Q2<s> := quo< Rz | z^2 - D >;
print "EN-R18-K4S D not a square in R: ", not IsSquare(D);
print "EN-R18-K4S disc q_lambda == D: ", (l1^2 + l2^2 - l0^2)^2 - 4*l1^2*l2^2 eq D;
S := (l1^2 + l2^2 - l0^2)/l1^2;
roots := [ (Q2!S + s/l1^2)/2, (Q2!S - s/l1^2)/2 ];
print "EN-R18-K4S both roots satisfy q_lambda: ", &and[ l1^2*r^2 - (l1^2+l2^2-l0^2)*r + l2^2 eq 0 : r in roots ];
xi2 := Q2!i; xq := Q2!x;
// rescale on Q2: p + q s  ->  p(2l) + q(2l) * 4 s   (sqrt(D(2l)) = sqrt(16 D) = 4 sqrt D)
scQ := function(w) wc := Eltseq(w); while #wc lt 2 do Append(~wc, R!0); end while; return Q2!sc(wc[1]) + (Q2!sc(wc[2]))*4*s; end function;
nok := 0; nctl := 0; nold := 0; nnew := 0; nhom := 0;
for ord in [[1,2],[2,1]] do
  al := roots[ord[1]]; be := roots[ord[2]];
  for scale in [1, 2] do
    c := scale*xi2*(Q2!(l1/l0))*(1 - be);
    uu := c*(xq - xi2)/(xq + xi2);
    A := (al-1)^2*uu^4 - 2*(al+1)*(be+1)*uu^2 + (be-1)^2; B := 16*al*be*uu^4;
    aq := Q2!aa; bq := Q2!bb;
    inv := (bq/aq^2) eq (B/A^2);
    r := aq/A;
    rc := Eltseq(r); while #rc lt 2 do Append(~rc, R!0); end while;
    p0 := rc[1]; p1 := rc[2];
    Nr := p0^2 - p1^2*D;
    okN, n := IsSquare(Nr);
    found := false; m := Q2!0;
    if okN then
      for sg in [1, -1] do
        ok0, u0 := IsSquare((p0 + sg*n)/2);
        if ok0 and u0 ne 0 then
          u1 := p1/(2*u0); w := Q2!u0 + (Q2!u1)*s;
          if w^2 eq r then found := true; m := w; break; end if;
        end if;
      end for;
      if not found and p1 eq 0 then ok0, u0 := IsSquare(p0); if ok0 then found := true; m := Q2!u0; end if; end if;
    end if;
    print "EN-R18-K4S ordering ", Sprint(ord), " scale ", scale, ": invariant b/a^2 = B/A^2: ", inv, " ; N(a/A) square: ", okN, " ; a/A = m^2, m in Q(lambda)(i,sqrt D)(x): ", found;
    if found then
      RXY<X, Y> := PolynomialRing(Q2, 2);
      Fo := Y^2 - X*(X^2 + aq*X + bq); Fk := Y^2 - X*(X^2 + A*X + B);
      iso := (aq eq m^2*A) and (bq eq m^4*B) and (Evaluate(Fo, [m^2*X, m^3*Y]) eq m^6*Fk) and (Evaluate(Fk, [X/m^2, Y/m^3]) eq Fo/m^6);
      mold := 3*xi2*(Q2!(l1/l0))^2*(1 - al)*(xq + xi2)^2;
      mnew := 3*xi2*(Q2!(l1^2/l0))*(1 - al)*(xq + xi2)^2;
      old := (m eq mold) or (m eq -mold);
      new := (m eq mnew) or (m eq -mnew);
      // (H3) rescale: A, B, u are ratio-only => invariant; m(2l) must be +-2 m(l)
      m2 := scQ(m); Ainv := scQ(A) eq A; Binv := scQ(B) eq B;
      hom := (m2 eq 2*m) or (m2 eq -2*m);
      deg0 := (m2 eq m) or (m2 eq -m);
      mc := Eltseq(m); while #mc lt 2 do Append(~mc, R!0); end while;
      print "EN-R18-K4S ordering ", Sprint(ord), " scale ", scale, ": a = m^2 A, b = m^4 B, both substitutions: ", iso, " ; m = p + q sqrt(D), p = ", Sprint(mc[1]), " ; q = ", Sprint(mc[2]);
      print "EN-R18-K4S ordering ", Sprint(ord), " scale ", scale, ": (H1) r17 displayed m = +-3i(l1/l0)^2(1-al)(x+i)^2: ", old, " ; (H2) homogeneous m = +-3i l1^2/l0 (1-al)(x+i)^2: ", new, " ; (H3) A, B invariant under lambda -> 2 lambda: ", Ainv and Binv, " ; m(2 lambda) = +-2 m(lambda): ", hom, " ; m(2 lambda) = +-m(lambda): ", deg0;
      if scale eq 1 and inv and iso then nok +:= 1; end if;
      if scale eq 2 and inv and iso then nctl +:= 1; end if;
      if scale eq 1 and old then nold +:= 1; end if;
      if scale eq 1 and new then nnew +:= 1; end if;
      if scale eq 1 and hom then nhom +:= 1; end if;
    end if;
  end for;
end for;
print "EN-R18-K4S VERDICT: fully generic weight (l0,l1,l2 indeterminate), both orderings: a = m^2 A, b = m^4 B: ", nok eq 2, " ; r17 displayed closed form holds: ", nold eq 2, " (expect false) ; homogeneous closed form m = +-3i l1^2/l0 (1-al)(x+i)^2 holds: ", nnew eq 2, " (expect true) ; m(2 lambda) = +-2 m(lambda): ", nhom eq 2, " ; planted control c -> 2c passes ", nctl, " (expect 0)";
print "EN-R18-K4S DONE";

quit;
