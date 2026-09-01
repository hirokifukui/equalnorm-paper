// en_r17_k4_symbolic.m -- r17 (2026-08-27), K4 at the GENERIC weight (GPT R16 items 55-68). Normalisation l0 = 1 (Lemma D2-scale), l1 = m1, l2 = m2 indeterminates.
// Base R = Q(i)(m1, m2, x); Q2 = R[z]/(z^2 - D), D = wall product (not a square in R), so Q2 = Q(lambda)(i, sqrt(D))(x) as a field (quotient-ring arithmetic).
// Our fibration J_lambda: the quartic q(t; x) = (Qb + 2P)(Qb - 2P) in t; its Jacobian is the Theorem D1 model Y^2 = X^3 - 27 I X - 27 J with I, J the invariants of the
// binary quartic (I = 12 a4 a0 - 3 a3 a1 + a2^2, J = 72 a4 a2 a0 + 9 a3 a2 a1 - 27 a4 a1^2 - 27 a0 a3^2 - 2 a2^3). T2 = the rational 2-torsion: xi = root of X^3 - 27 I X - 27 J
// in R (factorisation over R). 2-torsion form: a = 3 xi, b = 3 xi^2 - 27 I. KS(al, be) with al, be = (S +- sqrt(D)/l1^2 ... ) the roots of q_lambda, c = i (l1/l0)(1 - be),
// u = c (x - i)/(x + i). Tests: (i) b/a^2 = B/A^2 in Q2; (ii) a/A = m^2 with m in Q2, m found via the norm N(a/A) in R and the half-trace (a/A = p0 + p1 s => m = u0 + u1 s, u0^2 = (p0 +- sqrt N)/2);
// (iii) a = m^2 A, b = m^4 B and KS->our by substitution. Both orderings. Planted control: c -> 2c. ASCII only. Anchor EN-R17-K4S.
SetColumns(0);
print "EN-R17-K4S START";
Qy<y> := PolynomialRing(Rationals()); K<i> := NumberField(y^2 + 1);
R<m1, m2, x> := RationalFunctionField(K, 3);
l0 := R!1; l1 := m1; l2 := m2;
D := &*[ l0 + e1*l1 + e2*l2 : e1 in [1,-1], e2 in [1,-1] ];
// quartic in t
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
print "EN-R17-K4S cubic X^3 - 27 I X - 27 J over Q(i)(m1,m2,x): factor degrees ", [ Degree(f[1]) : f in fc ];
lin := [ f[1] : f in fc | Degree(f[1]) eq 1 ];
print "EN-R17-K4S exactly one rational root xi (the 2-torsion section T2): ", #lin eq 1;
xi := -Coefficient(lin[1], 0)/Coefficient(lin[1], 1);
aa := 3*xi; bb := 3*xi^2 - 27*I;
print "EN-R17-K4S 2-torsion form Y^2 = X (X^2 + a X + b): a, b in R; shift check xi^3 - 27 I xi - 27 J = 0: ", xi^3 - 27*I*xi - 27*J eq 0, " ; j preserved: ", (256*(aa^2 - 3*bb)^3/(bb^2*(aa^2 - 4*bb))) eq (6912*I^3/(4*I^3 - J^2));
// the quadratic extension
Rz<z> := PolynomialRing(R);
Q2<s> := quo< Rz | z^2 - D >;
print "EN-R17-K4S D = wall product is not a square in R (Q2 is a field): ", not IsSquare(D);
S := (l1^2 + l2^2 - l0^2)/l1^2;   // al + be
// roots of q_lambda: l1^2 z^2 - (l1^2+l2^2-l0^2) z + l2^2 : z = (S +- sqrt(disc)/l1^2)/2 with disc = D (disc q = l1^4 S^2 - 4 l1^2 l2^2 = D)
print "EN-R17-K4S disc q_lambda == D: ", (l1^2 + l2^2 - l0^2)^2 - 4*l1^2*l2^2 eq D;
roots := [ (Q2!S + s/l1^2)/2, (Q2!S - s/l1^2)/2 ];
zq := PolynomialRing(Q2).1;
print "EN-R17-K4S both roots satisfy q_lambda: ", &and[ l1^2*r^2 - (l1^2+l2^2-l0^2)*r + l2^2 eq 0 : r in roots ];
xi2 := Q2!i; xq := Q2!x;
nok := 0; nctl := 0;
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
    Nr := p0^2 - p1^2*D;                       // norm of r from Q2 to R; r a square => Nr a square in R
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
    print "EN-R17-K4S ordering ", Sprint(ord), " scale ", scale, ": invariant b/a^2 = B/A^2: ", inv, " ; N(a/A) square in R: ", okN, " ; a/A = m^2 with m in Q(lambda)(i,sqrt(D))(x): ", found;
    if found then
      RXY<X, Y> := PolynomialRing(Q2, 2);
      Fo := Y^2 - X*(X^2 + aq*X + bq); Fk := Y^2 - X*(X^2 + A*X + B);
      iso := (aq eq m^2*A) and (bq eq m^4*B) and (Evaluate(Fo, [m^2*X, m^3*Y]) eq m^6*Fk) and (Evaluate(Fk, [X/m^2, Y/m^3]) eq Fo/m^6);
      mc := Eltseq(m); while #mc lt 2 do Append(~mc, R!0); end while;
      print "EN-R17-K4S ordering ", Sprint(ord), " scale ", scale, ": a = m^2 A, b = m^4 B, KS->our (m^2X,m^3Y) and our->KS (m^-2X,m^-3Y) by substitution: ", iso, " ; m = p + q sqrt(D) with p = ", Sprint(mc[1]), " and q = ", Sprint(mc[2]);
      mexp := 3*xi2*(Q2!(l1/l0))^2*(1 - al)*(xq + xi2)^2;    // closed form read off the output: m = 3 i (l1/l0)^2 (1 - al) (x + i)^2, up to sign
      print "EN-R17-K4S ordering ", Sprint(ord), " scale ", scale, ": closed form m = +- 3 i (l1/l0)^2 (1 - al) (x + i)^2 (on the Theorem D1 model Y^2 = X^3 - 27 I X - 27 J): ", (m eq mexp) or (m eq -mexp), " ; identity (l0^2 + l1^2 - l2^2 - sqrt D)(l0^2 + l1^2 - l2^2 + sqrt D) = 4 l0^2 l1^2: ", (l0^2 + l1^2 - l2^2)^2 - D eq 4*l0^2*l1^2;
      if scale eq 1 and inv and iso then nok +:= 1; end if;
      if scale eq 2 and inv and iso then nctl +:= 1; end if;
    end if;
  end for;
end for;
print "EN-R17-K4S VERDICT: generic weight, both orderings: b/a^2 = B/A^2, a = m^2 A, b = m^4 B with m in Q(lambda)(i, sqrt(D))(x): ", nok eq 2, " ; planted control c -> 2c passes ", nctl, " (expect 0)";
print "EN-R17-K4S DONE";
