// en_r5_ws_curve_v3.m -- ben5 certificate v3 (1 parameter; v2 + variable name u restored after the census, done-lines joined): Lemma D2-GR-prime structure (v8) lifted from the DVR Z[i]_P to the DVR
// R_2 = O_{C,(1,3,7)} of the curve C: lambda = (1,3,7) + u*(0,1,0) in weight space, i.e. generic fibre over F = Q(i)(u) (eta_C) and
// special fibre at u = 0 (= X_(1,3,7) over K = Q(i)). The 13-reduction predicate of v8 is replaced by the specialisation u -> 0.
// Same hypersurface formulation as v8: every chart is a hypersurface in A^3, strict transform = exact division by T^m.
// Per chart the four predicates of ledger/GR_PHASE_MINUS1.md sec 3.2 item 4:
//   (a) m over F == m at u = 0;  (b) lcm of the coefficient denominators of Wt as a polynomial in u, nonzero at u = 0 (u-integrality);
//   (c) Wt (x) kappa(u=0) == strict transform of the (1,3,7) chart (commutation; the K side is the char-0 side of v8, same centres);
//   (d) singular locus of the F-fibre (in U) empty at the end (Jacobian criterion, transported points + points on E), same for u = 0.
// Design B (ledger GR_PHASE_MINUS1 sec 3.3): the load-bearing predicates are (a)(b)(c), spec(Wt) != 0, and the centres; the generic-fibre
// Jacobian check (d) over F is computed here as well (informative under B; load-bearing under the direct route). Every polynomial is
// printed through Sprint so that each predicate line is ONE line (Magma inserts a newline after a bare polynomial argument).
// CENTRE lines are machine-readable for the Sage checker leg. Anchor EN-R5-WS (predicate lines only). ASCII only.
SetColumns(0);
print "EN-R5-WS START curve v3 (F = Q(i)(u), lambda = (1, 3+u, 7); special fibre u = 0 = (1,3,7) over Q(i); two opens U+ / U-)";
K<i> := QuadraticField(-1);
F<u> := RationalFunctionField(K);
Pu<uu> := PolynomialRing(K);
function specF(c)   // F -> K, u -> 0 (c must be u-integral at u = 0)
  n := Numerator(c); d := Denominator(c);
  d0 := Evaluate(d, K!0); assert d0 ne 0;
  return Evaluate(n, K!0) / d0;
end function;
function pstr(p) return "[" cat Join([Sprint(c) : c in p], ",") cat "]"; end function;
function lstr(L) return "[" cat Join([pstr(p) : p in L], ";") cat "]"; end function;
function weier(Fld, l0, l1, l2)
  Fx<x0> := PolynomialRing(Fld); Fxt<t> := PolynomialRing(Fx);
  Pq := l0*x0*(1+t^2) + l1*t*(1+x0^2); Qb := l2*(1+x0^2)*(1+t^2);
  q := (Qb+2*Pq)*(Qb-2*Pq);
  a := Coefficient(q,4); b := Coefficient(q,3); c := Coefficient(q,2); d := Coefficient(q,1); e := Coefficient(q,0);
  Iq := 12*a*e - 3*b*d + c^2;
  Jq := 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*b^2*e - 2*c^3;
  R<X,Y,x> := PolynomialRing(Fld, 3);
  W := Y^2 - X^3 - Evaluate(-27*Iq, x)*X - Evaluate(-27*Jq, x);
  return R, W, Degree(Iq), Degree(Jq);
end function;
RF, WF, dI, dJ := weier(F, F!1, F!3 + u, F!7);
RK, WK, dIK, dJK := weier(K, K!1, K!3, K!7);
AssignNames(~Pu, ["u"]);
print "EN-R5-WS model W = Y^2 - X^3 - A4(x) X - A6(x) over F and over K; deg I, J over F:", dI, dJ, " over K:", dIK, dJK;
// ---------- helpers (ideal-theoretic; the same code runs over F and over K) ----------
function specpoly(f)   // RF -> RK coefficientwise via specF
  cs, ms := CoefficientsAndMonomials(f);
  g := RK!0;
  for j in [1..#cs] do
    ex := Exponents(ms[j]);
    g +:= specF(cs[j]) * RK.1^ex[1] * RK.2^ex[2] * RK.3^ex[3];
  end for;
  return g;
end function;
function denlcm(f)   // lcm of the coefficient denominators of f in RF, as an element of K[u]
  D := Pu!1;
  for cc in Coefficients(f) do D := Lcm(D, Pu!Denominator(cc)); end for;
  return D;
end function;
function facstr(D)   // factorisation of D in K[u] as one string
  if Degree(D) le 0 then return "[]"; end if;
  fa := Factorization(D);
  return "[" cat Join(["<" cat Sprint(f[1]) cat "," cat Sprint(f[2]) cat ">" : f in fa], ";") cat "]";
end function;
function zeropts(R, eqs)
  // zero-dimensional part: returns <dim, list of rational points of the degree-1 components, all components rational?>
  I := ideal<R | eqs>;
  dI := Dimension(I);
  if dI lt 0 then return <dI, [], true>; end if;
  if dI gt 0 then return <dI, [], false>; end if;
  comps := RadicalDecomposition(I);
  pts := []; allrat := true;
  for J in comps do
    if QuotientDimension(J) ne 1 then allrat := false; continue; end if;
    Append(~pts, [BaseRing(R)!NormalForm(R.l, J) : l in [1..3]]);
  end for;
  return <dI, pts, allrat>;
end function;
function singpoints(R, f)
  return zeropts(R, [f, Derivative(f,1), Derivative(f,2), Derivative(f,3)]);
end function;
function singonE(R, f, j)
  return zeropts(R, [f, Derivative(f,1), Derivative(f,2), Derivative(f,3), R.j]);
end function;
function transport(pts, pt, j)
  out := [];
  others := [l : l in [1..3] | l ne j];
  for p in pts do
    if p eq pt then continue; end if;
    z := [p[l] - pt[l] : l in [1..3]];
    if z[j] eq 0 then continue; end if;
    Fp := Parent(z[1]);
    np := [Fp!0, Fp!0, Fp!0]; np[j] := z[j];
    for l in others do np[l] := z[l]/z[j]; end for;
    Append(~out, np);
  end for;
  return out;
end function;
function blowup_charts(f, R, pt)
  out := [];
  for j in [1..3] do
    sub := [R!0, R!0, R!0];
    others := [l : l in [1..3] | l ne j];
    T := R.j;
    sub[j] := T + pt[j];
    sub[others[1]] := T*R.(others[1]) + pt[others[1]];
    sub[others[2]] := T*R.(others[2]) + pt[others[2]];
    fc := Evaluate(f, sub);
    m := 0;
    while fc ne 0 and IsDivisibleBy(fc, T) do fc := fc div T; m +:= 1; end while;
    Append(~out, <j, fc, m>);
  end for;
  return out;
end function;
// ---------- census over F and over K (stage01 analogue on the curve): Disc, residual, infinity, four charts ----------
procedure census(Fld, l1v, tag, i0)
  Fx<xc> := PolynomialRing(Fld); Fxt<tc> := PolynomialRing(Fx);
  Pq := 1*xc*(1+tc^2) + l1v*tc*(1+xc^2); Qb := 7*(1+xc^2)*(1+tc^2);
  q := (Qb+2*Pq)*(Qb-2*Pq);
  a := Coefficient(q,4); b := Coefficient(q,3); c := Coefficient(q,2); d := Coefficient(q,1); e := Coefficient(q,0);
  Iq := 12*a*e - 3*b*d + c^2; Jq := 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*b^2*e - 2*c^3;
  A4 := -27*Iq; A6 := -27*Jq;
  Disc := -16*(4*A4^3 + 27*A6^2); D1 := 4*Iq^3 - Jq^2;
  print "EN-R5-WS census", tag, " Disc == 2^4*3^9*(4I^3-J^2):", Disc eq 2^4*3^9*D1, " deg Disc =", Degree(Disc), " (24 => fibre at x=infinity good)";
  ok, rem := IsDivisibleBy(D1, 110592*l1v^4*7^4*(xc^2+1)^8);
  print "EN-R5-WS census", tag, " (4I^3-J^2) divisible by 110592*l1^4*l2^4*(x^2+1)^8:", ok, " residual degree:", Degree(rem), " residual squarefree:", IsSquarefree(rem), " Res(residual, x^2+1) nonzero:", Resultant(rem, xc^2+1) ne 0;
  print "EN-R5-WS census", tag, " residual factorisation:", "[" cat Join(["<" cat Sprint(f[1]) cat "," cat Sprint(f[2]) cat ">" : f in Factorization(rem)], ";") cat "]";
  print "EN-R5-WS census", tag, " leading coefficient of Disc:", Sprint(LeadingCoefficient(Disc)), " I(i):", Sprint(Evaluate(Iq, i0)), " I(-i):", Sprint(Evaluate(Iq, -i0)), " (units: v(c4)=0 on Sigma)";
  print "EN-R5-WS census", tag, " Res(residual, x^2+1):", Sprint(Resultant(rem, xc^2+1));
  // node X-coordinate on x^2+1=0: c = -3 A6/(2 A4) mod (x^2+1)
  m := xc^2+1; g, s, tt := XGCD(A4 mod m, m);
  invA4 := (s * (1/Fld!g)) mod m;
  c0 := ((-3/2) * A6 * invA4) mod m;
  print "EN-R5-WS census", tag, " node X-coordinate c(x) on x^2+1=0:", Sprint(c0), " cubic(c)=cubic'(c)=0 on Sigma:", ((c0^3 + A4*c0 + A6) mod m) eq 0, ((3*c0^2 + A4) mod m) eq 0;
  // four charts: affine (x,X,Y), zero-section (Y=1), infinity (w=1/x), infinity zero-section
  R3<X3,Y3,x3> := PolynomialRing(Fld, 3);
  W3 := Y3^2 - X3^3 - Evaluate(A4, x3)*X3 - Evaluate(A6, x3);
  Wz := Y3 - X3^3 - Evaluate(A4, x3)*X3*Y3^2 - Evaluate(A6, x3)*Y3^3;     // (X, Z, x) with Y = 1, Z = Y3 here
  A4inf := Fx!(Reverse(Coefficients(A4)) cat [0 : k in [1..8-Degree(A4)]]);
  A6inf := Fx!(Reverse(Coefficients(A6)) cat [0 : k in [1..12-Degree(A6)]]);
  Winf := Y3^2 - X3^3 - Evaluate(A4inf, x3)*X3 - Evaluate(A6inf, x3);
  Winfz := Y3 - X3^3 - Evaluate(A4inf, x3)*X3*Y3^2 - Evaluate(A6inf, x3)*Y3^3;
  print "EN-R5-WS census", tag, " Disc at infinity (w=0):", Sprint(Evaluate(-16*(4*A4inf^3+27*A6inf^2), 0)), " nonzero:", Evaluate(-16*(4*A4inf^3+27*A6inf^2), 0) ne 0;
  for ch in [<"chart(x,X,Y)", W3>, <"chart(x,X,Z;Y=1)", Wz>, <"chart(w,X,Y)", Winf>, <"chart(w,X,Z;Y=1)", Winfz>] do
    I := ideal<R3 | [ch[2], Derivative(ch[2],1), Derivative(ch[2],2), Derivative(ch[2],3)]>;
    dI := Dimension(I);
    pts := "[]";
    if dI eq 0 then
      comps := RadicalDecomposition(I);
      pts := "[" cat Join(["[" cat Join([Sprint(Fld!NormalForm(R3.l, J)) : l in [1..3]], ",") cat "]" : J in comps | QuotientDimension(J) eq 1], ";") cat "]";
      print "EN-R5-WS census", tag, " stage0", ch[1], " singular subscheme dim=", dI, " #components", #comps, " all degree 1:", &and[QuotientDimension(J) eq 1 : J in comps], " points:", pts;
    else
      print "EN-R5-WS census", tag, " stage0", ch[1], " singular subscheme dim=", dI;
    end if;
  end for;
end procedure;
tcen := Cputime();
census(F, F!3 + u, "generic(F)", F!i);
census(K, K!3, "special(K)", i);
print "EN-R5-WS census time", Cputime(tcen);
AssignNames(~Pu, ["u"]);
// ---------- stage 0 ----------
tstart := Cputime();
s0 := singpoints(RF, WF); s0K := singpoints(RK, WK);
print "EN-R5-WS stage0: sing dim generic(F)", s0[1], " points", lstr(s0[2]), " all F-rational:", s0[3], " t=", Cputime(tstart);
print "EN-R5-WS stage0: sing dim special(K)", s0K[1], " points", lstr(s0K[2]), " all K-rational:", s0K[3];
print "EN-R5-WS stage0: specialisations (u=0) of the generic singular points == special singular points:", Seqset([[specF(cc) : cc in p] : p in s0[2]]) eq Seqset(s0K[2]);
print "EN-R5-WS stage0: lcm denominator of W over K[u]:", Sprint(denlcm(WF));
grand := true; totalblow := 0; totalleaves := 0; denoms := {Pu | };
for sec in [1, -1] do
  print "EN-R5-WS ===== section x =", sec, "* i : open U = { x +", sec, "* i != 0 } =====";
  function keepF(p, back) return Evaluate(back[3], p) + F!(sec*i) ne 0; end function;
  function keepK(p, backK) return Evaluate(backK[3], p) + sec*i ne 0; end function;
  back0 := [RF.1, RF.2, RF.3]; back0K := [RK.1, RK.2, RK.3];
  p0 := [p : p in s0[2] | keepF(p, back0)]; p0K := [p : p in s0K[2] | keepK(p, back0K)];
  print "EN-R5-WS section", sec, " stage0 points in U: generic", lstr(p0), " special", lstr(p0K);
  work := [<"C", WF, WK, <0, p0, true>, <0, p0K, true>, back0, back0K>];
  finished := 0;
  stage := 0; maxstage := 8; nblow := 0;
  while #work gt 0 and stage lt maxstage do
    stage +:= 1;
    newwork := [];
    for item in work do
      lab := item[1]; fF := item[2]; fK := item[3]; sF := item[4]; sK := item[5]; back := item[6]; backK := item[7];
      assert sF[3];
      assert #sF[2] eq 1 and #sK[2] eq 1;   // exactly one singular point per chart in U (one A_n chain)
      pt := sF[2][1];
      ptK := [specF(cc) : cc in pt];
      print "EN-R5-WS CENTRE sec=", sec, " stage=", stage, " chart=", lab, " pt=", pstr(pt);
      print "EN-R5-WS section", sec, " stage", stage, " chart", lab, " blowing up generic", pstr(pt), " (u=0:", pstr(ptK), ")  special centre == v8 char0 centre:", ptK eq sK[2][1], " special centre:", pstr(sK[2][1]);
      assert ptK eq sK[2][1];
      chF := blowup_charts(fF, RF, pt);
      chK := blowup_charts(fK, RK, ptK);
      nblow +:= 1;
      for j in [1..3] do
        ftF := chF[j][2]; mF := chF[j][3];
        ftK := chK[j][2]; mK := chK[j][3];
        newlab := lab cat IntegerToString(j);
        D := denlcm(ftF);
        integral := Evaluate(D, K!0) ne 0;
        assert integral;
        Include(~denoms, D);
        spft := specpoly(ftF);
        commute := (spft eq ftK) and (mK eq mF);
        others := [l : l in [1..3] | l ne j];
        subF := [RF!0, RF!0, RF!0]; subF[j] := RF.j + pt[j]; for l in others do subF[l] := RF.j*RF.l + pt[l]; end for;
        subK := [RK!0, RK!0, RK!0]; subK[j] := RK.j + ptK[j]; for l in others do subK[l] := RK.j*RK.l + ptK[l]; end for;
        nback := [Evaluate(bb, subF) : bb in back]; nbackK := [Evaluate(bb, subK) : bb in backK];
        eF := singonE(RF, ftF, j); eK := singonE(RK, spft, j);
        assert eF[1] le 0 and eK[1] le 0;
        trF := transport(sF[2], pt, j); trK := transport(sK[2], ptK, j);
        ptsF := [p : p in SetToSequence(Seqset(trF cat eF[2])) | keepF(p, nback)];
        ptsK := [p : p in SetToSequence(Seqset(trK cat eK[2])) | keepK(p, nbackK)];
        print "EN-R5-WS section", sec, " stage", stage, " chart", newlab, " m generic/special:", mF, mK, " Wt u-integral (denominator nonzero at u=0):", integral, " denominator lcm factorisation:", facstr(D), " spec(Wt) nonzero:", spft ne 0, " spec(Wt) == (1,3,7) strict transform (commutation):", commute, " sing on E dims", eF[1], eK[1], " #sing pts in U generic/special:", #ptsF, #ptsK, " t=", Cputime(tstart);
        grand := grand and commute and integral and (spft ne 0);
        if #ptsF gt 0 or #ptsK gt 0 then
          print "EN-R5-WS section", sec, " stage", stage, " chart", newlab, " sing points generic:", lstr(ptsF), " special:", lstr(ptsK), " specialisations match:", Seqset([[specF(cc) : cc in p] : p in ptsF]) eq Seqset(ptsK);
          Append(~newwork, <newlab, ftF, spft, <0, ptsF, eF[3]>, <0, ptsK, eK[3]>, nback, nbackK>);
        else
          finished +:= 1;
        end if;
      end for;
    end for;
    work := newwork;
    print "EN-R5-WS section", sec, " stage", stage, " done: charts still singular in U:", "[" cat Join([w[1] : w in work], ",") cat "]", " smooth leaf charts so far:", finished, " t=", Cputime(tstart);
  end while;
  print "EN-R5-WS section", sec, " final: blow-ups", nblow, " charts still singular:", #work, " smooth leaf charts:", finished;
  grand := grand and (#work eq 0);
  totalblow +:= nblow; totalleaves +:= finished;
end for;
irr := {Pu | };
for D in denoms do if Degree(D) gt 0 then for f in Factorization(D) do Include(~irr, f[1]); end for; end if; end for;
irrs := Sort(SetToSequence(irr), func<a,b | Degree(a) - Degree(b)>);
print "EN-R5-WS irreducible denominator factors along C (define U-prime cap C):", "[" cat Join([Sprint(f) : f in irrs], ";") cat "]";
print "EN-R5-WS values of the irreducible denominator factors at u=0 (all nonzero = (1,3,7) in U-prime):", "[" cat Join([Sprint(Evaluate(f, K!0)) : f in irrs], ";") cat "]", &and[Evaluate(f, K!0) ne 0 : f in irrs];
print "EN-R5-WS ALL SMOOTH (both opens, generic fibre over Q(i)(u) and special fibre u=0, all commutation predicates):", grand, " total blow-ups", totalblow, " leaf charts", totalleaves, " total time", Cputime(tstart);
print "EN-R5-WS CURVE V3 DONE";
quit;
