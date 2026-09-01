// en_r5_gr_resolution_v6.m -- Lemma D2-GR-prime: explicit relative resolution of the Weierstrass model of J_(1,3,7) over the DVR
// A = Z[i]_P, P = (3+2i) | 13 (residue field F_13, i -> 5), by successive blow-ups at the singular points of the generic fibre.
// HYPERSURFACE FORMULATION: every chart is a hypersurface in A^3 (blow-up of a K-rational point = origin after translation, three
// charts, strict transform = exact division by T^m). Flat model = V(Wt) with Wt in A[vars]; its special fibre = V(Wt mod P);
// commutation predicate: T does not divide (Wt mod P)  <=>  special fibre of the flat model = F_13 strict transform.
// Smoothness of both fibres by the Jacobian criterion. Anchor EN-R5-GR (predicate lines). ASCII only.
SetColumns(0);
SetColumns(0);
print "EN-R5-GR START resolution v9 = v8 + exceptional-divisor factorisation lines (EN-R6-EXC, r6; predicates of v8 unchanged) (hypersurface charts over Q(i) and F_13; the two sections are resolved separately on the opens U+ = {x+i != 0}, U- = {x-i != 0}; singular points = transported old points + new points on E)";
l0 := 1; l1 := 3; l2 := 7;
K<i> := QuadraticField(-1);
OK := MaximalOrder(K);
dec := Decomposition(OK, 13);
P := dec[1][1]; kres, redmap := ResidueClassField(P);
if redmap(OK!i) ne kres!5 then P := dec[2][1]; kres, redmap := ResidueClassField(P); end if;
print "EN-R5-GR prime P over 13 with i -> 5:", redmap(OK!i) eq kres!5, " P =", P;
k := GF(13);
function redK(c)   // K -> F_13 via P (c must be P-integral); c = n/d with d a rational integer prime to 13
  assert Valuation(c, P) ge 0;
  d := Denominator(c);
  assert d mod 13 ne 0;
  n := OK!(c*d);
  return (k!Integers()!redmap(n)) / (k!d);
end function;
Zx<x0> := PolynomialRing(Integers()); Zxt<t> := PolynomialRing(Zx);
Pq := l0*x0*(1+t^2) + l1*t*(1+x0^2); Qb := l2*(1+x0^2)*(1+t^2);
q := (Qb+2*Pq)*(Qb-2*Pq);
a := Coefficient(q,4); b := Coefficient(q,3); c := Coefficient(q,2); d := Coefficient(q,1); e := Coefficient(q,0);
Iq := 12*a*e - 3*b*d + c^2;
Jq := 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*b^2*e - 2*c^3;
A4 := -27*Iq; A6 := -27*Jq;
RK<X,Y,x> := PolynomialRing(K, 3);
Rk<Xk,Yk,xk> := PolynomialRing(k, 3);
WK := Y^2 - X^3 - Evaluate(A4, x)*X - Evaluate(A6, x);
Wk := Yk^2 - Xk^3 - Evaluate(A4, xk)*Xk - Evaluate(A6, xk);
print "EN-R5-GR model W = Y^2 - X^3 - A4(x) X - A6(x), A4 = -27 I, A6 = -27 J, deg I, J =", Degree(Iq), Degree(Jq);
// ---------- helpers ----------
function redpoly(f)   // RK -> Rk coefficientwise via redK
  cs, ms := CoefficientsAndMonomials(f);
  g := Rk!0;
  for j in [1..#cs] do
    ex := Exponents(ms[j]);
    g +:= redK(cs[j]) * Xk^ex[1] * Yk^ex[2] * xk^ex[3];
  end for;
  return g;
end function;
function singpoints(F, R, f)
  // singular points of the hypersurface f = 0 in A^3 over field F: returns <dim, list of rational points (as sequences), all rational?>
  Am := AffineSpace(F, 3); PF := CoordinateRing(Am);
  S := Scheme(Am, [PF!f]);
  Sg := SingularSubscheme(S);
  ds := Dimension(Sg);
  if ds lt 0 then return <ds, [], true>; end if;
  if ds gt 0 then return <ds, [], false>; end if;
  comps := PrimeComponents(Sg);
  pts := []; allrat := true;
  for C in comps do
    if Degree(C) ne 1 then allrat := false; continue; end if;
    rp := RationalPoints(C);
    for pt in rp do Append(~pts, [pt[1], pt[2], pt[3]]); end for;
  end for;
  return <ds, pts, allrat>;
end function;
function singonE(F, R, f, j)
  // singular points of f = 0 lying on the exceptional divisor T = R.j: solve f, df/dv (all three partials) with T = 0. Returns <dim, pts, allrational>
  T := R.j;
  eqs := [f, Derivative(f, 1), Derivative(f, 2), Derivative(f, 3), T];
  Am := AffineSpace(F, 3); PF := CoordinateRing(Am);
  S := Scheme(Am, [PF!g : g in eqs]);
  ds := Dimension(S);
  if ds lt 0 then return <ds, [], true>; end if;
  if ds gt 0 then return <ds, [], false>; end if;
  comps := PrimeComponents(S);
  pts := []; allrat := true;
  for C in comps do
    if Degree(C) ne 1 then allrat := false; continue; end if;
    for pt in RationalPoints(C) do Append(~pts, [pt[1], pt[2], pt[3]]); end for;
  end for;
  return <ds, pts, allrat>;
end function;
function transport(pts, pt, j)
  // old singular points other than pt, in the coordinates of chart j (T = z_j, v_l = z_l / T), keeping those with z_j != 0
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
  // blow up the origin after translating pt to 0: returns [<j, strict transform, m>] for j = 1..3
  out := [];
  v := [R.1, R.2, R.3];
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
// ---------- stage 0 ----------
s0 := singpoints(K, RK, WK); s0k := singpoints(k, Rk, Wk);
print "EN-R5-GR stage0: sing dim char0", s0[1], " points", s0[2], " all K-rational:", s0[3];
print "EN-R5-GR stage0: sing dim char13", s0k[1], " points", s0k[2];
print "EN-R5-GR stage0: reductions of the char0 singular points == char13 singular points:", Seqset([[redK(cc) : cc in p] : p in s0[2]]) eq Seqset(s0k[2]);
tstart := Cputime();
grand := true; totalblow := 0; totalleaves := 0;
for sec in [1, -1] do
  // open U_sec = { x + sec*i != 0 }: contains the section x = sec*i, excludes the other one. Points with x + sec*i = 0 are ignored.
  print "EN-R5-GR ===== section x =", sec, "* i : working on the open U = { x +", sec, "* i != 0 } =====";
  function keepK(p, back) return Evaluate(back[3], p) + sec*i ne 0; end function;
  function keepk(p, backk) return Evaluate(backk[3], p) + k!(5*sec) ne 0; end function;
  back0 := [X, Y, x]; back0k := [Xk, Yk, xk];
  p0 := [p : p in s0[2] | keepK(p, back0)]; p0k := [p : p in s0k[2] | keepk(p, back0k)];
  print "EN-R5-GR section", sec, " stage0 points in U: char0", p0, " char13", p0k;
  work := [<"C", WK, Wk, <0, p0, true>, <0, p0k, true>, back0, back0k>];
  finished := 0;
  stage := 0; maxstage := 8; nblow := 0;
  while #work gt 0 and stage lt maxstage do
    stage +:= 1;
    newwork := [];
    for item in work do
      lab := item[1]; fK := item[2]; fk := item[3]; sK := item[4]; sk := item[5]; back := item[6]; backk := item[7];
      assert sK[3];
      assert #sK[2] eq 1 and #sk[2] eq 1;   // exactly one singular point per chart in U (one A_n chain)
      pt := sK[2][1];
      ptk := [redK(cc) : cc in pt];
      print "EN-R5-GR section", sec, " stage", stage, " chart", lab, " blowing up", pt, " (mod P:", ptk, ")  singular mod P:", ptk eq sk[2][1];
      assert ptk eq sk[2][1];
      chK := blowup_charts(fK, RK, pt);
      chk := blowup_charts(fk, Rk, ptk);
      nblow +:= 1;
      for j in [1..3] do
        ftK := chK[j][2]; mK := chK[j][3];
        ftk := chk[j][2]; mk := chk[j][3];
        newlab := lab cat IntegerToString(j);
        cs := Coefficients(ftK);
        integral := &and[Valuation(cc, P) ge 0 : cc in cs];
        assert integral;
        redft := redpoly(ftK);
        commute := (redft eq ftk) and (mk eq mK);
        // coordinate maps back to (X, Y, x)
        others := [l : l in [1..3] | l ne j];
        subK := [RK!0, RK!0, RK!0]; subK[j] := RK.j + pt[j]; for l in others do subK[l] := RK.j*RK.l + pt[l]; end for;
        subk := [Rk!0, Rk!0, Rk!0]; subk[j] := Rk.j + ptk[j]; for l in others do subk[l] := Rk.j*Rk.l + ptk[l]; end for;
        nback := [Evaluate(bb, subK) : bb in back]; nbackk := [Evaluate(bb, subk) : bb in backk];
        eK := singonE(K, RK, ftK, j); ek := singonE(k, Rk, redft, j);
        assert eK[1] le 0 and ek[1] le 0;
        trK := transport(sK[2], pt, j); trk := transport(sk[2], ptk, j);
        ptsK := [p : p in SetToSequence(Seqset(trK cat eK[2])) | keepK(p, nback)];
        ptsk := [p : p in SetToSequence(Seqset(trk cat ek[2])) | keepk(p, nbackk)];
        // r6 (EN-R6-EXC): exceptional divisor of this chart, E = V(T) on the strict transform: factorisation of Wt|_{T=0} over K and over k
        eqK := Evaluate(ftK, j, 0); eqk := Evaluate(ftk, j, 0);
        facK := Factorization(eqK); fack := Factorization(eqk);
        print "EN-R6-EXC section", sec, " stage", stage, " chart", newlab, " E-components over K:", #facK, " degrees", Sprint([TotalDegree(ff[1]) : ff in facK]), " multiplicities", Sprint([ff[2] : ff in facK]), " over F13:", #fack, " degrees", Sprint([TotalDegree(ff[1]) : ff in fack]), " multiplicities", Sprint([ff[2] : ff in fack]), " Wt|_(T=0) over K:", Sprint(eqK);
        print "EN-R5-GR section", sec, " stage", stage, " chart", newlab, " m char0/char13:", mK, mk, " Wt P-integral:", integral, " red(Wt) nonzero:", redft ne 0, " red(Wt) == F13 strict transform (commutation):", commute, " sing on E dims", eK[1], ek[1], " #sing pts in U char0/char13:", #ptsK, #ptsk, " t=", Cputime(tstart);
        grand := grand and commute and integral and (redft ne 0);
        if #ptsK gt 0 or #ptsk gt 0 then
          print "EN-R5-GR section", sec, " stage", stage, " chart", newlab, " sing points char0:", ptsK, " char13:", ptsk, " reductions match:", Seqset([[redK(cc) : cc in p] : p in ptsK]) eq Seqset(ptsk);
          Append(~newwork, <newlab, ftK, redft, <0, ptsK, eK[3]>, <0, ptsk, ek[3]>, nback, nbackk>);
        else
          finished +:= 1;
        end if;
      end for;
    end for;
    work := newwork;
    print "EN-R5-GR section", sec, " stage", stage, " done: charts still singular in U:", [w[1] : w in work], " smooth leaf charts so far:", finished, " t=", Cputime(tstart);
  end while;
  print "EN-R5-GR section", sec, " final: blow-ups", nblow, " charts still singular:", #work, " smooth leaf charts:", finished;
  grand := grand and (#work eq 0);
  totalblow +:= nblow; totalleaves +:= finished;
end for;
print "EN-R5-GR ALL SMOOTH (both opens, both fibres, all commutation predicates):", grand, " total blow-ups", totalblow, " leaf charts", totalleaves, " total time", Cputime(tstart);
print "EN-R5-GR RESOLUTION DONE";
quit;
