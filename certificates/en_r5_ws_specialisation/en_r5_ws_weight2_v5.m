// en_r5_ws_weight2_v5.m -- ben5 main run (design B + order lemma; ledger GR_PHASE_MINUS1 sec 3.3/3.4): the R_1 step of the DVR chain.
// Base G = Q(i)(m1,m2) = function field of the normalised weight space {lambda_0 = 1}, lambda = (1, m1, m2) (Lemma D2-scale: J_{c lambda} ~= J_lambda).
// R_1 = O_{U',eta_C}, uniformiser m2 - 7, residue field F = Q(i)(u), u = m1 - 3 (the curve C: m2 = 7). s : G -> F (m1 -> 3+u, m2 -> 7) on R_1.
// ORDER LEMMA (sec 3.4): f in R_1[X,Y,x], pt in R_1^3 a singular point of V(f) (f(pt) = 0, grad f(pt) = 0), phi the blow-up substitution of chart j,
// fc = phi(f) = T^m Wt. Then T^2 | fc (no T^0, T^1 terms), s(fc) = phi_F(s(f)) (s is a ring hom), and if ord_T(s(fc)) = 2 (the F side, curve v3)
// then m = 2, Wt in R_1[T,v], s(Wt) = Wt_F (commutation), and s(Wt) != 0 (flatness). So at every chart the predicates (a) m, (b) integrality,
// (c) commutation, spec != 0 follow from: [F side] ord_T = 2 and the F-chart family (curve v3, [MCx2]); [G side] the centre is a singular point
// of the current G-chart with coordinates regular along C and s(centre) = the F-centre; and inductively the G-chart specialises to the F-chart.
// Hence: G-side Groebner (singular points on E) only where the F side is still singular (stages 1-3, 5 s in v1); at the leaf stage (stage 4)
// NO G-side blow-up is computed -- the eight stage-4 centres per section are verified as singular points of their stage-3 G-charts by evaluation.
// Stages 1-3 G-side blow-ups are still computed and their predicates printed directly (redundant with the order lemma; cheap).
// v1/v2/v4 stalled at stage 4 (fraction-field and integral blow-up substitutions over Q(i)(m1,m2) > 3 min per chart); v3 crashed (coercion).
// Anchor EN-R5-W2 (predicate lines). ASCII only.
SetColumns(0);
MAXSTAGE := 8;
print "EN-R5-W2 START weight2 v5 (G = Q(i)(m1,m2), lambda = (1,m1,m2); special fibre m2 = 7 over F = Q(i)(u), u = m1 - 3; two opens U+ / U-); MAXSTAGE =", MAXSTAGE;
K<i> := QuadraticField(-1);
G<m1,m2> := RationalFunctionField(K, 2);
F<u> := RationalFunctionField(K);
Pm<n1,n2> := PolynomialRing(K, 2);
Pu := PolynomialRing(K); AssignNames(~Pu, ["u"]);
function specG(c)   // G -> F, m1 -> 3+u, m2 -> 7 (c must be regular along C)
  n := Numerator(c); d := Denominator(c);
  ds := Evaluate(d, [F!3 + u, F!7]); assert ds ne 0;
  return Evaluate(n, [F!3 + u, F!7]) / ds;
end function;
function pstr(p) return "[" cat Join([Sprint(c) : c in p], ",") cat "]"; end function;
function lstr(L) return "[" cat Join([pstr(p) : p in L], ";") cat "]"; end function;
function weier(Fld, l0, l1, l2)
  Fx := PolynomialRing(Fld); x0 := Fx.1; Fxt := PolynomialRing(Fx); t := Fxt.1;
  Pq := l0*x0*(1+t^2) + l1*t*(1+x0^2); Qb := l2*(1+x0^2)*(1+t^2);
  q := (Qb+2*Pq)*(Qb-2*Pq);
  a := Coefficient(q,4); b := Coefficient(q,3); c := Coefficient(q,2); d := Coefficient(q,1); e := Coefficient(q,0);
  Iq := 12*a*e - 3*b*d + c^2;
  Jq := 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*b^2*e - 2*c^3;
  R := PolynomialRing(Fld, 3); AssignNames(~R, ["X","Y","x"]);
  W := R.2^2 - R.1^3 - Evaluate(-27*Iq, R.3)*R.1 - Evaluate(-27*Jq, R.3);
  return R, W, Degree(Iq), Degree(Jq), Iq, Jq;
end function;
RG, WG, dIG, dJG, IqG, JqG := weier(G, G!1, m1, m2);
RF, WF, dIF, dJF, IqF, JqF := weier(F, F!1, F!3 + u, F!7);
print "EN-R5-W2 model W = Y^2 - X^3 - A4(x) X - A6(x); deg I, J over G:", dIG, dJG, " over F:", dIF, dJF;
// ---------- helpers ----------
function specpoly(f)   // RG -> RF coefficientwise
  cs, ms := CoefficientsAndMonomials(f);
  g := RF!0;
  for j in [1..#cs] do
    ex := Exponents(ms[j]);
    g +:= specG(cs[j]) * RF.1^ex[1] * RF.2^ex[2] * RF.3^ex[3];
  end for;
  return g;
end function;
function denfactors(f)   // irreducible factors (in K[m1,m2]) of the coefficient denominators of f in RG, with the predicate "nonzero on C"
  fs := {Pm | };
  for cc in Coefficients(f) do
    d := Pm!Denominator(cc);
    if TotalDegree(d) gt 0 then for fa in Factorization(d) do Include(~fs, fa[1]); end for; end if;
  end for;
  L := Sort(SetToSequence(fs), func<a,b | TotalDegree(a) - TotalDegree(b)>);
  onC := [Evaluate(g, [F!3 + u, F!7]) : g in L];
  return L, &and[v ne 0 : v in onC], onC;
end function;
function zeropts(R, eqs)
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
function issing(R, f, pt)   // evaluation only: f(pt) = 0 and all partials vanish
  vals := [Evaluate(f, pt)] cat [Evaluate(Derivative(f, l), pt) : l in [1..3]];
  return &and[v eq 0 : v in vals];
end function;
function singpoints(R, f) return zeropts(R, [f, Derivative(f,1), Derivative(f,2), Derivative(f,3)]); end function;
function singonE(R, f, j) return zeropts(R, [f, Derivative(f,1), Derivative(f,2), Derivative(f,3), R.j]); end function;
function transport(pts, pt, j)
  out := []; others := [l : l in [1..3] | l ne j];
  for p in pts do
    if p eq pt then continue; end if;
    z := [p[l] - pt[l] : l in [1..3]];
    if z[j] eq 0 then continue; end if;
    Fp := Parent(z[1]); np := [Fp!0, Fp!0, Fp!0]; np[j] := z[j];
    for l in others do np[l] := z[l]/z[j]; end for;
    Append(~out, np);
  end for;
  return out;
end function;
function blowup_charts(f, R, pt)
  out := [];
  for j in [1..3] do
    sub := [R!0, R!0, R!0]; others := [l : l in [1..3] | l ne j]; T := R.j;
    sub[j] := T + pt[j]; sub[others[1]] := T*R.(others[1]) + pt[others[1]]; sub[others[2]] := T*R.(others[2]) + pt[others[2]];
    fc := Evaluate(f, sub); m := 0;
    while fc ne 0 and IsDivisibleBy(fc, T) do fc := fc div T; m +:= 1; end while;
    Append(~out, <j, fc, m>);
  end for;
  return out;
end function;
// ---------- census over G (stage01 analogue on the normalised weight space) ----------
tcen := Cputime();
Gx := Parent(IqG); xg := Gx.1;
A4 := -27*IqG; A6 := -27*JqG; Disc := -16*(4*A4^3 + 27*A6^2); D1 := 4*IqG^3 - JqG^2;
print "EN-R5-W2 census G  Disc == 2^4*3^9*(4I^3-J^2):", Disc eq 2^4*3^9*D1, " deg Disc =", Degree(Disc);
ok, rem := IsDivisibleBy(D1, 110592*m1^4*m2^4*(xg^2+1)^8);
print "EN-R5-W2 census G  (4I^3-J^2) divisible by 110592*m1^4*m2^4*(x^2+1)^8:", ok, " residual degree:", Degree(rem), " residual squarefree over G:", IsSquarefree(rem), " Res(residual, x^2+1):", Sprint(Resultant(rem, xg^2+1));
lcD := LeadingCoefficient(Disc);
lcN := Pm!Numerator(lcD);
print "EN-R5-W2 census G  leading coefficient of Disc (fibre at x = infinity), factorisation over K[m1,m2]:", "[" cat Join(["<" cat Sprint(fa[1]) cat "," cat Sprint(fa[2]) cat ">" : fa in Factorization(lcN)], ";") cat "]", " value on C (m1=3+u, m2=7):", Sprint(Evaluate(lcN, [F!3 + u, F!7])), " nonzero on C:", Evaluate(lcN, [F!3 + u, F!7]) ne 0;
print "EN-R5-W2 census G  I(i), I(-i):", Sprint(Evaluate(IqG, G!i)), Sprint(Evaluate(IqG, -G!i));
s0 := singpoints(RG, WG); s0F := singpoints(RF, WF);
print "EN-R5-W2 census G  stage0 chart(x,X,Y) singular subscheme dim=", s0[1], " points", lstr(s0[2]), " all G-rational:", s0[3], " t=", Cputime(tcen);
print "EN-R5-W2 census F  stage0 chart(x,X,Y) singular subscheme dim=", s0F[1], " points", lstr(s0F[2]);
print "EN-R5-W2 census    spec(G points) == F points:", Seqset([[specG(cc) : cc in p] : p in s0[2]]) eq Seqset(s0F[2]);
// the three other charts over G (zero section, infinity, infinity zero section)
Wz := RG.2 - RG.1^3 - Evaluate(A4, RG.3)*RG.1*RG.2^2 - Evaluate(A6, RG.3)*RG.2^3;
A4inf := Gx!(Reverse(Coefficients(A4)) cat [0 : k in [1..8-Degree(A4)]]);
A6inf := Gx!(Reverse(Coefficients(A6)) cat [0 : k in [1..12-Degree(A6)]]);
Winf := RG.2^2 - RG.1^3 - Evaluate(A4inf, RG.3)*RG.1 - Evaluate(A6inf, RG.3);
Winfz := RG.2 - RG.1^3 - Evaluate(A4inf, RG.3)*RG.1*RG.2^2 - Evaluate(A6inf, RG.3)*RG.2^3;
for ch in [<"chart(x,X,Z;Y=1)", Wz>, <"chart(w,X,Y)", Winf>, <"chart(w,X,Z;Y=1)", Winfz>] do
  sc := singpoints(RG, ch[2]);
  print "EN-R5-W2 census G  stage0", ch[1], " singular subscheme dim=", sc[1], " points", lstr(sc[2]), " all G-rational:", sc[3], " t=", Cputime(tcen);
end for;
print "EN-R5-W2 census time", Cputime(tcen);
// ---------- resolution ----------
tstart := Cputime();
grand := true; totalblow := 0; totalleaves := 0; denall := {Pm | };
for sec in [1, -1] do
  print "EN-R5-W2 ===== section x =", sec, "* i : open U = { x +", sec, "* i != 0 } =====";
  function keepG(p, back) return Evaluate(back[3], p) + G!(sec*i) ne 0; end function;
  function keepF(p, backF) return Evaluate(backF[3], p) + F!(sec*i) ne 0; end function;
  back0 := [RG.1, RG.2, RG.3]; back0F := [RF.1, RF.2, RF.3];
  p0 := [p : p in s0[2] | keepG(p, back0)]; p0F := [p : p in s0F[2] | keepF(p, back0F)];
  print "EN-R5-W2 section", sec, " stage0 points in U: G", lstr(p0), " F", lstr(p0F);
  work := [<"C", WG, WF, <0, p0, true>, <0, p0F, true>, back0, back0F>];
  finished := 0; stage := 0; nblow := 0;
  while #work gt 0 and stage lt MAXSTAGE do
    stage +:= 1; newwork := [];
    for item in work do
      lab := item[1]; fG := item[2]; fF := item[3]; sG := item[4]; sF := item[5]; back := item[6]; backF := item[7];
      assert sG[3] and sF[3];
      assert #sG[2] eq 1 and #sF[2] eq 1;
      pt := sG[2][1]; ptF := [specG(cc) : cc in pt];
      print "EN-R5-W2 CENTRE sec=", sec, " stage=", stage, " chart=", lab, " pt=", pstr(pt);
      print "EN-R5-W2 section", sec, " stage", stage, " chart", lab, " blowing up G-centre; spec(G-centre) == F-centre (curve v3 side):", ptF eq sF[2][1], " F-centre:", pstr(sF[2][1]);
      assert ptF eq sF[2][1];
      chF := blowup_charts(fF, RF, ptF);
      nblow +:= 1;
      // F side of the three charts first (special fibre of R_1; leaf smoothness reproduced from curve v3)
      Fdata := [];
      for j in [1..3] do
        ftF := chF[j][2]; mF := chF[j][3];
        others := [l : l in [1..3] | l ne j];
        subF := [RF!0, RF!0, RF!0]; subF[j] := RF.j + ptF[j]; for l in others do subF[l] := RF.j*RF.l + ptF[l]; end for;
        nbackF := [Evaluate(bb, subF) : bb in backF];
        eF := singonE(RF, ftF, j); assert eF[1] le 0;
        trF := transport(sF[2], ptF, j);
        ptsF := [p : p in SetToSequence(Seqset(trF cat eF[2])) | keepF(p, nbackF)];
        Append(~Fdata, <ftF, mF, eF, ptsF, nbackF>);
      end for;
      leaf := &and[#Fdata[j][4] eq 0 : j in [1..3]];
      // G side: order-lemma predicates by evaluation (always), full fraction-field blow-up only if not a leaf triple
      singG := issing(RG, fG, pt);
      regC := true; for cc in pt do regC := regC and (Evaluate(Denominator(cc), [F!3 + u, F!7]) ne 0); end for;
      print "EN-R5-W2 section", sec, " stage", stage, " chart", lab, " ORDER-LEMMA premises: G-centre is a singular point of the G-chart (f = f_X = f_Y = f_x = 0 by evaluation):", singG, " centre coordinates regular along C:", regC, " s(centre) == F-centre:", ptF eq sF[2][1], " F-side m = 2 in all three charts:", &and[Fdata[j][2] eq 2 : j in [1..3]], " leaf triple (no F singular point in any chart):", leaf, " t=", Cputime(tstart);
      grand := grand and singG and regC and (&and[Fdata[j][2] eq 2 : j in [1..3]]);
      if not leaf then
        chG := blowup_charts(fG, RG, pt);
      end if;
      for j in [1..3] do
        ftF := Fdata[j][1]; mF := Fdata[j][2]; eF := Fdata[j][3]; ptsF := Fdata[j][4]; nbackF := Fdata[j][5];
        newlab := lab cat IntegerToString(j);
        if leaf then
          print "EN-R5-W2 section", sec, " stage", stage, " chart", newlab, " LEAF (order lemma): m G/F = 2 2, Wt_G in R_1[T,v], s(Wt_G) == Wt_F, s(Wt_G) != 0 -- all implied by the premises above; F sing on E dim", eF[1], " #F sing pts in U:", #ptsF, " t=", Cputime(tstart);
          finished +:= 1;
          continue;
        end if;
        ftG := chG[j][2]; mG := chG[j][3];
        dL, dok, donC := denfactors(ftG);
        for g in dL do Include(~denall, g); end for;
        spft := specpoly(ftG);
        commute := (spft eq ftF) and (mG eq mF);
        others := [l : l in [1..3] | l ne j];
        subG := [RG!0, RG!0, RG!0]; subG[j] := RG.j + pt[j]; for l in others do subG[l] := RG.j*RG.l + pt[l]; end for;
        nback := [Evaluate(bb, subG) : bb in back];
        if #ptsF gt 0 then
          eG := singonE(RG, ftG, j); assert eG[1] le 0;
          trG := transport(sG[2], pt, j);
          ptsG := [p : p in SetToSequence(Seqset(trG cat eG[2])) | keepG(p, nback)];
          gdim := eG[1]; gall := eG[3];
        else
          ptsG := []; gdim := -9; gall := true;
        end if;
        print "EN-R5-W2 section", sec, " stage", stage, " chart", newlab, " m G/F:", mG, mF, " denominator factors of Wt_G nonzero on C:", dok, " #factors", #dL, " spec(Wt_G) nonzero:", spft ne 0, " spec(Wt_G) == Wt_F (commutation):", commute, " F sing on E dim", eF[1], " #F sing pts in U:", #ptsF, " #G sing pts in U:", #ptsG, " (G Jacobian not computed = -9):", gdim, " t=", Cputime(tstart);
        print "EN-R5-W2 section", sec, " stage", stage, " chart", newlab, " denominator factors:", "[" cat Join([Sprint(g) : g in dL], ";") cat "]";
        grand := grand and commute and dok and (spft ne 0);
        if #ptsF gt 0 then
          print "EN-R5-W2 section", sec, " stage", stage, " chart", newlab, " sing points G:", lstr(ptsG), " F:", lstr(ptsF), " specialisations match:", Seqset([[specG(cc) : cc in p] : p in ptsG]) eq Seqset(ptsF);
          grand := grand and (Seqset([[specG(cc) : cc in p] : p in ptsG]) eq Seqset(ptsF));
          Append(~newwork, <newlab, ftG, spft, <0, ptsG, gall>, <0, ptsF, eF[3]>, nback, nbackF>);
        else
          finished +:= 1;
        end if;
      end for;
    end for;
    work := newwork;
    print "EN-R5-W2 section", sec, " stage", stage, " done: charts still singular in U (F side):", "[" cat Join([w[1] : w in work], ",") cat "]", " leaf charts so far:", finished, " t=", Cputime(tstart);
  end while;
  print "EN-R5-W2 section", sec, " final: blow-ups", nblow, " charts still singular:", #work, " leaf charts:", finished, " (complete = 15 / 0 / 31)";
  grand := grand and (#work eq 0);
  totalblow +:= nblow; totalleaves +:= finished;
end for;
dall := Sort(SetToSequence(denall), func<a,b | TotalDegree(a) - TotalDegree(b)>);
print "EN-R5-W2 irreducible denominator factors over K[m1,m2] met in all charts (define U-prime):", "[" cat Join([Sprint(g) : g in dall], ";") cat "]";
print "EN-R5-W2 their values on C (m1=3+u, m2=7):", "[" cat Join([Sprint(Evaluate(g, [F!3 + u, F!7])) : g in dall], ";") cat "]", " all nonzero:", &and[Evaluate(g, [F!3 + u, F!7]) ne 0 : g in dall];
print "EN-R5-W2 ALL PREDICATES (both opens; stages 1-3 direct + leaves by the order lemma: flat model over R_1 with special fibre = curve-v3 F-charts; F-fibre smooth):", grand, " total blow-ups", totalblow, " leaf charts", totalleaves, " MAXSTAGE", MAXSTAGE, " total time", Cputime(tstart);
print "EN-R5-W2 WEIGHT2 V5 DONE";
quit;
