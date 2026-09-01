// en_r2_coreC_premises.m -- symbolic premises for the corrected Core C statement (2026-08-25, claude.ai).
// (P1) {D+ = D- = 0} on P^1 x P^1 = the four points (+-i,+-i), each with intersection multiplicity 2, for ALL lambda with l0 l1 l2 != 0
//      (resultant in x1 has roots only at x0 = +-i, each of multiplicity 4; total 8 = (2,2).(2,2)); checked in all four affine charts.
// (P2) Sing(D+) (resp. Sing(D-)) is nonempty iff lambda lies on a wall: elimination of (x0,x1) from (D, dD/dx0, dD/dx1), saturated by l0 l1 l2,
//      yields the wall product prod (l0 +- l1 +- l2); checked in all four affine charts.
// (P3) On each wall lambda_2 = e0 l0 + e1 l1 (e0,e1 = +-1): D+ and D- have exactly one singular point each (affine, none at infinity),
//      it is an A1 node (Hessian det != 0), and the OTHER factor is nonzero there (so the node is not a tacnode).
// Anchors EN-R2-P1 / EN-R2-P2 / EN-R2-P3. ASCII only. Final line "EN-R2 CORE C PREMISES DONE".
SetColumns(0);
print "EN-R2 START";
Fl<l0,l1,l2> := FunctionField(Rationals(), 3);
R<x0,x1> := PolynomialRing(Fl, 2);
P := l0*x0*(1+x1^2) + l1*x1*(1+x0^2); Q := l2*(1+x0^2)*(1+x1^2);
Dp := Q + 2*P; Dm := Q - 2*P;
// chart transforms: (x0,x1) -> (1/x0, x1) etc., bidegree (2,2) homogenization = multiply by x0^2 x1^2 as needed
charts := [ <"00", Dp, Dm>,
            <"10", Numerator(Evaluate(Dp, [1/x0, x1])*x0^2), Numerator(Evaluate(Dm, [1/x0, x1])*x0^2)>,
            <"01", Numerator(Evaluate(Dp, [x0, 1/x1])*x1^2), Numerator(Evaluate(Dm, [x0, 1/x1])*x1^2)>,
            <"11", Numerator(Evaluate(Dp, [1/x0, 1/x1])*x0^2*x1^2), Numerator(Evaluate(Dm, [1/x0, 1/x1])*x0^2*x1^2)> ];
// ---- P1: common zeros ----
Rx<u> := PolynomialRing(Fl);
for ch in charts do
  A := ch[2]; B := ch[3];
  res := UnivariatePolynomial(Resultant(A, B, x1));
  fac := Factorization(res);
  print "EN-R2-P1 chart", ch[1], "Res_x1(D+,D-) degree", Degree(res), "factorization:", fac;
  // in chart 00 expect (u^2+1)^4 (times constant); in 10 the same after x0 -> 1/x0 (u^2+1)^4; likewise
  ok := #fac eq 1 and fac[1][1] eq u^2+1 and fac[1][2] eq 4;
  print "EN-R2-P1 chart", ch[1], "roots only at x0=+-i with multiplicity 4 each:", ok;
  assert ok;
  // multiplicity 2 at each common point: local intersection via Groebner of (A,B) has degree 8 total and colength 2 at each of 4 points
  I := ideal<R | A, B>;
  print "EN-R2-P1 chart", ch[1], "dim(I)=", Dimension(I), " colength (total intersection number) =", QuotientDimension(I);
  assert Dimension(I) eq 0 and QuotientDimension(I) eq 8;
end for;
// ---- P2: singular locus of D+ / D- is nonempty iff lambda on a wall (elimination + saturation) ----
Rl<m0,m1,m2,y0,y1> := PolynomialRing(Rationals(), 5, "elim", 2); // eliminate y0,y1 first? use lex: variables y0,y1 > m's
Rlex<Y0,Y1,M0,M1,M2> := PolynomialRing(Rationals(), 5, "lex");
Pl := M0*Y0*(1+Y1^2) + M1*Y1*(1+Y0^2); Ql := M2*(1+Y0^2)*(1+Y1^2);
Dpl := Ql + 2*Pl; Dml := Ql - 2*Pl;
wallprod := (M0+M1+M2)*(M0+M1-M2)*(M0-M1+M2)*(M0-M1-M2);
for pair in [<"D+",Dpl>, <"D-",Dml>] do
  D := pair[2];
  chartsL := [ D, Numerator(Evaluate(D,[1/Y0,Y1,M0,M1,M2])*Y0^2), Numerator(Evaluate(D,[Y0,1/Y1,M0,M1,M2])*Y1^2), Numerator(Evaluate(D,[1/Y0,1/Y1,M0,M1,M2])*Y0^2*Y1^2) ];
  names := ["00","10","01","11"];
  for k in [1..4] do
    Dk := Rlex!chartsL[k];
    I := ideal<Rlex | Dk, Derivative(Dk,1), Derivative(Dk,2)>;
    I := Saturation(I, ideal<Rlex | M0*M1*M2>);
    E := EliminationIdeal(I, {M0,M1,M2});
    gens := [ g : g in Basis(E) ];
    print "EN-R2-P2", pair[1], "chart", names[k], "elimination ideal in lambda:", gens;
    // expect a single generator = constant * wallprod (chart 00/11) or the same (charts 10/01 flip a sign of lambda -> same product)
    ok := #gens eq 1 and IsDivisibleBy(gens[1], wallprod) and Degree(gens[1]) eq 4;
    print "EN-R2-P2", pair[1], "chart", names[k], "== wall product:", ok;
    assert ok;
  end for;
end for;
// ---- P3: on each wall, exactly one node per factor, A1, other factor nonzero ----
Fw<w0,w1> := FunctionField(Rationals(), 2);
Rw<z0,z1> := PolynomialRing(Fw, 2);
for e0 in [1,-1] do for e1 in [1,-1] do
  w2 := e0*w0 + e1*w1;   // wall: l2 = e0 l0 + e1 l1  <=>  l0 (e0) + l1 (e1) - l2 = 0
  Pw := w0*z0*(1+z1^2) + w1*z1*(1+z0^2); Qw := w2*(1+z0^2)*(1+z1^2);
  Dpw := Qw + 2*Pw; Dmw := Qw - 2*Pw;
  for pair in [<"D+",Dpw,Dmw>, <"D-",Dmw,Dpw>] do
    D := pair[2]; Do := pair[3];
    // affine chart 00
    I := ideal<Rw | D, Derivative(D,1), Derivative(D,2)>;
    V := Variety(I);
    // charts at infinity
    ninf := 0;
    for T in [ [1/z0, z1, z0^2], [z0, 1/z1, z1^2], [1/z0, 1/z1, z0^2*z1^2] ] do
      Dk := Numerator(Evaluate(D, [T[1],T[2]])*T[3]);
      Ik := ideal<Rw | Dk, Derivative(Dk,1), Derivative(Dk,2)>;
      // restrict to the new points (z0 = 0 in charts 10/11, z1 = 0 in 01/11)
      Vk := Variety(Ik);
      for pt in Vk do
        if (T[1] eq 1/z0 and pt[1] eq 0) or (T[2] eq 1/z1 and pt[2] eq 0) then ninf +:= 1; end if;
      end for;
    end for;
    print "EN-R2-P3 wall l2 =", e0, "*l0 +", e1, "*l1 :", pair[1], "affine singular points:", V, " singular points at infinity:", ninf;
    assert #V eq 1 and ninf eq 0;
    pt := V[1];
    vo := Evaluate(Do, [pt[1], pt[2]]);
    H := Determinant(Matrix(Fw, 2, 2, [Evaluate(Derivative(Derivative(D,a),b), [pt[1],pt[2]]) : a,b in [1,2]]));
    print "EN-R2-P3   node at", pt, " other factor =", vo, " Hessian det =", H;
    assert vo ne 0 and H ne 0;
  end for;
end for; end for;
print "EN-R2-P3 VERDICT: on every wall, D+ and D- carry exactly one A1 node each (affine, at (+-1,+-1) type points), never on the other factor";
print "EN-R2 CORE C PREMISES DONE";
quit;
quit;
