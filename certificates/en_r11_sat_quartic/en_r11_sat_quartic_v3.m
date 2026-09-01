// en_r11_sat_quartic_v3.m -- r11 (v2 = v1 + SELFCTRL block for HalfSectionTest, E-R11-7; v3 = v2 with Sprint on sequence prints so that every anchor line is one line) free-MW saturation kill test at lambda = (1,3,7) (GPT R10 sec 7, E-R11-6/7). ASCII only. Magma V2.29-7 on A9.
// Question: is d = [MW_free : <T, S_a>] > 1 ?  If so (d in {2,4}, |disc NS| = 16/d^2) there is a section Q over Kbar(x) with
//   2Q = R, R in {T, T+T2, S, S+T2, T+S, T+S+T2}  (T2 = the 2-torsion section; index 4 contains index 2).
// Test per R: the duplication quartic F_R(U) (general Weierstrass model, b-invariants) has a root in Kbar(x) iff some irreducible factor h
//   of F_R over K(x) (K = Q(i, a0), a0^2 = -11/15) has exact constant field K' of K(x)[U]/(h) with [K':K] = deg_U h  (E-R11-6).
// Auxiliary leg: Magma DivisionPoints(R, 2) over K(x) (detects half-sections over K(x) only). Controls: R = 2T, 2S positive; planted sign error negative.
// Anchor EN-R11-SAT (predicate lines). Not load-bearing for the Core: the generic conclusion needs the specialisation lemma (HANDOFF r11).
SetColumns(0);
print "EN-R11-SAT START";
Qy<y> := PolynomialRing(RationalField());
K0 := NumberField([y^2+1, y^2 + 11/15]); K := AbsoluteField(K0);
i := K!K0.1; a := K!K0.2;
dK := AbsoluteDegree(K);
print "EN-R11-SAT constant field K = Q(i,a0), a0^2 =", a^2, " i^2 =", i^2, " [K:Q] =", dK;
F<x> := FunctionField(K);
Rt<t> := PolynomialRing(F);
l0 := 1; l1 := 3; l2 := 7;
P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
q := (Qb+2*P)*(Qb-2*P);
Hc := HyperellipticCurve(q);
zO := 2*l1*(1+x^2);
O := Hc![i, zO, 1]; T := Hc![i, -zO, 1];
E, mp := EllipticCurve(Hc, O);
eT := mp(T);
tS := (a*x+1)/(x-a);
H := (a^2*(l0-l1)+l0+l1)*(x^2-1) - 4*a*l1*x;
zS := (x^2+1)*H/(x-a)^2;
S := Hc![tS, zS, 1]; eS := mp(S);
// ---- fidelity gate: the same data as en_r4_shioda_exact (heights, pairing, fibres) ----
print "EN-R11-SAT fidelity h(T) =", Height(eT), " == 1:", Height(eT) eq 1;
print "EN-R11-SAT fidelity h(S) =", Height(eS), " == 2:", Height(eS) eq 2;
print "EN-R11-SAT fidelity <T,S> =", HeightPairing(eT, eS), " == 1:", HeightPairing(eT, eS) eq 1;
KS := KodairaSymbols(E);
// KodairaSymbols returns <symbol, degree of the place>; count geometric fibres = sum of place degrees
nI8 := &+[Integers() | k[2] : k in KS | k[1] eq KodairaSymbol("I8")]; nI1 := &+[Integers() | k[2] : k in KS | k[1] eq KodairaSymbol("I1")];
print "EN-R11-SAT fidelity Kodaira (geometric fibre count): #I8 =", nI8, " #I1 =", nI1, " == 2, 8 and nothing else:", (nI8 eq 2) and (nI1 eq 8) and (&+[Integers() | k[2] : k in KS] eq 10);
// 2-torsion section T2
tors := DivisionPoints(E!0, 2);
T2s := [pt : pt in tors | pt ne E!0];
print "EN-R11-SAT 2-torsion points over K(x):", #T2s, " == 1 (torsion Z/2 over K(x)):", #T2s eq 1;
T2 := T2s[1];
print "EN-R11-SAT T2 has order 2:", (2*T2 eq E!0) and (T2 ne E!0);
// ---- duplication quartic for the general Weierstrass model (b-invariants) ----
b2, b4, b6, b8 := Explode(bInvariants(E));
RU<U> := PolynomialRing(F);
function DupQuartic(xR)
  return (U^4 - b4*U^2 - 2*b6*U - b8) - xR*(4*U^3 + b2*U^2 + 2*b4*U + b6);
end function;
function xc(pt) return pt[1]/pt[3]; end function;
// formula check: x(2P) satisfies the quartic at U = x(P), for the four points T, S, T+S, 2T
fc := true;
for pr in [<"T", eT>, <"S", eS>, <"T+S", eT+eS>, <"2T", 2*eT>] do
  pt := pr[2]; R2 := 2*pt;
  v := Evaluate(DupQuartic(xc(R2)), xc(pt));
  print "EN-R11-SAT formula check F_{2P}(x(P)) = 0 for P =", pr[1], ":", v eq 0;
  fc := fc and (v eq 0);
end for;
print "EN-R11-SAT duplication formula verified on 4 points:", fc;
// ---- the exact-constant-field test on one quartic ----
// returns <n_linear_over_Kx, n_split_over_Kbar_x, details>
function HalfSectionTest(FR)
  fac := Factorization(FR);
  nlin := 0; nsplit := 0; det := [];
  for pr in fac do
    h := pr[1]; e := Degree(h);
    if e eq 1 then
      nlin +:= 1; nsplit +:= 1; Append(~det, <e, 1, 0>);
    else
      AF := FunctionField(h);
      ECF := ExactConstantField(AF);
      rel := AbsoluteDegree(ECF) div dK;
      g := Genus(AF);
      if rel eq e then nsplit +:= 1; end if;
      Append(~det, <e, rel, g>);
    end if;
  end for;
  return nlin, nsplit, det, [Degree(pr[1]) : pr in fac];
end function;
// ---- self-control of HalfSectionTest (v2, E-R11-7): the "split over Kbar(x) but not over K(x)" branch must fire ----
//      (the six targets and the positive controls never exercise it: they are either linear over K(x) or non-split)
// (c1) two quadratics each splitting only over a quadratic constant extension: expect nlin 0, nsplit 2, per factor <2,2,0>
Gc1 := (U^2 + 3*(x^2+1)^2)*(U^2 + 5*x^2);
nl1, ns1, det1, dg1 := HalfSectionTest(Gc1);
print "EN-R11-SAT SELFCTRL split-only-over-Kbar: factor degrees", Sprint(dg1), " <deg,[K':K],genus>", Sprint(det1), " nlin", nl1, " nsplit", ns1, " == (0, 2) and every factor <2,2,0>:", (nl1 eq 0) and (ns1 eq 2) and (&and[d eq <2,2,0> : d in det1]);
// (c2) a non-split quadratic (genus-1 function field): expect nsplit 0, <2,1,1>
Gc2 := U^2 - x*(x^2+1);
nl2, ns2, det2, dg2 := HalfSectionTest(Gc2);
print "EN-R11-SAT SELFCTRL non-split genus-1: <deg,[K':K],genus>", Sprint(det2), " nsplit", ns2, " == 0 and factor <2,1,1>:", (ns2 eq 0) and (det2 eq [<2,1,1>]);
// (c3) mixed: a K(x)-linear factor times a Kbar-only-split quadratic times a non-split quadratic: expect nlin 1, nsplit 2
Gc3 := (U - x)*(U^2 + 5*x^2)*(U^2 - x*(x^2+1));
nl3, ns3, det3, dg3 := HalfSectionTest(Gc3);
print "EN-R11-SAT SELFCTRL mixed: factor degrees", Sprint(dg3), " <deg,[K':K],genus>", Sprint(det3), " nlin", nl3, " nsplit", ns3, " == (1, 2):", (nl3 eq 1) and (ns3 eq 2);
// ---- six targets ----
targets := [<"T", eT>, <"T+T2", eT+T2>, <"S", eS>, <"S+T2", eS+T2>, <"T+S", eT+eS>, <"T+S+T2", eT+eS+T2>];
expH := [1, 1, 2, 2, 5, 5];
nfound := 0;
for k in [1..#targets] do
  lab := targets[k][1]; R := targets[k][2];
  hR := Height(R);
  print "EN-R11-SAT target", lab, " h(R) =", hR, " == expected", expH[k], ":", hR eq expH[k];
  FR := DupQuartic(xc(R));
  print "EN-R11-SAT target", lab, " quartic degree", Degree(FR), " leading coeff", LeadingCoefficient(FR);
  nlin, nsplit, det, degs := HalfSectionTest(FR);
  print "EN-R11-SAT target", lab, " factor degrees over K(x):", Sprint(degs), " <deg, [K':K], genus> per factor:", Sprint(det);
  dp := DivisionPoints(R, 2);
  print "EN-R11-SAT target", lab, " DivisionPoints over K(x):", #dp;
  print "EN-R11-SAT target", lab, " half-section over Kbar(x) exists:", nsplit gt 0, " (linear factors over K(x):", nlin, ")";
  if nsplit gt 0 then nfound +:= 1; end if;
end for;
print "EN-R11-SAT targets with a half-section over Kbar(x):", nfound, " of 6";
print "EN-R11-SAT VERDICT index-2 overlattice of <T,S> + torsion at (1,3,7): ", nfound gt 0 select "EXISTS" else "NONE  (d = 1 at (1,3,7))";
// ---- positive controls: R = 2T and R = 2S must have the root U = x(T), x(S) ----
for pr in [<"2T", 2*eT, eT>, <"2S", 2*eS, eS>] do
  FR := DupQuartic(xc(pr[2]));
  nlin, nsplit, det, degs := HalfSectionTest(FR);
  print "EN-R11-SAT POSCTRL R =", pr[1], ": F_R(x(P)) = 0:", Evaluate(FR, xc(pr[3])) eq 0, " linear factors over K(x):", nlin, " >= 2 (P and P+T2):", nlin ge 2, " DivisionPoints:", #DivisionPoints(pr[2], 2), " == 2:", #DivisionPoints(pr[2], 2) eq 2;
end for;
// ---- planted negative controls (E-R11-7): a sign error must be detected on BOTH positive controls; note x(T) = 0 on this model,
//      so a planted error in the b6*U term is invisible at U = x(T) (first run) -- each planted error is tested at x(T) and at x(S).
print "EN-R11-SAT x(T) =", xc(eT), " x(S) =", xc(eS);
plants := [<"+2 b6 U", (U^4 - b4*U^2 + 2*b6*U - b8)>, <"+b4 U^2", (U^4 + b4*U^2 - 2*b6*U - b8)>, <"+b8", (U^4 - b4*U^2 - 2*b6*U + b8)>];
for pl in plants do
  badT := pl[2] - xc(2*eT)*(4*U^3 + b2*U^2 + 2*b4*U + b6);
  badS := pl[2] - xc(2*eS)*(4*U^3 + b2*U^2 + 2*b4*U + b6);
  vT := Evaluate(badT, xc(eT)) eq 0; vS := Evaluate(badS, xc(eS)) eq 0;
  print "EN-R11-SAT NEGCTRL planted", pl[1], ": F_{2T}(x(T)) = 0:", vT, " F_{2S}(x(S)) = 0:", vS, " detected on at least one control:", not (vT and vS);
end for;
print "EN-R11-SAT NEGCTRL wrong target: F_{2T}(x(S)) = 0:", Evaluate(DupQuartic(xc(2*eT)), xc(eS)) eq 0, " F_{2S}(x(T)) = 0:", Evaluate(DupQuartic(xc(2*eS)), xc(eT)) eq 0, " (both must be false)";
print "EN-R11-SAT DONE";
quit;
