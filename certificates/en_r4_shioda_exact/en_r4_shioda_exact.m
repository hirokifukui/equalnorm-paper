// en_r4_shioda_exact.m -- EXACT (function-field) Shioda heights of the universal section T and the contact section S_a.
// GPT R3 items 43-53, 86-87. ASCII only. Anchor EN-R4-SHIODA (predicate lines). Magma V2.29-7 on A9.
// Base-x0 fibration over F = C(x): Z^2 = Delta_lam(x,t) = (Q+2P)(Q-2P), P = l0 x (1+t^2) + l1 t (1+x^2), Q = l2 (1+x^2)(1+t^2).
// O = (i, +2 l1 (1+x^2)), T = (i, -2 l1 (1+x^2)), S_a = ((a x+1)/(x-a), (x^2+1) H_a(x)/(x-a)^2), H_a = (a^2(l0-l1)+l0+l1)(x^2-1) - 4 a l1 x,
// with A_- a^2 + A_+ = 0. Heights are the canonical heights of the elliptic surface (Shioda), returned by Magma as rationals.
// No class-group bound, no numerical height, no GRH is used anywhere in this file.
SetColumns(0);
print "EN-R4-SHIODA START";
procedure run(C, i, a, l0, l1, l2, label)
  F<x> := FunctionField(C);
  Rt<t> := PolynomialRing(F);
  P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
  q := (Qb+2*P)*(Qb-2*P);
  Am := (l0-l1)^2 - l2^2; Ap := (l0+l1)^2 - l2^2;
  print "EN-R4-SHIODA ", label, " lam=", [l0,l1,l2], " a^2=", a^2, " A- a^2 + A+ =", Am*a^2 + Ap, " i^2=", i^2;
  Hc := HyperellipticCurve(q);
  zO := 2*l1*(1+x^2);
  O := Hc![i, zO, 1]; T := Hc![i, -zO, 1];
  E, mp := EllipticCurve(Hc, O);
  eT := mp(T);
  print "EN-R4-SHIODA ", label, " aInvariants(E)=", aInvariants(E);
  print "EN-R4-SHIODA ", label, " KodairaSymbols=", KodairaSymbols(E);
  print "EN-R4-SHIODA ", label, " LocalInformation=", LocalInformation(E);
  print "EN-R4-SHIODA ", label, " h(T)=", Height(eT);
  if a ne 0 then
    tS := (a*x+1)/(x-a);
    H := (a^2*(l0-l1)+l0+l1)*(x^2-1) - 4*a*l1*x;
    zS := (x^2+1)*H/(x-a)^2;
    print "EN-R4-SHIODA ", label, " S on curve:", Evaluate(q, tS) eq zS^2;
    S := Hc![tS, zS, 1];
  else
    tS := 1/x;
    zS := (x^2+1)*(l0+l1)*(x^2-1)/x^2;
    print "EN-R4-SHIODA ", label, " S0 on curve:", Evaluate(q, tS) eq zS^2;
    S := Hc![tS, zS, 1];
  end if;
  eS := mp(S);
  print "EN-R4-SHIODA ", label, " h(S)=", Height(eS);
  M := HeightPairingMatrix([eT, eS]);
  print "EN-R4-SHIODA ", label, " Gram(T,S)=", M;
  print "EN-R4-SHIODA ", label, " det Gram(T,S)=", Determinant(M);
  print "EN-R4-SHIODA ", label, " <T,S>=", HeightPairing(eT, eS);
  print "EN-R4-SHIODA ", label, " h(S-T)=", Height(eS - eT);
  print "EN-R4-SHIODA ", label, " <T,S-T>=", HeightPairing(eT, eS - eT);
  print "EN-R4-SHIODA ", label, " IsLinearlyIndependent([T,S]):", IsLinearlyIndependent([eT, eS]);
  try
    print "EN-R4-SHIODA ", label, " Order(T)=", Order(eT), " Order(S)=", Order(eS), " Order(S-T)=", Order(eS - eT);
  catch err
    print "EN-R4-SHIODA ", label, " Order ERR:", err`Object;
  end try;
end procedure;

Qy<y> := PolynomialRing(RationalField());
// (1,3,7): a^2 = -11/15
K0 := NumberField([y^2+1, y^2 + 11/15]); K := AbsoluteField(K0);
run(K, K!K0.1, K!K0.2, 1, 3, 7, "generic137");
// (2,5,11): a^2 = -9/14
K0 := NumberField([y^2+1, y^2 + 9/14]); K := AbsoluteField(K0);
run(K, K!K0.1, K!K0.2, 2, 5, 11, "generic2511");
// pair (3,1,1): a^2 = -5
K0 := NumberField([y^2+1, y^2 + 5]); K := AbsoluteField(K0);
run(K, K!K0.1, K!K0.2, 3, 1, 1, "pair311");
// wall (1,2,3): a = 0, S0: t = 1/x
Ki<ii> := QuadraticField(-1);
run(Ki, ii, Ki!0, 1, 2, 3, "wall123");
// GENERIC point of the weight double cover W' (rational surface): with l2 = 1, u = l0+l1, v = l0-l1,
//   u = (a^2 s^2 - 2 a^2 s - 1)/(a^2 s^2 + 1),  v = (1 - 2 s - a^2 s^2)/(a^2 s^2 + 1)   (line through (u,v)=(1,1) on u^2 + a^2 v^2 = 1 + a^2).
// (1,3,7)/7 is s = 3, a^2 = -11/15. Constant field Cg = Q(i)(a, s), a and s independent transcendentals.
try
  Cg<ag, sg> := FunctionField(Ki, 2);
  ug := (ag^2*sg^2 - 2*ag^2*sg - 1)/(ag^2*sg^2 + 1);
  vg := (1 - 2*sg - ag^2*sg^2)/(ag^2*sg^2 + 1);
  print "EN-R4-SHIODA generic-check u^2 + a^2 v^2 - (1+a^2) =", ug^2 + ag^2*vg^2 - (1 + ag^2);
  run(Cg, Cg!ii, ag, (ug+vg)/2, (ug-vg)/2, Cg!1, "genericW");
catch err
  print "EN-R4-SHIODA genericW ERR:", err`Object;
end try;
print "EN-R4 SHIODA EXACT DONE";
quit;
