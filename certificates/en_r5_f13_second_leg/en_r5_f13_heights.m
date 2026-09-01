// en_r5_f13_heights.m -- SECOND LEG over F_13(x) (GPT R4 items 26-38): the run() procedure of en_r4_shioda_exact.m applied verbatim with C = F_13,
// i = 5 (i^2 = -1 mod 13), lambda = (1,3,7), a^2 = -11/15 = 1 mod 13 (a = 1 and a = 12): exact Shioda heights of T and S_a and their Gram matrix on the
// Kodaira-Neron model over F_13(x) (the surface whose point counts N_13, N_169, N_2197 enter Theorem D2-rho(ii)(c)). det Gram != 0 => T, S_a independent
// non-torsion over F_13(x) => the 18 classes (O, F, 14 fibre components, T, S_a) are independent in NS(X_{F_13}) (Shioda-Tate).
// GPT R3 items 43-53, 86-87. ASCII only. Anchor EN-R5-F13 (predicate lines). Magma V2.29-7 on A9.
// Base-x0 fibration over F = C(x): Z^2 = Delta_lam(x,t) = (Q+2P)(Q-2P), P = l0 x (1+t^2) + l1 t (1+x^2), Q = l2 (1+x^2)(1+t^2).
// O = (i, +2 l1 (1+x^2)), T = (i, -2 l1 (1+x^2)), S_a = ((a x+1)/(x-a), (x^2+1) H_a(x)/(x-a)^2), H_a = (a^2(l0-l1)+l0+l1)(x^2-1) - 4 a l1 x,
// with A_- a^2 + A_+ = 0. Heights are the canonical heights of the elliptic surface (Shioda), returned by Magma as rationals.
// No class-group bound, no numerical height, no GRH is used anywhere in this file.
SetColumns(0);
print "EN-R5-F13 START second leg over F_13(x)";
procedure run(C, i, a, l0, l1, l2, label)
  F<x> := FunctionField(C);
  Rt<t> := PolynomialRing(F);
  P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
  q := (Qb+2*P)*(Qb-2*P);
  Am := (l0-l1)^2 - l2^2; Ap := (l0+l1)^2 - l2^2;
  print "EN-R5-F13 ", label, " lam=", [l0,l1,l2], " a^2=", a^2, " A- a^2 + A+ =", Am*a^2 + Ap, " i^2=", i^2;
  Hc := HyperellipticCurve(q);
  zO := 2*l1*(1+x^2);
  O := Hc![i, zO, 1]; T := Hc![i, -zO, 1];
  E, mp := EllipticCurve(Hc, O);
  eT := mp(T);
  print "EN-R5-F13 ", label, " aInvariants(E)=", aInvariants(E);
  print "EN-R5-F13 ", label, " KodairaSymbols=", KodairaSymbols(E);
  print "EN-R5-F13 ", label, " LocalInformation=", LocalInformation(E);
  print "EN-R5-F13 ", label, " h(T)=", Height(eT);
  if a ne 0 then
    tS := (a*x+1)/(x-a);
    H := (a^2*(l0-l1)+l0+l1)*(x^2-1) - 4*a*l1*x;
    zS := (x^2+1)*H/(x-a)^2;
    print "EN-R5-F13 ", label, " S on curve:", Evaluate(q, tS) eq zS^2;
    S := Hc![tS, zS, 1];
  else
    tS := 1/x;
    zS := (x^2+1)*(l0+l1)*(x^2-1)/x^2;
    print "EN-R5-F13 ", label, " S0 on curve:", Evaluate(q, tS) eq zS^2;
    S := Hc![tS, zS, 1];
  end if;
  eS := mp(S);
  print "EN-R5-F13 ", label, " h(S)=", Height(eS);
  M := HeightPairingMatrix([eT, eS]);
  print "EN-R5-F13 ", label, " Gram(T,S)=", M;
  print "EN-R5-F13 ", label, " det Gram(T,S)=", Determinant(M);
  print "EN-R5-F13 ", label, " <T,S>=", HeightPairing(eT, eS);
  print "EN-R5-F13 ", label, " h(S-T)=", Height(eS - eT);
  print "EN-R5-F13 ", label, " <T,S-T>=", HeightPairing(eT, eS - eT);
  print "EN-R5-F13 ", label, " IsLinearlyIndependent([T,S]):", IsLinearlyIndependent([eT, eS]);
  try
    print "EN-R5-F13 ", label, " Order(T)=", Order(eT), " Order(S)=", Order(eS), " Order(S-T)=", Order(eS - eT);
  catch err
    print "EN-R5-F13 ", label, " Order ERR:", err`Object;
  end try;
end procedure;
k := GF(13);
i13 := k!5;
print "EN-R5-F13 i^2 = -1 in F_13:", i13^2 eq k!(-1), " a^2 = -11/15 mod 13 =", k!(-11)/k!15, " candidates a = 1, 12:", (k!1)^2 eq k!(-11)/k!15, (k!12)^2 eq k!(-11)/k!15;
run(k, i13, k!1, k!1, k!3, k!7, "F13a1");
run(k, i13, k!12, k!1, k!3, k!7, "F13a12");
print "EN-R5-F13 DONE";
quit;
