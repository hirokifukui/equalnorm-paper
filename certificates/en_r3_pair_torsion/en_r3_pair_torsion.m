// en_r3_pair_torsion.m -- (A) full torsion on the pair locus via specialisation (GPT R2 items 46-47, E-R3-5):
//   torsion of J over Q(i)(x) at (3,1,1) and (3,1,-1) injects into E_{x0}(Q(i)) at a good fibre x0; if that is Z/4 and T has order 4, the
//   torsion over Q(i)(x) is exactly Z/4 (and so is the generic torsion over Q(i)(a)(x) on each component, by the same injection).
// (B) wall (1,2,3): the contact section at a = 0 is t = 1/x; en_r3_indep_TS found 4(S - T) = 0 at three fibres. Check over Q(i)(x) directly.
// ASCII only. Anchor EN-R3-TOR.
SetColumns(0);
print "EN-R3-TOR START";
Fi<i> := QuadraticField(-1);
// (A)
for lam in [ [3,1,1], [3,1,-1] ] do
  l0 := lam[1]; l1 := lam[2]; l2 := lam[3];
  for x0 in [2,3,5] do
    Rt<t> := PolynomialRing(Fi);
    P := l0*x0*(1+t^2) + l1*t*(1+x0^2); Qb := l2*(1+x0^2)*(1+t^2);
    q := (Qb+2*P)*(Qb-2*P);
    good := Discriminant(q) ne 0;
    C := HyperellipticCurve(q);
    zO := 2*l1*(1+x0^2);
    O := C![i, zO, 1]; T := C![i, -zO, 1];
    E, mp := EllipticCurve(C, O);
    eT := mp(T);
    Tor := TorsionSubgroup(E);
    print "EN-R3-TOR pair", lam, " x0=", x0, " good fibre:", good, " order(T)=", Order(eT), " TorsionSubgroup(E/Q(i)) invariants:", Invariants(Tor), " #=", #Tor;
  end for;
end for;
// (B) wall over the function field Q(i)(x)
Kx<x> := FunctionField(Fi); Rt<t> := PolynomialRing(Kx);
l0 := 1; l1 := 2; l2 := 3;
P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
q := (Qb+2*P)*(Qb-2*P);
C := HyperellipticCurve(q);
zO := 2*l1*(1+x^2);
O := C![i, zO, 1]; T := C![i, -zO, 1];
tS := 1/x; H := (l0+l1)*(x^2-1); zS := (x^2+1)*H/x^2;
print "EN-R3-TOR wall (1,2,3): S=(1/x, (x^2+1)H_0/x^2) on curve:", Evaluate(q, tS) eq zS^2;
S := C![tS, zS, 1];
E, mp := EllipticCurve(C, O);
eT := mp(T); eS := mp(S);
D := eS - eT;
print "EN-R3-TOR wall (1,2,3) over Q(i)(x): k*(S-T) == O for k=1..4:", [ IsZero(k*D) : k in [1..4] ], "  2T == O:", IsZero(2*eT), "  4T == O:", IsZero(4*eT);
print "EN-R3-TOR wall (1,2,3) over Q(i)(x): (S-T) generates Z/4 iff [false,false,false,true]";
// same at the other wall representative (2,1,3) (l0+l1 = l2) and a non-wall control (1,3,7) with a=0 (not a section there: A+ != 0)
for lam in [ [2,1,3], [1,2,-3] ] do
  l0 := lam[1]; l1 := lam[2]; l2 := lam[3];
  P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
  q := (Qb+2*P)*(Qb-2*P);
  C := HyperellipticCurve(q);
  zO := 2*l1*(1+x^2);
  O := C![i, zO, 1]; T := C![i, -zO, 1];
  tS := 1/x; H := (l0+l1)*(x^2-1); zS := (x^2+1)*H/x^2;
  onc := Evaluate(q, tS) eq zS^2;
  print "EN-R3-TOR wall", lam, " S on curve:", onc;
  if onc then
    S := C![tS, zS, 1]; E, mp := EllipticCurve(C, O); D := mp(S) - mp(T);
    print "EN-R3-TOR wall", lam, " k*(S-T) == O for k=1..4:", [ IsZero(k*D) : k in [1..4] ];
  end if;
end for;
print "EN-R3 PAIR TORSION DONE";
quit;

quit;
