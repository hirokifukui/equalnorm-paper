// en_r28_pair_torsion_labeled.m -- r28 (2026-08-31), GPT R27 Q100 / E-R28-3: the computations of en_r3_pair_torsion.m
// (A) pair-locus torsion by specialisation and (B) wall order of S-T, re-run so that EVERY result line carries its own
// component / wall label and fibre label. One line per (component, fibre) and one line per wall; no header lines are
// needed to assign a result line to its object. Byte-identical result lines for different objects can no longer occur.
// Mathematics unchanged from en_r3_pair_torsion.m (r3). ASCII only. Anchor prefix EN-R28-PTL.
SetColumns(0);
print "EN-R28-PTL START";
Fi<i> := QuadraticField(-1);
// (A) pair components (3,1,+1) and (3,1,-1), good fibres x0 = 2, 3, 5
for lam in [ [3,1,1], [3,1,-1] ] do
  l0 := lam[1]; l1 := lam[2]; l2 := lam[3];
  lab := l2 gt 0 select "(3,1,+1)" else "(3,1,-1)";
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
    inv := Invariants(Tor);
    invs := "[" cat &cat[ IntegerToString(inv[k]) cat (k lt #inv select "," else "") : k in [1..#inv] ] cat "]";
    print "EN-R28-PTL PAIR=" cat lab cat " X0=" cat IntegerToString(x0) cat " GOOD=" cat (good select "true" else "false")
          cat " ORDER_T=" cat IntegerToString(Order(eT)) cat " TORSION=" cat invs cat " SIZE=" cat IntegerToString(#Tor);
  end for;
end for;
// (B) walls over the function field Q(i)(x): S = (1/x, (x^2+1)(l0+l1)(x^2-1)/x^2), order of S - T, and 2T, 4T
Kx<x> := FunctionField(Fi); Rt<t> := PolynomialRing(Kx);
for lam in [ [1,2,3], [2,1,3], [1,2,-3] ] do
  l0 := lam[1]; l1 := lam[2]; l2 := lam[3];
  lab := "(" cat IntegerToString(l0) cat "," cat IntegerToString(l1) cat "," cat IntegerToString(l2) cat ")";
  P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
  q := (Qb+2*P)*(Qb-2*P);
  C := HyperellipticCurve(q);
  zO := 2*l1*(1+x^2);
  O := C![i, zO, 1]; T := C![i, -zO, 1];
  tS := 1/x; H := (l0+l1)*(x^2-1); zS := (x^2+1)*H/x^2;
  onc := Evaluate(q, tS) eq zS^2;
  if onc then
    S := C![tS, zS, 1]; E, mp := EllipticCurve(C, O); eT := mp(T); D := mp(S) - eT;
    ks := [ IsZero(k*D) select "true" else "false" : k in [1..4] ];
    print "EN-R28-PTL WALL=" cat lab cat " S_ON_CURVE=true K_S_MINUS_T_ZERO=[" cat ks[1] cat "," cat ks[2] cat "," cat ks[3] cat "," cat ks[4] cat "]"
          cat " TWO_T_ZERO=" cat (IsZero(2*eT) select "true" else "false") cat " FOUR_T_ZERO=" cat (IsZero(4*eT) select "true" else "false");
  else
    print "EN-R28-PTL WALL=" cat lab cat " S_ON_CURVE=false";
  end if;
end for;
// (C) negative control: the non-wall weight (1,3,7) -- the a = 0 point t = 1/x is not on the curve (mirrors the Sage control PTSB_A0_137_NEGCTRL)
l0 := 1; l1 := 3; l2 := 7;
P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2); q := (Qb+2*P)*(Qb-2*P);
tS := 1/x; H := (l0+l1)*(x^2-1); zS := (x^2+1)*H/x^2;
print "EN-R28-PTL NEGCTRL WEIGHT=(1,3,7) S_ON_CURVE=" cat (Evaluate(q, tS) eq zS^2 select "true" else "false");
print "EN-R28-PTL DONE";
quit;
