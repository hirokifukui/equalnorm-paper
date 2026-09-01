// en_r2_picard_pilot3.m -- Core D pilot stage 3' feasibility [MC-TEST] (2026-08-25, claude.ai).
// Weight (1,3,7) generic. Primes p = 1 mod 4 (i in F_p => the universal section T=(i,-) and the I8 fibres at x=+-i are F_p-rational,
// and X ~= J over F_p(x0)). For q in {p, p^2}: N_q = sum over x in P^1(F_q) of #(fibre of the minimal regular model of J)(F_q):
//   good fibre: #E_x(F_q); I_n split: n q; I_n non-split: q+2 (n odd), 2q+2 (n even). Split iff -c6 is a nonzero square at the place.
// Known algebraic classes: 17 (F, O, 14 I8-components, T), all rational when both I8 are split => trace 17 q.
// Remaining degree-5 factor of the Frobenius charpoly on H^2 has a forced root +-q; write it (t - e q)(t^4 + a t^3 + b t^2 + a q^2 t + q^4).
// From Tr1 = N_p - 1 - p^2 - 17p and Tr2 = N_{p^2} - 1 - p^4 - 17p^2: for each e in {+1,-1}: a = -(Tr1 - e p), b = (a^2 - (Tr2 - p^2))/2 ... see code.
// Then test whether the quartic has a root of the form p*zeta (zeta root of unity): if not (for the consistent e), rho(X_Fpbar) = 18.
// ASCII only. Anchors EN-R2-PIL. Final line "EN-R2 PICARD PILOT3 DONE".
SetColumns(0);
print "EN-R2-PIL START weight (1,3,7)";
lam := [1,3,7]; l0 := lam[1]; l1 := lam[2]; l2 := lam[3]; LAM := lam;
// count one finite fibre x = a of E over F_q(x) (E given by [0,0,0,-27I,-27J] with I,J polynomial in x)
function count_finite(E, a, q)
  Kx := BaseRing(E); x := Kx.1; Ii := aInvariants(E);
  bads := [ pl : pl in BadPlaces(E) | Degree(pl) eq 1 and Degree(Denominator(pl)) eq 0 ];
  for pl in bads do
    num := Numerator(pl);
    if -Coefficient(num,0)/Coefficient(num,1) eq a then
      li, Emin := LocalInformation(E, pl);
      ks := Sprint(li[5]); n := li[2]; c := li[4];
      if ks eq "I0" then
        Ea := EllipticCurve([ Evaluate(cc, a) : cc in aInvariants(Emin) ]);
        return #Ea, <Sprint(a), "I0(nonminimal)", c, true, #Ea>, true;
      end if;
      assert ks[1] eq "I" and ks[2] ne "I" and ks[2] ne "V" and ks[#ks] ne "*";
      v := Evaluate(cInvariants(Emin)[2], a);
      split := IsSquare(-v);
      if split then fc := n*q; else fc := IsOdd(n) select q+2 else 2*q+2; end if;
      return fc, <Sprint(a), ks, c, split, fc>, false;
    end if;
  end for;
  Ea := EllipticCurve([ Evaluate(c, a) : c in Ii ]);
  return #Ea, <>, true;
end function;

function build_E(Kx, l0, l1, l2)
  x := Kx.1; Rt<t> := PolynomialRing(Kx);
  P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
  quart := (Qb+2*P)*(Qb-2*P);
  a0:=Coefficient(quart,4); a1:=Coefficient(quart,3); a2:=Coefficient(quart,2); a3:=Coefficient(quart,1); a4:=Coefficient(quart,0);
  Ii := 12*a0*a4 - 3*a1*a3 + a2^2;
  Jj := 72*a0*a2*a4 - 27*a0*a3^2 - 27*a1^2*a4 + 9*a1*a2*a3 - 2*a2^3;
  return EllipticCurve([Kx| 0,0,0, -27*Ii, -27*Jj]);
end function;

function fibre_count(E, q)
  F := BaseRing(BaseRing(E)); Kx := BaseRing(E); x := Kx.1;
  badinfo := []; N := 0; nbad := 0; cnt_good := 0;
  for a in F do
    fc, info, good := count_finite(E, a, q);
    N +:= fc; if good then cnt_good +:= 1; else nbad +:= 1; end if;
    if #info gt 0 then Append(~badinfo, info); end if;
  end for;
  // infinity via the base change x = 1/y (the surface is symmetric under x -> 1/x up to relabeling; we simply recount fibre y = 0)
  Ky<y> := FunctionField(F);
  // quart(1/y, t) * y^4 has the same I, J up to y^8, y^12 scaling; build directly with the weights and x := 1/y is not polynomial, so use
  // the identity: the base-x0 fibration of the surface with x0 -> 1/x0 is the base-x0 fibration with P,Q transformed; we reconstruct from quart.
  Rt<t> := PolynomialRing(Ky);
  l0 := LAM[1]; l1 := LAM[2]; l2 := LAM[3];
  xi := 1/y;
  P := l0*xi*(1+t^2) + l1*t*(1+xi^2); Qb := l2*(1+xi^2)*(1+t^2);
  quart := (Qb+2*P)*(Qb-2*P) * y^4;   // polynomial in y
  a0:=Coefficient(quart,4); a1:=Coefficient(quart,3); a2:=Coefficient(quart,2); a3:=Coefficient(quart,1); a4:=Coefficient(quart,0);
  Ii := 12*a0*a4 - 3*a1*a3 + a2^2;
  Jj := 72*a0*a2*a4 - 27*a0*a3^2 - 27*a1^2*a4 + 9*a1*a2*a3 - 2*a2^3;
  Ey := EllipticCurve([Ky| 0,0,0, -27*Ii, -27*Jj]);
  fc, info, good := count_finite(Ey, F!0, q);
  N +:= fc; if good then cnt_good +:= 1; else nbad +:= 1; end if;
  if #info gt 0 then info[1] := "inf"; Append(~badinfo, info); end if;
  return N, cnt_good, nbad, badinfo, BadPlaces(E);
end function;


for p in [41] do
  print "EN-R2-PIL ===== p =", p;
  tr := [];
  for e in [1,2,3] do
    q := p^e; Fq := GF(q); Kx<x> := FunctionField(Fq);
    E := build_E(Kx, l0, l1, l2);
    N, ng, nb, badinfo, bad := fibre_count(E, q);
    i8split := &and[ b[4] : b in badinfo | b[2] eq "I8" ];
    print "EN-R2-PIL q=", q, " N_q =", N, " good:", ng, " bad deg-1:", nb, " I8 split:", i8split;
    assert i8split;
    Append(~tr, N - 1 - q^2 - 17*q);
  end for;
  t1 := tr[1]; t2 := tr[2]; t3 := tr[3];
  R<T> := PolynomialRing(Rationals());
  for e in [1,-1] do
    a := -(t1 - e*p); b := (a^2 - (t2 - p^2)) / 2; c := a*p^2;
    e1 := -a; e2 := b; e3 := -c;
    p1 := e1; p2 := e1*p1 - 2*e2; p3 := e1*p2 - e2*p1 + 3*e3;
    match := (e*p^3 + p3) eq t3;
    quartic := T^4 + a*T^3 + b*T^2 + a*p^2*T + p^4;
    normalized := Evaluate(quartic, p*T) / p^4;
    fac := Factorization(normalized);
    val := Evaluate(normalized, 1);   // = Q(1/p) with Q(T) = prod (1 - beta_i T)
    sqfree := val eq 0 select "ROOT p PRESENT" else SquarefreeFactorization(Numerator(val*p));
    print "EN-R2-PIL p=", p, " e=", e, " N3-consistent:", match, " a=", a, " b=", b, " factorization:", fac, " Q(1/p)=", val, " p*Q(1/p)=", val*p, " squarefree part of numerator(p*Q(1/p)):", sqfree, " denominator:", Denominator(val*p);
  end for;
end for;
print "EN-R2 PICARD PILOT3 P37_41 DONE";
quit;
