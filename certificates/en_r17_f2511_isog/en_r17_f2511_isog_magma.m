// en_r17_f2511_isog_magma.m -- r17 (2026-08-27), Magma second leg of en_r17_f2511_isog_sage: F_p-bar isogeny classes of the reductions of the
// Legendre pair E_al, E_be at split primes of L = Q(sqrt D) of good reduction; a differing class (ss vs ordinary, or different sqfree(a^2-4p)) at one prime
// proves non-isogeny over Qbar. Both fibres; controls E_al vs E_{1/al} (isomorphic) and E_al vs the 2-isogenous curve. ASCII only. Anchor EN-R17-F2511M.
SetColumns(0);
print "EN-R17-F2511M START";
function Legendre(K, t) return EllipticCurve([K | 0, -(1+t), 0, t, 0]); end function;
function Class(E, P, p)
  Ep := Reduction(E, P); a := p + 1 - #Ep;
  if a mod p eq 0 then return <a, "ss">; end if;
  return <a, SquarefreeFactorization(a^2 - 4*p)>;
end function;
function Separate(E1, E2, L, bad, pmax)
  wit := [];
  OL := MaximalOrder(L);
  for p in PrimesUpTo(pmax) do
    if p le 2 or p in bad then continue; end if;
    fac := Factorization(p*OL);
    if #fac ne 2 then continue; end if;
    P := fac[1][1];
    c1 := Class(E1, P, p); c2 := Class(E2, P, p);
    if c1[2] cmpne c2[2] then Append(~wit, <p, c1[1], c2[1], Sprint(c1[2]), Sprint(c2[2])>); end if;
  end for;
  return wit;
end function;
Qy<y> := PolynomialRing(Rationals());
for data in [ <"(2,5,11)", 14, 71, 12, 25>, <"(1,3,7)", 165, 19, 1, 6> ] do
  label := data[1]; D := data[2];
  L<s> := NumberField(y^2 - D);
  al := (data[3] + data[4]*s)/data[5]; be := (data[3] - data[4]*s)/data[5];
  Ea := Legendre(L, al); Eb := Legendre(L, be);
  bad := {2};
  for E in [Ea, Eb] do
    for f in Factorization(Discriminant(E)*MaximalOrder(L)) do Include(~bad, Generator(f[1] meet Integers())); end for;
  end for;
  wit := Separate(Ea, Eb, L, bad, 200);
  print "EN-R17-F2511M ", label, " bad primes ", Sprint(Sort(SetToSequence(bad))), " ; separating split primes below 200 (p, a_p(E_al), a_p(E_be), class, class): ", Sprint(wit);
  print "EN-R17-F2511M ", label, " VERDICT: E_al and E_be NOT isogenous over Qbar: ", #wit gt 0, " ; witnesses ", #wit;
  Ec := Legendre(L, 1/al);
  T2 := Ea![0, 0]; Eiso := IsogenyFromKernel(Ea, PolynomialRing(L).1);   // x-coordinate polynomial of the kernel {O, (0,0)}: x
  badc := bad;
  for E in [Ec, Eiso] do
    for f in Factorization(Discriminant(E)*MaximalOrder(L)) do Include(~badc, Generator(f[1] meet Integers())); end for;
  end for;
  w1 := Separate(Ea, Ec, L, badc, 200); w2 := Separate(Ea, Eiso, L, badc, 200);
  print "EN-R17-F2511M ", label, " CONTROLS: isomorphic pair separating primes ", #w1, " (expect 0) ; 2-isogenous pair separating primes ", #w2, " (expect 0) ; both zero: ", (#w1 eq 0) and (#w2 eq 0);
end for;
print "EN-R17-F2511M DONE";
quit;
