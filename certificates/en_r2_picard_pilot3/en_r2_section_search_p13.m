// en_r2_section_search_p13.m -- brute-force search for sections of the base-x0 fibration over F_p(x), weight (1,3,7), p = 13 and 29.
// A section = t(x) in F_p(x) with quart(x, t(x)) a square in F_p(x). Search t = a(x)/b(x), deg a, deg b <= 2 (b monic), plus t = infinity is excluded.
// Records every solution (t, sqrt) and, for the known ones (t = +-i constant), tags them. Anchors EN-R2-SS. ASCII only.
SetColumns(0);
print "EN-R2-SS START";
L := [1,3,7]; l0 := L[1]; l1 := L[2]; l2 := L[3];
for p in [13, 29] do
  F := GF(p); Kx<x> := FunctionField(F); Rt<t> := PolynomialRing(Kx);
  P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
  quart := (Qb+2*P)*(Qb-2*P);
  Rx<X> := PolynomialRing(F);
  i := Sqrt(F!(-1));
  found := 0; nchecked := 0;
  polys2 := [ Rx![c0,c1,c2] : c0,c1,c2 in F ];
  monic := [ b : b in polys2 | b ne 0 and IsMonic(b) ];
  for a in polys2 do for b in monic do
    if GCD(a,b) ne 1 then continue; end if;
    tt := Kx!(a) / Kx!(b);
    val := Evaluate(quart, tt);
    nchecked +:= 1;
    if IsSquare(val) then
      found +:= 1;
      tag := (tt eq Kx!i) select "t=+i (known)" else ((tt eq Kx!(-i)) select "t=-i (known)" else "NEW");
      print "EN-R2-SS p=", p, " section t =", tt, " ", tag;
    end if;
  end for; end for;
  print "EN-R2-SS p=", p, " checked", nchecked, " candidates (deg a, deg b <= 2), found", found;
end for;
print "EN-R2 SECTION SEARCH DONE";
quit;
quit;
