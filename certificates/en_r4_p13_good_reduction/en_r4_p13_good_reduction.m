// en_r4_p13_good_reduction.m -- GPT R3 items 60-62: the branch model and the elliptic fibration of X_(1,3,7) have the SAME singularity data
// mod 13 as in characteristic 0, so the relative minimal model over Z_(13) is smooth and proper (good reduction of the K3).
// Anchor EN-R4-GR (predicate lines). ASCII only. Compares GF(13) and Q(i)/Q(i,a) side by side.
SetColumns(0);
print "EN-R4-GR START";
l0 := 1; l1 := 3; l2 := 7;
procedure branch(Fld, label)
  R<x0,x1> := PolynomialRing(Fld, 2);
  P := l0*x0*(1+x1^2) + l1*x1*(1+x0^2); Qb := l2*(1+x0^2)*(1+x1^2);
  Dp := Qb + 2*P; Dm := Qb - 2*P;
  // affine singular points of D+, D-, and of the product (tacnodes are intersection points of D+ and D-)
  for pr in [<"D+", Dp>, <"D-", Dm>] do
    I := ideal<R | pr[2], Derivative(pr[2], x0), Derivative(pr[2], x1)>;
    print "EN-R4-GR ", label, pr[1], " affine singular locus dimension:", Dimension(I), " (expect -1 = empty off the walls)";
  end for;
  // the three other affine charts of P^1 x P^1 (x0 = 1/u0, x1 = 1/u1): bidegree (2,2) homogenisation
  for ch in [<"(1/u0, x1)", [1,0]>, <"(x0, 1/u1)", [0,1]>, <"(1/u0, 1/u1)", [1,1]>] do
    Rc<u0,u1> := PolynomialRing(Fld, 2);
    a0 := ch[2][1] eq 1 select 1/u0 else u0; a1 := ch[2][2] eq 1 select 1/u1 else u1;
    Pc := l0*a0*(1+a1^2) + l1*a1*(1+a0^2); Qc := l2*(1+a0^2)*(1+a1^2);
    f0 := ch[2][1] eq 1 select u0^2 else 1; f1 := ch[2][2] eq 1 select u1^2 else 1;
    for pr in [<"D+", Rc!(f0*f1*(Qc+2*Pc))>, <"D-", Rc!(f0*f1*(Qc-2*Pc))>] do
      Ic := ideal<Rc | pr[2], Derivative(pr[2], u0), Derivative(pr[2], u1)>;
      // only the new points (u0 = 0 or u1 = 0) matter; report the singular locus on the boundary
      Ib := ch[2][1] eq 1 select Ic + ideal<Rc | u0> else Ic + ideal<Rc | u1>;
      print "EN-R4-GR ", label, pr[1], " chart", ch[1], " singular points on the boundary: dimension", Dimension(Ib), " (expect -1)";
    end for;
  end for;
  J := ideal<R | Dp, Dm>;
  print "EN-R4-GR ", label, " D+ meet D- : dimension", Dimension(J), " quotient dimension", QuotientDimension(J), " (expect 0-dimensional; 8 = 4 tacnodes x 2)";
  // the four tacnodes (+-i, +-i): i in the field?
  print "EN-R4-GR ", label, " irreducible D+:", IsIrreducible(Dp), " irreducible D-:", IsIrreducible(Dm);
  // intersection multiplicity at (i,i): localise
  if Characteristic(Fld) eq 13 then
    ii := Fld!5;   // 5^2 = 25 = -1 mod 13
  else
    ii := Fld.1;
  end if;
  print "EN-R4-GR ", label, " i^2 = -1 check:", ii^2 eq -1;
  for pt in [[ii,ii],[ii,-ii],[-ii,ii],[-ii,-ii]] do
    v := [Evaluate(Dp, pt), Evaluate(Dm, pt)];
    Rloc<u,v0> := PolynomialRing(Fld, 2);
    dp := Evaluate(Dp, [u+pt[1], v0+pt[2]]); dm := Evaluate(Dm, [u+pt[1], v0+pt[2]]);
    // tacnode test: both curves smooth at the point, same tangent, contact order 2 (intersection multiplicity 2)
    gp := [Evaluate(Derivative(Dp,x0),pt), Evaluate(Derivative(Dp,x1),pt)]; gm := [Evaluate(Derivative(Dm,x0),pt), Evaluate(Derivative(Dm,x1),pt)];
    Iloc := ideal<Rloc | dp, dm>;
    // intersection multiplicity at the origin = dim of local ring; compute via primary component at the maximal ideal
    Q := PrimaryDecomposition(Iloc);
    mult := 0;
    for q in Q do
      if Dimension(q) eq 0 and IsInRadical(u, q) and IsInRadical(v0, q) then mult := QuotientDimension(q); end if;
    end for;
    print "EN-R4-GR ", label, " point", pt, " on both:", v eq [0,0], " D+ smooth:", gp ne [0,0], " D- smooth:", gm ne [0,0], " parallel tangents:", gp[1]*gm[2]-gp[2]*gm[1] eq 0, " intersection multiplicity:", mult, " (tacnode of the pair <=> smooth, tangent, mult 2)";
  end for;
end procedure;
Qi<i> := QuadraticField(-1);
branch(Qi, "char0");
branch(GF(13), "char13");
// elliptic fibration over F(x): Kodaira data
procedure fibr(C, i, label)
  F<x> := FunctionField(C);
  Rt<t> := PolynomialRing(F);
  P := l0*x*(1+t^2) + l1*t*(1+x^2); Qb := l2*(1+x^2)*(1+t^2);
  q := (Qb+2*P)*(Qb-2*P);
  Hc := HyperellipticCurve(q);
  zO := 2*l1*(1+x^2);
  O := Hc![i, zO, 1];
  E, mp := EllipticCurve(Hc, O);
  LI := LocalInformation(E);
  print "EN-R4-GR ", label, " KodairaSymbols=", KodairaSymbols(E);
  print "EN-R4-GR ", label, " LocalInformation=", LI;
  print "EN-R4-GR ", label, " number of bad places:", #LI, " sum of v(Delta):", &+[l[2] : l in LI], " split flags:", [l[6] : l in LI];
  print "EN-R4-GR ", label, " j-invariant:", jInvariant(E);
end procedure;
fibr(Qi, i, "char0");
fibr(GF(13), GF(13)!5, "char13");
print "EN-R4 P13 GOOD REDUCTION DONE";
quit;
