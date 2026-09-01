// en_r2_coreC_charts.m -- local charts for Theorem C (b),(c), all lambda symbolic (2026-08-25, claude.ai).
// (C1) at each tacnode p in {(+-i,+-i)}: grad D+ != 0, grad D- != 0, gradients proportional, ratio v0 != 0; local colength of (D+,D-) at p = 2.
// (C2) at each tacnode: solve D+ = 0 as x1 = phi(x0) to order 2 (implicit function, since dD+/dx1 != 0), and D-(x0,phi(x0)) = w s^2 + O(s^3)
//      with vanishing s^1 term and w != 0 (simple tangency, I_p = 2) -> bidouble local form u_-^2 - v u_+^2 = l2 w x^2 is an A1.
// (C3) tangent-cone conic C: u_-^2 - v u_+^2 - l2 w x^2 = 0 in P^2_{x:u+:u-}; delta = [x:u+:u-] -> [-x:u+:u-]: fixed set on C = line {x=0} cap C
//      = two distinct points (v != 0), and [1:0:0] not on C (l2 w != 0): two fixed points per tacnode.
// (C4) wall nodes: quadratic part of D+ at its node is a nondegenerate binary quadratic form (A1); l2 * D-(node) = 8 l2^2 != 0 so u_- has two
//      sheets u_- = +-c, exchanged by delta; each sheet u_+^2 = l2 q(x,y) is A1. Same for D-.
// Anchors EN-R2-C1..C4. ASCII only. Final line "EN-R2 CORE C CHARTS DONE".
SetColumns(0);
print "EN-R2 CHARTS START";
Fi<i> := QuadraticField(-1);
Fl<l0,l1,l2> := FunctionField(Fi, 3);
R<x0,x1> := PolynomialRing(Fl, 2);
P := l0*x0*(1+x1^2) + l1*x1*(1+x0^2); Q := l2*(1+x0^2)*(1+x1^2);
Dp := Q + 2*P; Dm := Q - 2*P;
tac := [ [i,i], [i,-i], [-i,i], [-i,-i] ];
// ---- C1 ----
I := ideal<R | Dp, Dm>;
pd := PrimaryDecomposition(I);
print "EN-R2-C1 number of primary components of (D+,D-):", #pd;
for J in pd do print "EN-R2-C1   component colength =", QuotientDimension(J), " radical =", Basis(Radical(J)); end for;
assert #pd eq 4 and &and[ QuotientDimension(J) eq 2 : J in pd ];
for p in tac do
  gp := [ Evaluate(Derivative(Dp,k), p) : k in [1,2] ]; gm := [ Evaluate(Derivative(Dm,k), p) : k in [1,2] ];
  det := gp[1]*gm[2] - gp[2]*gm[1];
  v0 := gp[2] ne 0 select gm[2]/gp[2] else gm[1]/gp[1];
  print "EN-R2-C1 tacnode", p, ": grad D+ =", gp, " grad D- =", gm, " det =", det, " ratio v0 =", v0;
  assert gp ne [0,0] and gm ne [0,0] and det eq 0 and v0 ne 0 and gp[2] ne 0;
end for;
// ---- C2: implicit function to order 2 ----
S<s> := PolynomialRing(Fl);
for p in tac do
  // x1 = p2 + a1 s + a2 s^2 with x0 = p1 + s; solve D+(p1+s, phi) = O(s^3)
  A<a1,a2> := PolynomialRing(Fl, 2);
  SA<sa> := PolynomialRing(A);
  phi := p[2] + a1*sa + a2*sa^2;
  e := Evaluate(Dp, [p[1] + sa, phi]);
  c1 := Coefficient(e,1); c2 := Coefficient(e,2);
  // c1 is linear in a1, c2 is linear in a2 (given a1)
  a1v := -Evaluate(c1, [0,0]) / (Evaluate(c1,[1,0]) - Evaluate(c1,[0,0]));
  c2a := Evaluate(c2, [a1v, 0]); c2b := Evaluate(c2, [a1v, 1]);
  a2v := -c2a / (c2b - c2a);
  phiv := p[2] + a1v*s + a2v*s^2;
  chk := Evaluate(Dp, [p[1] + s, phiv]);
  assert Coefficient(chk,0) eq 0 and Coefficient(chk,1) eq 0 and Coefficient(chk,2) eq 0;
  r := Evaluate(Dm, [p[1] + s, phiv]);
  w := Coefficient(r,2);
  print "EN-R2-C2 tacnode", p, ": phi = ", phiv, "  D-|_{D+=0} = ", Coefficient(r,0), "+", Coefficient(r,1), "s +", w, "s^2 + ...";
  assert Coefficient(r,0) eq 0 and Coefficient(r,1) eq 0 and w ne 0;
  print "EN-R2-C2   w =", w, " (nonzero: simple tangency, I_p = 2)";
end for;
// ---- C3: conic fixed points (symbolic v, w) ----
Fvw<v,w,m2> := FunctionField(Rationals(), 3);
Rc<X,Up,Um> := PolynomialRing(Fvw, 3);
C := Um^2 - v*Up^2 - m2*w*X^2;
Mx := Matrix(Fvw, 3,3, [ -m2*w,0,0, 0,-v,0, 0,0,1 ]);
print "EN-R2-C3 conic matrix det =", Determinant(Mx), " (nonzero => smooth conic)";
assert Determinant(Mx) ne 0;
Cx0 := Evaluate(C, [0, Up, Um]);   // restriction to the line x = 0
print "EN-R2-C3 C cap {x=0}:", Cx0, " -> u_- = +- sqrt(v) u_+ : two distinct points iff v != 0";
assert Discriminant(UnivariatePolynomial(Evaluate(Cx0,[0,1,Um]))) ne 0;
print "EN-R2-C3 [1:0:0] on C ?", Evaluate(C,[1,0,0]) eq 0, " (value =", Evaluate(C,[1,0,0]), ")";
assert Evaluate(C,[1,0,0]) ne 0;
// delta = [x:u+:u-] -> [-x:u+:u-] fixes exactly {x=0} and [1:0:0] projectively -> 2 fixed points on C
print "EN-R2-C3 VERDICT: delta has exactly two fixed points on each tacnode exceptional conic";
// ---- C4: wall nodes ----
Fw<w0,w1> := FunctionField(Rationals(), 2);
Rw<z0,z1> := PolynomialRing(Fw, 2);
for e0 in [1,-1] do for e1 in [1,-1] do
  w2 := e0*w0 + e1*w1;
  Pw := w0*z0*(1+z1^2) + w1*z1*(1+z0^2); Qw := w2*(1+z0^2)*(1+z1^2);
  Dpw := Qw + 2*Pw; Dmw := Qw - 2*Pw;
  for pair in [<"D+",Dpw,Dmw>, <"D-",Dmw,Dpw>] do
    D := pair[2]; Do := pair[3];
    V := Variety(ideal<Rw | D, Derivative(D,1), Derivative(D,2)>); pt := V[1];
    Rs<s0,s1> := PolynomialRing(Fw, 2);
    loc := Evaluate(D, [pt[1] + s0, pt[2] + s1]);
    quad := &+[ MonomialCoefficient(loc, s0^a*s1^(2-a))*s0^a*s1^(2-a) : a in [0..2] ];
    A := MonomialCoefficient(quad, s0^2); B := MonomialCoefficient(quad, s0*s1); Cc := MonomialCoefficient(quad, s1^2);
    disc := B^2 - 4*A*Cc;
    other := w2*Evaluate(Do, [pt[1],pt[2]]);
    print "EN-R2-C4 wall l2 =", e0, "*l0 +", e1, "*l1,", pair[1], "node", pt, ": quadratic part", quad, " disc =", disc, "  l2*other =", other;
    assert MonomialCoefficient(loc,Rs!1) eq 0 and MonomialCoefficient(loc,s0) eq 0 and MonomialCoefficient(loc,s1) eq 0;
    assert disc ne 0 and other ne 0;
  end for;
end for; end for;
print "EN-R2-C4 VERDICT: each wall node is a nondegenerate quadratic singularity of its factor, the other factor is a unit (8 l2), so the bidouble cover has two A1 sheets exchanged by delta";
print "EN-R2 CORE C CHARTS DONE";
quit;
quit;
