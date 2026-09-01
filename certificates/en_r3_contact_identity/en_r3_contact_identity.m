// en_r3_contact_identity.m -- Magma leg for GPT R2 sec 8 identity (S), Core B 4.1 (lambda swap), Core A 3.1 (infinity rulings). ASCII only.
// Anchor EN-R3-CI. Re-run (detached) of the interactive check of 2026-08-25 19:00 JST so that script/log/meta persist on A9.
SetColumns(0);
print "EN-R3-CI START";
R<l0,l1,l2,a,x,t> := PolynomialRing(RationalField(), 6);
P := l0*x*(1+t^2) + l1*t*(1+x^2);
Q := l2*(1+x^2)*(1+t^2);
Delta := (Q+2*P)*(Q-2*P);
Am := (l0-l1)^2 - l2^2;
Ap := (l0+l1)^2 - l2^2;
H := (a^2*(l0-l1) + l0 + l1)*(x^2-1) - 4*a*l1*x;
F := FieldOfFractions(R);
tt := (a*x+1)/(x-a);
lhs := Evaluate(F!Delta, [F!l0,F!l1,F!l2,F!a,F!x,tt]) * (F!(x-a))^4;
ok, lhsP := IsCoercible(R, lhs);
print "EN-R3-CI (x-a)^4 Delta(x,(ax+1)/(x-a)) polynomial:", ok;
lhs2 := lhsP - (x^2+1)^2*H^2;
rhs := -(a^2+1)*(x^2+1)^4*(Am*a^2 + Ap);
print "EN-R3-CI S_IDENTITY:", lhs2 eq rhs;
assert lhs2 eq rhs;
// negative control: perturb H
print "EN-R3-CI NEGCTRL (H perturbed) identity fails:", not ((lhsP - (x^2+1)^2*(H+1)^2) eq rhs);
// Core B 4.1 over Q(i)
Fi<i> := QuadraticField(-1);
S<L0,L1,L2,X,T> := PolynomialRing(Fi, 5);
Ps := L0*X*(1+T^2) + L1*T*(1+X^2); Qs := L2*(1+X^2)*(1+T^2);
for s in [1,-1] do
  Ds := Qs + 2*s*Ps;
  v1 := Evaluate(Ds, [L0,L1,L2,S!i,T]);
  v2 := Evaluate(Ds, [L0,L1,L2,X,S!i]);
  print "EN-R3-CI CoreB D_s(i,t) s=", s, " == 2 s l0 i (1+t^2):", v1 eq 2*s*L0*i*(1+T^2), " ; l1 version:", v1 eq 2*s*L1*i*(1+T^2);
  print "EN-R3-CI CoreB D_s(x,i) s=", s, " == 2 s l1 i (1+x^2):", v2 eq 2*s*L1*i*(1+X^2), " ; l0 version:", v2 eq 2*s*L0*i*(1+X^2);
  assert v1 eq 2*s*L0*i*(1+T^2); assert v2 eq 2*s*L1*i*(1+X^2);
end for;
// Core A 3.1 leading coefficients
for s in [1,-1] do
  Ds := Q + 2*s*P;
  cx := Coefficient(Ds, x, 2); cy := Coefficient(Ds, t, 2);
  print "EN-R3-CI CoreA lead x^2 s=", s, " == l2(1+t^2)+2 s l1 t:", cx eq l2*(1+t^2)+2*s*l1*t;
  print "EN-R3-CI CoreA lead t^2 s=", s, " == l2(1+x^2)+2 s l0 x:", cy eq l2*(1+x^2)+2*s*l0*x;
  assert cx eq l2*(1+t^2)+2*s*l1*t; assert cy eq l2*(1+x^2)+2*s*l0*x;
end for;
// (1,3,7) exact: a^2 = -11/15
Ka<al> := NumberField(Polynomial([11/15, 0, 1]));
Rx<xx> := PolynomialRing(Ka);
Fx := FieldOfFractions(Rx);
ta := (al*xx+1)/(xx-al);
Pk := 1*Fx!xx*(1+ta^2) + 3*ta*(1+Fx!xx^2);
Qk := 7*(1+Fx!xx^2)*(1+ta^2);
Dk := Rx!((Qk^2-4*Pk^2)*(Fx!(xx-al))^4);
Hk := (al^2*(1-3) + 1+3)*(xx^2-1) - 4*al*3*xx;
issq, sq := IsSquare(Dk);
print "EN-R3-CI (1,3,7) a^2=-11/15 square:", issq, " equals ((x^2+1)H)^2:", Dk eq ((xx^2+1)*Hk)^2;
assert issq and (Dk eq ((xx^2+1)*Hk)^2);
// (1,1,1) a^2=3 ; wall (1,2,3) a=0
K3<b3> := NumberField(Polynomial([-3, 0, 1]));
R3<x3> := PolynomialRing(K3); F3 := FieldOfFractions(R3);
t3 := (b3*x3+1)/(x3-b3);
P3 := F3!x3*(1+t3^2) + t3*(1+F3!x3^2); Q3 := (1+F3!x3^2)*(1+t3^2);
D3 := R3!((Q3^2-4*P3^2)*(F3!(x3-b3))^4);
print "EN-R3-CI (1,1,1) a^2=3 square:", IsSquare(D3);
Rq<xq> := PolynomialRing(RationalField()); Fq := FieldOfFractions(Rq);
tw := 1/Fq!xq;
Pw := Fq!xq*(1+tw^2) + 2*tw*(1+Fq!xq^2); Qw := 3*(1+Fq!xq^2)*(1+tw^2);
Dw := Rq!((Qw^2-4*Pw^2)*(Fq!xq)^4);
print "EN-R3-CI wall (1,2,3) t=1/x square:", IsSquare(Dw);
print "EN-R3 CONTACT IDENTITY MAGMA DONE";
quit;

quit;
