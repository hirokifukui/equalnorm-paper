// en_r19_phi2.m — Magma second leg, from scratch: Phi_2 pullback to the w-plane (chart w1=1)
SetColumns(0);
QQ := Rationals();
R2<X,Y> := PolynomialRing(QQ,2);
Phi2 := X^3 + Y^3 - X^2*Y^2 + 1488*(X^2*Y + X*Y^2) - 162000*(X^2 + Y^2)
        + 40773375*X*Y + 8748000000*(X + Y) - 157464000000000;
print "PHI2 SYMMETRY:", Phi2 eq Evaluate(Phi2,[Y,X]);
// exact fidelity: known rational 2-isogenous j-pairs (i,2i): (1728, 287496); (rho,2rho): (0, 54000)
print "PHI2(1728,287496)=0:", Evaluate(Phi2,[QQ!1728,QQ!287496]) eq 0;
print "PHI2(0,54000)=0:", Evaluate(Phi2,[QQ!0,QQ!54000]) eq 0;
K<w0,w2> := FunctionField(QQ,2);
e1 := 1 + w2 - w0;  e2 := w2;   // alpha+beta, alpha*beta on the chart w1=1
P<z> := PolynomialRing(K);
L<al> := quo< P | z^2 - e1*z + e2 >;
be := L!e1 - al;
NT := func< t | 256*(t^2 - t + 1)^3 >;
DT := func< t | t^2*(t - 1)^2 >;
num_s := NT(al)*DT(be) + NT(be)*DT(al);
num_p := NT(al)*NT(be);
den   := DT(al)*DT(be);
// symmetric elements: coefficient of z must vanish
es := Eltseq(num_s); ep := Eltseq(num_p); ed := Eltseq(den);
print "SYMMETRIC (z-coeffs zero):", (#es lt 2 or es[2] eq 0) and (#ep lt 2 or ep[2] eq 0) and (#ed lt 2 or ed[2] eq 0);
S1 := es[1]; P1 := ep[1]; DD := ed[1];
js := S1/DD; jp := P1/DD;
// Phi2(j1,j2) via elementary symmetric: rewrite Phi2 in S=X+Y, P=XY by direct expansion
// Phi2 = S^3-3PS - P^2 + 1488 P S - 162000 (S^2-2P) + 40773375 P + 8748000000 S - 157464000000000
val := js^3 - 3*jp*js - jp^2 + 1488*jp*js - 162000*(js^2 - 2*jp) + 40773375*jp + 8748000000*js - 157464000000000;
// cross-check the S,P rewrite exactly:
RS<Sv,Pv> := PolynomialRing(QQ,2);
Phi2SP := Sv^3 - 3*Pv*Sv - Pv^2 + 1488*Pv*Sv - 162000*(Sv^2 - 2*Pv) + 40773375*Pv + 8748000000*Sv - 157464000000000;
print "SP REWRITE CHECK:", Evaluate(Phi2SP,[X+Y,X*Y]) eq Phi2;
num := Numerator(val); denf := Denominator(val);
Pw<W0,W2> := PolynomialRing(QQ,2);
numP := Pw!num;
print "NUMERATOR DEGREE:", TotalDegree(numP);
fac := Factorization(numP);
print "N FACTORS:", #fac;
for f in fac do
  print "  deg", TotalDegree(f[1]), " mult", f[2], ":", f[1];
end for;
// known diagonal factors must not divide
Dw := (W0 - 1 - W2)^2 - 4*W2;
known := [Dw, W0-1, W0-W2, 1-W2, W0 + W0*W2 + W2, W0, W2];
names := ["walls","L01","L02","L12","conic-sum","w0","w2"];
for i in [1..#known] do
  print "KNOWN", names[i], "divides:", IsDivisibleBy(numP, Pw!known[i]);
end for;
print "EN-R19-PHI2 MAGMA DONE";
quit;
