// en_r21_phi2_absirr.m -- Magma second leg for absolute irreducibility (GPT R20 P2 items 19-26)
// Construction of the chart numerator is verbatim from en_r19_phi2.m (provenance: same symmetric-function build).
SetColumns(0);
QQ := Rationals();
R2<X,Y> := PolynomialRing(QQ,2);
Phi2 := X^3 + Y^3 - X^2*Y^2 + 1488*(X^2*Y + X*Y^2) - 162000*(X^2 + Y^2)
        + 40773375*X*Y + 8748000000*(X + Y) - 157464000000000;
print "GATE0 PHI2 SYMMETRY:", Phi2 eq Evaluate(Phi2,[Y,X]);
print "GATE0 PHI2(1728,287496)=0:", Evaluate(Phi2,[QQ!1728,QQ!287496]) eq 0;
print "GATE0 PHI2(0,54000)=0:", Evaluate(Phi2,[QQ!0,QQ!54000]) eq 0;
K<w0,w2> := FunctionField(QQ,2);
e1 := 1 + w2 - w0;  e2 := w2;
P<z> := PolynomialRing(K);
L<al> := quo< P | z^2 - e1*z + e2 >;
be := L!e1 - al;
NT := func< t | 256*(t^2 - t + 1)^3 >;
DT := func< t | t^2*(t - 1)^2 >;
num_s := NT(al)*DT(be) + NT(be)*DT(al);
num_p := NT(al)*NT(be);
den   := DT(al)*DT(be);
es := Eltseq(num_s); ep := Eltseq(num_p); ed := Eltseq(den);
print "GATE1 SYMMETRIC:", (#es lt 2 or es[2] eq 0) and (#ep lt 2 or ep[2] eq 0) and (#ed lt 2 or ed[2] eq 0);
S1 := es[1]; P1 := ep[1]; DD := ed[1];
js := S1/DD; jp := P1/DD;
val := js^3 - 3*jp*js - jp^2 + 1488*jp*js - 162000*(js^2 - 2*jp) + 40773375*jp + 8748000000*js - 157464000000000;
RS<Sv,Pv> := PolynomialRing(QQ,2);
Phi2SP := Sv^3 - 3*Pv*Sv - Pv^2 + 1488*Pv*Sv - 162000*(Sv^2 - 2*Pv) + 40773375*Pv + 8748000000*Sv - 157464000000000;
print "GATE1 SP REWRITE:", Evaluate(Phi2SP,[X+Y,X*Y]) eq Phi2;
num := Numerator(val);
Pw<W0,W2> := PolynomialRing(QQ,2);
numP := Pw!num;
d := TotalDegree(numP);
print "GATE2 CHART NUMERATOR DEGREE:", d;
// Homogenisation to P^2_w (items 24-25): F := W1^d * num(W0/W1, W2/W1)
P3<HW0,HW1,HW2> := PolynomialRing(QQ,3);
mono := Monomials(numP); coef := Coefficients(numP);
F := P3!0;
for i in [1..#mono] do
  a := Degree(mono[i], W0); b := Degree(mono[i], W2);
  F := F + coef[i]*HW0^a*HW2^b*HW1^(d - a - b);
end for;
print "GATE3 F HOMOGENEOUS DEG 18:", IsHomogeneous(F) and TotalDegree(F) eq 18;
// dehomogenisation round trip (item 24)
deh := Evaluate(F, [Pw.1, Pw!1, Pw.2]);
print "GATE3 DEHOM ROUND TRIP:", deh eq numP;
// no coordinate line divides F (item 25, homogeneous level); F coprime to W0 W1 W2
print "GATE4 W0 DIVIDES F:", IsDivisibleBy(F, HW0);
print "GATE4 W1 DIVIDES F:", IsDivisibleBy(F, HW1);
print "GATE4 W2 DIVIDES F:", IsDivisibleBy(F, HW2);
print "GATE4 GCD(F, W0*W1*W2) trivial:", GCD(F, HW0*HW1*HW2) eq 1;
// homogeneous factorisation
fac := Factorization(F);
print "GATE5 N FACTORS:", #fac;
allmult1 := true;
for f in fac do
  if f[2] ne 1 then allmult1 := false; end if;
end for;
print "GATE5 ALL MULT 1:", allmult1;
// expected components: S3 orbit of the conic W0^2-16W1W2 and of the quartic Q0
C0 := HW0^2 - 16*HW1*HW2;  C1 := HW1^2 - 16*HW0*HW2;  C2 := HW2^2 - 16*HW0*HW1;
Q0 := 16*HW0^4 - 48*HW0^3*(HW1+HW2) + 48*HW0^2*(HW1^2+HW2^2) - 208*HW0^2*HW1*HW2
      - 16*HW0*(HW1^3+HW2^3) - HW1^2*HW2^2;
Q1 := Evaluate(Q0, [HW1,HW0,HW2]);
Q2 := Evaluate(Q0, [HW2,HW1,HW0]);
expected := [C0,C1,C2,Q0,Q1,Q2];
enames := ["C0","C1","C2","Q0","Q1","Q2"];
// primitive normal form: integral, content 1, positive leading coefficient
function PNF(f)
  cs := Coefficients(f);
  dens := [Denominator(c) : c in cs];
  l := LCM(dens);
  g := f*l;
  ics := [Integers()!c : c in Coefficients(g)];
  ct := GCD(ics);
  g := g div ct;
  if LeadingCoefficient(g) lt 0 then g := -g; end if;
  return g;
end function;
facPNF := [PNF(f[1]) : f in fac];
matched := 0;
for i in [1..#expected] do
  e := PNF(expected[i]);
  hit := false;
  for g in facPNF do
    if g eq e then hit := true; break; end if;
  end for;
  print "GATE6 FACTOR MATCH", enames[i], ":", hit;
  if hit then matched := matched + 1; end if;
end for;
print "GATE6 ALL SIX MATCHED:", matched eq 6 and #fac eq 6;
// BODY (item 19): absolute irreducibility of all six components
PP2<u0,u1,u2> := ProjectiveSpace(QQ,2);
for i in [1..#expected] do
  g := Evaluate(expected[i], [u0,u1,u2]);
  Cv := Curve(PP2, g);
  print "BODY ABSIRR", enames[i], ":", IsAbsolutelyIrreducible(Cv);
end for;
// PLANTED NEGATIVE CONTROLS: Q-irreducible but NOT absolutely irreducible
neg1 := u0^2 + u1^2;                    // splits over Q(i)
neg2 := u0^4 + u1^2*u2^2;               // = (u0^2 - i u1 u2)(u0^2 + i u1 u2)
print "NEGCTRL1 Q-IRRED:", IsIrreducible(u0^2 + u1^2);
print "NEGCTRL1 ABSIRR (expect false):", IsAbsolutelyIrreducible(Curve(PP2, neg1));
print "NEGCTRL2 Q-IRRED:", IsIrreducible(u0^4 + u1^2*u2^2);
print "NEGCTRL2 ABSIRR (expect false):", IsAbsolutelyIrreducible(Curve(PP2, neg2));
// CANONICAL DUMP (item 23): primitive normal forms for hashing on the command node
for i in [1..#expected] do
  print "CANONICAL", enames[i], ":", PNF(expected[i]);
end for;
print "CANONICAL F_PNF_NMONOMIALS:", #Monomials(PNF(F));
print "R21 EN_R21_PHI2_ABSIRR DONE";
quit;
quit;
