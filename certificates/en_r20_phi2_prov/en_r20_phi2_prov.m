// en_r20_phi2_prov (Magma leg): provenance of the input polynomial Phi_2
// GPT R19 items 27-32, 34. Gates: database eq / symmetry / kernel-derived
// isogeny pairs / planted mutation controls (one symmetric, one asymmetric).
QQ := Rationals();
R2<X,Y> := PolynomialRing(QQ,2);
// hard-coded Phi_2, verbatim the en_r19_phi2.m input:
Phi2 := X^3 + Y^3 - X^2*Y^2 + 1488*(X^2*Y + X*Y^2) - 162000*(X^2 + Y^2)
        + 40773375*X*Y + 8748000000*(X + Y) - 157464000000000;
// GATE 1: equality with Magma's own database polynomial (independent table)
DB := ClassicalModularPolynomial(2);
S2<x,y> := Parent(DB);
h := hom< R2 -> S2 | [x,y] >;
print "GATE1 DB EQ:", h(Phi2) eq DB;
// GATE 2: symmetry
print "GATE2 SYMMETRY:", Phi2 eq Evaluate(Phi2,[Y,X]);
// GATE 3: 2-isogenous j-pairs DERIVED from kernels (not imported from memory)
E1 := EllipticCurve([QQ| -1, 0]);  // j = 1728
print "GATE3a j(E1) eq 1728:", jInvariant(E1) eq 1728;
S1 := SubgroupScheme(E1, Polynomial([QQ| -1,1]));  // kernel x = 1
E1q, phi1 := IsogenyFromKernel(S1);
j1q := jInvariant(E1q);
print "GATE3b derived j(E1/ker):", j1q;
print "GATE3c Phi2(1728, derived) eq 0:", Evaluate(Phi2,[QQ!1728, j1q]) eq 0;
E2 := EllipticCurve([QQ| 0, 1]);   // j = 0
print "GATE3d j(E2) eq 0:", jInvariant(E2) eq 0;
S2s := SubgroupScheme(E2, Polynomial([QQ| 1,1])); // kernel x = -1
E2q, phi2 := IsogenyFromKernel(S2s);
j2q := jInvariant(E2q);
print "GATE3e derived j(E2/ker):", j2q;
print "GATE3f Phi2(0, derived) eq 0:", Evaluate(Phi2,[QQ!0, j2q]) eq 0;
// GATE 4: planted mutation controls (must FAIL the gates)
Mut1 := Phi2 + 1;
print "GATE4a mut1 symmetry (expected true):", Mut1 eq Evaluate(Mut1,[Y,X]);
print "GATE4b mut1 DB eq (expected false):", h(Mut1) eq DB;
print "GATE4c mut1 vanishing (expected false):", Evaluate(Mut1,[QQ!1728, j1q]) eq 0;
Mut2 := Phi2 + X^2*Y;
print "GATE4d mut2 symmetry (expected false):", Mut2 eq Evaluate(Mut2,[Y,X]);
print "R20 PHI2PROV MAGMA DONE";

quit;
