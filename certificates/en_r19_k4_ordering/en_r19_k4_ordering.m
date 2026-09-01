// en_r19_k4_ordering.m — Magma leg (E-R19-3, GPT R18 items 53-54); same statement as the Sage leg
SetColumns(0);
P<l0,l1,l2> := PolynomialRing(Rationals(),3);
s := l1^2+l2^2-l0^2;
D := (l0+l1+l2)*(l0+l1-l2)*(l0-l1+l2)*(l0-l1-l2);
print "FIDELITY disc:", s^2-4*l1^2*l2^2 eq D;
R<z> := PolynomialRing(P);
S<zz>, q := quo< R | z^2 - D >;
lhsP := S!(2*l1^2 - s) - zz;
lhsM := S!(2*l1^2 - s) + zz;
rhsM := S!(l0^2+l1^2-l2^2) - zz;
rhsP := S!(l0^2+l1^2-l2^2) + zz;
print "P1 plus-root eq minus-z display:", lhsP eq rhsM;
print "N1 minus-root eq minus-z display (expect false):", lhsM eq rhsM;
print "N2 minus-root eq plus-z display:", lhsM eq rhsP;
print "EN-R19-K4ORD MAGMA DONE";
quit;
