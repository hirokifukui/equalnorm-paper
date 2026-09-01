// en_r17_p6_jsym_magma.m -- r17 (2026-08-27), Magma leg of P6 items 69-74 (GPT R16): symmetric functions of (j(al), j(be)), al, be the roots of
// q_lambda(z) = l1^2 z^2 - (l1^2 + l2^2 - l0^2) z + l2^2, as rational functions of the weight; closed forms; the diagonal locus (j1 - j2)^2 = 0. ASCII only.
SetColumns(0);
print "EN-R17-P6JSM START";
K<l0,l1,l2> := RationalFunctionField(Rationals(), 3);
P<z> := PolynomialRing(K);
q := l1^2*z^2 - (l1^2+l2^2-l0^2)*z + l2^2;
L<al> := quo< P | q >;
be := (l1^2+l2^2-l0^2)/l1^2 - al;
jal := 256*(al^2-al+1)^3 / (al^2*(al-1)^2);
jbe := 256*(be^2-be+1)^3 / (be^2*(be-1)^2);
okS, Ssym := IsCoercible(K, jal + jbe); okP, Psym := IsCoercible(K, jal*jbe);
print "EN-R17-P6JSM j1+j2 and j1*j2 lie in Q(l0,l1,l2): ", okS and okP;
expS := 256*(l0^8*l1^4 - 2*l0^6*l1^6 + l0^4*l1^8 - l0^6*l1^4*l2^2 - l0^4*l1^6*l2^2 + l0^8*l2^4 - l0^6*l1^2*l2^4 + 6*l0^4*l1^4*l2^4 - l0^2*l1^6*l2^4 + l1^8*l2^4 - 2*l0^6*l2^6 - l0^4*l1^2*l2^6 - l0^2*l1^4*l2^6 - 2*l1^6*l2^6 + l0^4*l2^8 + l1^4*l2^8) / (l0^4*l1^4*l2^4);
expP := 65536*(l0^4 - l0^2*l1^2 + l1^4 - l0^2*l2^2 - l1^2*l2^2 + l2^4)^3 / (l0^4*l1^4*l2^4);
print "EN-R17-P6JSM j1+j2 equals the closed form (Sage leg): ", Ssym eq expS;
print "EN-R17-P6JSM j1*j2 = 65536 (l0^4+l1^4+l2^4 - l0^2 l1^2 - l0^2 l2^2 - l1^2 l2^2)^3 / (l0 l1 l2)^4: ", Psym eq expP;
D2 := Ssym^2 - 4*Psym;
wall := &*[ l0 + e1*l1 + e2*l2 : e1 in [1,-1], e2 in [1,-1] ];
hid := l0^2*l1^2 + l0^2*l2^2 + l1^2*l2^2;
pairs := (l0-l1)*(l0+l1)*(l1-l2)*(l1+l2)*(l0-l2)*(l0+l2);
expD2 := 65536 * wall * pairs^2 * hid^2 / (l0^4*l1^4*l2^4)^2;
print "EN-R17-P6JSM (j1-j2)^2 = 65536 * (wall product) * prod_{i<j}(l_i^2 - l_j^2)^2 * (l0^2 l1^2 + l0^2 l2^2 + l1^2 l2^2)^2 / (l0 l1 l2)^8: ", D2 eq expD2;
print "EN-R17-P6JSM full S3 x (Z/2)^3 weight symmetry of j1+j2 and j1*j2: ", (Ssym eq Evaluate(Ssym, [l1,l0,l2])) and (Ssym eq Evaluate(Ssym, [l0,l2,l1])) and (Ssym eq Evaluate(Ssym, [-l0,l1,l2])) and (Ssym eq Evaluate(Ssym, [l0,-l1,l2])) and (Ssym eq Evaluate(Ssym, [l0,l1,-l2])) and (Psym eq Evaluate(Psym, [l1,l0,l2])) and (Psym eq Evaluate(Psym, [l0,l2,l1]));
print "EN-R17-P6JSM NEGCTRL: (j1-j2)^2 with the hidden quartic replaced by l0^2 l1^2 + l0^2 l2^2 - l1^2 l2^2 (expect false): ", D2 eq 65536 * wall * pairs^2 * (l0^2*l1^2 + l0^2*l2^2 - l1^2*l2^2)^2 / (l0^4*l1^4*l2^4)^2;
print "EN-R17-P6JSM specialisations: (1,1,1) j1+j2, j1j2 = ", Evaluate(Ssym,[1,1,1]), Evaluate(Psym,[1,1,1]), " ; wall (1,2,3): ", Evaluate(Ssym,[1,2,3]), Evaluate(Psym,[1,2,3]), " = 2*21952/9, (21952/9)^2: ", Evaluate(Ssym,[1,2,3]) eq 2*21952/9 and Evaluate(Psym,[1,2,3]) eq (21952/9)^2, " ; pair (3,1,1): ", Evaluate(Ssym,[3,1,1]) eq 2*2^17/9 and Evaluate(Psym,[3,1,1]) eq (2^17/9)^2;
print "EN-R17-P6JSM DONE";
quit;
