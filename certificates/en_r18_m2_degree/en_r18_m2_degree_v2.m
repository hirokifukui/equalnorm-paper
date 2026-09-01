// en_r18_m2_degree_v2.m -- r18 (2026-08-27). Theorem M2 degree count (GPT R17 items 42-44): the map U -> Sym^2 A^1_j, [w] -> (j1+j2, j1 j2),
// has degree 36 (fibre over a generic (s1,s2) = 36 points of U = {w0 w1 w2 != 0}, chart w1 = 1) and the diagonal S3 acts freely on a generic fibre
// (fixed loci of the transpositions miss the fibre), so U/S3 -> Sym^2 A^1 has degree 6. v2: QuotientDimension (v1 used Degree on a non-homogeneous ideal).
// ASCII only. Anchor EN-R18-M2D.
SetColumns(0);
print "EN-R18-M2D START";
Fs<s1, s2> := RationalFunctionField(Rationals(), 2);
P<x0, x2> := PolynomialRing(Fs, 2);
e2 := x2; e1 := 1 + x2 - x0;
FP := FieldOfFractions(P);
Pq<q> := PolynomialRing(FP);
Qe<r> := quo< Pq | q^2 - FP!e1*q + FP!e2 >;
jr := 256*(r^2 - r + 1)^3 / (r^2*(r-1)^2); s_ := FP!e1 - r; js := 256*(s_^2 - s_ + 1)^3 / (s_^2*(s_-1)^2);
S2 := Eltseq(jr + js); while #S2 lt 2 do Append(~S2, FP!0); end while;
P2 := Eltseq(jr*js); while #P2 lt 2 do Append(~P2, FP!0); end while;
print "EN-R18-M2D j1+j2, j1 j2 rational in (x0, x2): ", (S2[2] eq 0) and (P2[2] eq 0);
jsum := S2[1]; jprod := P2[1];
g1 := Numerator(jsum) - s1*Denominator(jsum); g2 := Numerator(jprod) - s2*Denominator(jprod);
I := ideal< P | g1, g2 >;
J := Saturation(I, x0*x2*Denominator(jsum)*Denominator(jprod));
dimJ := Dimension(J); lenJ := QuotientDimension(J);
print "EN-R18-M2D fibre over generic (s1,s2) in U: dimension ", dimJ, " ; length (number of points with multiplicity) ", lenJ;
// reducedness: the fibre is reduced iff the radical equals J
rad := Radical(J);
print "EN-R18-M2D generic fibre is reduced (radical = J): ", rad eq J, " ; length of the radical ", QuotientDimension(rad);
// the transposition fixed loci in the chart w1 = 1: (w0 w2): x0 = x2 ; (w1 w2): x2 = 1 (w1 = w2) ; (w0 w1): x0 = 1
for fx in [ x0 - x2, x2 - 1, x0 - 1 ] do
  Jf := J + ideal< P | fx >;
  print "EN-R18-M2D generic fibre meets the fixed locus ", Sprint(fx), " of a transposition (expect false): ", Dimension(Jf) ge 0;
end for;
print "EN-R18-M2D VERDICT: U -> Sym^2 A^1_j has degree 36 (reduced generic fibre of length 36), the diagonal S3 acts freely on it, hence U/S3 -> Sym^2 A^1_j has degree 6: ", (dimJ eq 0) and (lenJ eq 36) and (rad eq J) and &and[ Dimension(J + ideal< P | fx >) lt 0 : fx in [ x0 - x2, x2 - 1, x0 - 1 ] ];
print "EN-R18-M2D DONE";

quit;
