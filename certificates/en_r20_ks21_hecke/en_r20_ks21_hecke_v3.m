// en_r20_ks21_hecke v3 -- r23 (2026-08-29). Mathematics identical to v2; the ONLY
// change is the printing: each predicate of the KS 2.1 block is emitted on its own
// line (GPT R22 item 6, claim granularity). The v2 combined line is still emitted so
// that the anchors of CLAIMS_R21/R22 continue to resolve against this log.
// en_r20_ks21_hecke v2 -- r20 (2026-08-28). Kuwata-Shioda sec 2.1 change of variables
// SPECIALISED to the generic point of each S3-orbit representative of the level-2
// Hecke divisor H_2 (Theorem M4): the conic w0^2 = 16 w1 w2 and the quartic Q0.
// v2 fix: sqrt(D) on the quartic carries the constant 4/9 (v1 dropped the leading
// coefficients of the factorisations; its quartic fidelity gate correctly FAILED).
// Fidelity gates tie each parametrised pair to H_2: Phi2(j(alpha), j(beta)) = 0.
// (I) identity; (II) fibre of (u,X,Y) at the generic point = one reduced point;
// NEGCTRL sign flip. S3-equivariance (en_r18_moduli) carries the verdict to the orbits.
// ASCII only. Anchor EN-R20-KS21H.
SetColumns(0);
print "EN-R20-KS21H-V3 START";
QQ := Rationals();
C<m, x1, x2> := RationalFunctionField(QQ, 3);
jf := func< z | 256*(z^2 - z + 1)^3 / (z^2*(z - 1)^2) >;
Phi2 := func< X, Y | X^3 + Y^3 - X^2*Y^2 + 1488*(X^2*Y + X*Y^2) - 162000*(X^2 + Y^2)
        + 40773375*X*Y + 8748000000*(X + Y) - 157464000000000 >;
// ---- case 1: conic. t = 2(3+m)/(1-m^2); s = 1 + m t; s^2 = t^2 - 6t + 1.
tC := 2*(3+m)/(1-m^2);
sC := 1 + m*tC;
print "CONIC cover relation s^2 = t^2-6t+1:", sC^2 eq tC^2 - 6*tC + 1;
w0c := 4*tC; w1c := C!1; w2c := tC^2;
print "CONIC on conic:", -w0c^2 + 16*w1c*w2c eq 0;
e1c := (w1c + w2c - w0c)/w1c; e2c := w2c/w1c;
alC := (e1c + (tC-1)*sC)/2; beC := (e1c - (tC-1)*sC)/2;
print "CONIC root check:", (alC + beC eq e1c) and (alC*beC eq e2c);
print "CONIC FIDELITY Phi2(j(alpha), j(beta)) = 0:", Phi2(jf(alC), jf(beC)) eq 0;
// ---- case 2: quartic. parametrisation from recon2; sqrt(D) = (4/9)*guess (recon4).
w0q := 2401/576432081*m^4 + 5488/576432081*m^3 - 2349746/576432081*m^2 - 112/24009*m + 1;
w1q := -7203/64048009*m^4 - 16464/64048009*m^3 + 2340338/64048009*m^2 - 184368184/576432081*m + 2924207/3625359;
w2q := -76832/576432081*m^4 + 1525664/576432081*m^3 + 307328/64048009*m^2 + 1609216/576432081*m + 2048/3817431;
Q0 := -16*w0q^4 + 48*w0q^3*w1q - 48*w0q^2*w1q^2 + 16*w0q*w1q^3 + 48*w0q^3*w2q
      + 208*w0q^2*w1q*w2q - 48*w0q^2*w2q^2 + w1q^2*w2q^2 + 16*w0q*w2q^3;
print "QUARTIC on quartic:", Q0 eq 0;
e1q := (w1q + w2q - w0q)/w1q; e2q := w2q/w1q;
Dq := e1q^2 - 4*e2q;
sq := (4/9)*(m + 4/7)*(m^2 - 21*m + 6778/7) / ((m - 143/21)^2*(m + 159/7));
print "QUARTIC sqrt(D) exact:", sq^2 eq Dq;
alQ := (e1q + sq)/2; beQ := (e1q - sq)/2;
print "QUARTIC root check:", (alQ + beQ eq e1q) and (alQ*beQ eq e2q);
print "QUARTIC FIDELITY Phi2(j(alpha), j(beta)) = 0:", Phi2(jf(alQ), jf(beQ)) eq 0;
// ---- KS 2.1 checks per case (template = en_r18_ks21_divisors)
cases := [ <"conic w0^2=16w1w2", alC, beC>, <"quartic Q0", alQ, beQ> ];
nall := 0;
for cs in cases do
  l1 := cs[2]; l2 := cs[3];
  f1 := x1*(x1-1)*(x1-l1); f2 := x2*(x2-1)*(x2-l2);
  t2 := f2/f1;
  X := 4*t2*x1^3/x2;
  Y := 4*t2*x1^3*(t2*x1*(x1^2-l1) + x2*(x2^2-l2))/x2^3;
  u2 := t2*x1^2/x2^2;
  A := (l1-1)^2*u2^2 - 2*(l1+1)*(l2+1)*u2 + (l2-1)^2;
  B := 16*l1*l2*u2^2;
  idok := (Y^2 - (X^3 + A*X^2 + B*X)) eq 0;
  An := (l1-1)^2*u2^2 + 2*(l1+1)*(l2+1)*u2 + (l2-1)^2;
  neg := (Y^2 - (X^3 + An*X^2 + B*X)) eq 0;
  P<t, tt, a1, a2> := PolynomialRing(C, 4, "lex");
  g1 := a1*(a1-1)*(a1-l1); g2 := a2*(a2-1)*(a2-l2);
  rel_t := t^2*f1 - f2; rel_tt := tt^2*g1 - g2;
  e_u := tt*a1*x2 - t*x1*a2;
  e_X := tt^2*a1^3*x2 - t^2*x1^3*a2;
  e_Y := tt^2*a1^3*(tt^2*a1*(a1^2-l1) + a2*(a2^2-l2))*x2^3 - t^2*x1^3*(t^2*x1*(x1^2-l1) + x2*(x2^2-l2))*a2^3;
  I := ideal< P | rel_t, rel_tt, e_u, e_X, e_Y >;
  J := Saturation(I, t*tt*a1*a2);
  Jexp := ideal< P | a1 - x1, a2 - x2, tt - t, rel_t >;
  ok := J eq Jexp;
  // r23 (GPT R22 item 6): one predicate per line, so that identity and generic
  // degree-one can be carried by separate claims. The legacy combined line is kept
  // verbatim below so that the claims of earlier rounds still resolve.
  print "EN-R20-KS21H-V3 ", cs[1], " (I) identity: ", idok;
  print "EN-R20-KS21H-V3 ", cs[1], " (I) NEGCTRL identity sign-flip (expect false): ", neg;
  print "EN-R20-KS21H-V3 ", cs[1], " (II) fibre degree 1: ", ok;
  print "EN-R20-KS21H ", cs[1], ": (I) identity: ", idok, " ; NEGCTRL (expect false): ", neg, " ; (II) fibre degree 1: ", ok;
  if idok and (not neg) and ok then nall +:= 1; end if;
end for;
print "EN-R20-KS21H-V3 VERDICT: fidelity + KS 2.1 identity + degree 1 at the generic point of both H2 orbit representatives: ", nall eq 2, " (", nall, " of 2)";
print "R23 KS21H V3 DONE";

quit;
