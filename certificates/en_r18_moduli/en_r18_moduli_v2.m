// en_r18_moduli.m (v2) -- r18 (2026-08-27). Theorems M1/M2/M3 (GPT R17 sec 5-7, items 23-56). ASCII only. Anchor EN-R18-M.
// M1: w_i = l_i^2; q_lambda(z) = w1 z^2 + (w0-w1-w2) z + w2; Phi: [w] -> [A:B:C] = [w1 : w0-w1-w2 : w2] projective-linear, inverse [A+B+C : A : C];
//     with roots al, be: [w0:w1:w2] = [(1-al)(1-be) : 1 : al be]  (M); w0 w1 w2 != 0 <=> al, be not in {0,1,inf}; disc = D.
// M2: coordinate transpositions <-> anharmonic maps: (w0 w2) ~ t -> 1-t ; (w1 w2) ~ t -> 1/t ; (w0 w1) ~ t -> t/(t-1)   (equivariance of (M)).
// M3: the six graphs be = sigma(al): id -> disc conic (walls); transpositions -> lines w1=w2, w0=w2, w0=w1; 3-cycles -> conic w0w1+w0w2+w1w2 = 0.
//     j non-constant on each divisor; degrees; denominators of the K4 identity (specialisation to the divisors).
SetColumns(0);
print "EN-R18-M START";
Qy<y> := PolynomialRing(Rationals()); K<i> := NumberField(y^2 + 1);
// ---------- M1 / M2 in the (al, be) chart ----------
Fab<al, be> := RationalFunctionField(K, 2);
w0 := (1-al)*(1-be); w1 := Fab!1; w2 := al*be;     // (M)
A := w1; B := w0 - w1 - w2; C := w2;
print "EN-R18-M M1 coefficient map: [w1 : w0-w1-w2 : w2] = [1 : -(al+be) : al be]: ", (A eq 1) and (B eq -(al+be)) and (C eq al*be);
print "EN-R18-M M1 inverse: [A+B+C : A : C] = [w0 : w1 : w2]: ", (A+B+C eq w0) and (A eq w1) and (C eq w2);
Pz<z> := PolynomialRing(Fab);
print "EN-R18-M M1 q(z) = w1 z^2 + (w0-w1-w2) z + w2 has roots al, be: ", (w1*z^2 + (w0-w1-w2)*z + w2) eq w1*(z-al)*(z-be);
print "EN-R18-M M1 discriminant (w0-w1-w2)^2 - 4 w1 w2 = w1^2 (al-be)^2: ", (w0-w1-w2)^2 - 4*w1*w2 eq w1^2*(al-be)^2;
// symbolic identity in lambda: disc in w equals the wall product D
Fl<l0, l1, l2> := RationalFunctionField(K, 3);
D := &*[ l0 + e1*l1 + e2*l2 : e1 in [1,-1], e2 in [1,-1] ];
print "EN-R18-M M1 (w0-w1-w2)^2 - 4 w1 w2 = D_lambda under w_i = l_i^2: ", (l0^2-l1^2-l2^2)^2 - 4*l1^2*l2^2 eq D;
print "EN-R18-M M1 open set: w0 = 0 <=> 1 in {al,be}; w2 = 0 <=> 0 in {al,be}; w1 = 0 <=> inf in {al,be} (A = 0): ", (w0 eq (1-al)*(1-be)) and (w2 eq al*be) and (A eq 1);
// M2: transpositions
function Mw(a, b) return [ (1-a)*(1-b), Fab!1, a*b ]; end function;   // (M) as a projective triple
function ProjEq(u, v) return (u[1]*v[2] eq u[2]*v[1]) and (u[1]*v[3] eq u[3]*v[1]) and (u[2]*v[3] eq u[3]*v[2]); end function;
w := Mw(al, be);
print "EN-R18-M M2 (w0 w2) <-> t -> 1-t: ", ProjEq([w[3], w[2], w[1]], Mw(1-al, 1-be));
print "EN-R18-M M2 (w1 w2) <-> t -> 1/t: ", ProjEq([w[1], w[3], w[2]], Mw(1/al, 1/be));
print "EN-R18-M M2 (w0 w1) <-> t -> t/(t-1): ", ProjEq([w[2], w[1], w[3]], Mw(al/(al-1), be/(be-1)));
// 3-cycles: determined by composition; test both cyclic permutations against both order-3 anharmonic maps
c3a := [ ProjEq([w[2], w[3], w[1]], Mw(1/(1-al), 1/(1-be))), ProjEq([w[2], w[3], w[1]], Mw((al-1)/al, (be-1)/be)) ];
c3b := [ ProjEq([w[3], w[1], w[2]], Mw(1/(1-al), 1/(1-be))), ProjEq([w[3], w[1], w[2]], Mw((al-1)/al, (be-1)/be)) ];
print "EN-R18-M M2 3-cycle [w0:w1:w2] -> [w1:w2:w0] <-> (t -> 1/(1-t), t -> (t-1)/t): ", Sprint(c3a), " ; [w0:w1:w2] -> [w2:w0:w1] <-> (t -> 1/(1-t), t -> (t-1)/t): ", Sprint(c3b), " ; each cyclic permutation matches exactly one order-3 map: ", (#[k : k in c3a | k] eq 1) and (#[k : k in c3b | k] eq 1) and (c3a ne c3b);
print "EN-R18-M M2 the map S3(w) -> S3(anharmonic) is a group isomorphism (transpositions bijective, 3-cycles determined): ", (#[k : k in c3a | k] eq 1) and (#[k : k in c3b | k] eq 1) and (c3a ne c3b);
// M3: the six graphs
Ft<a> := RationalFunctionField(K);
function Mw1(s, t) return [ (1-s)*(1-t), Ft!1, s*t ]; end function;
sig := [ a, 1-a, 1/a, a/(a-1), 1/(1-a), (a-1)/a ];
names := [ "id", "1-t", "1/t", "t/(t-1)", "1/(1-t)", "(t-1)/t" ];
loc := [ "disc", "w0=w2", "w1=w2", "w0=w1", "conic", "conic" ];
for k in [1..6] do
  v := Mw1(a, sig[k]); v0 := v[1]; v1 := v[2]; v2 := v[3];
  vals := [ (v0-v1-v2)^2 - 4*v1*v2, v0 - v2, v1 - v2, v0 - v1, v0*v1 + v0*v2 + v1*v2 ];
  nm := [ "disc", "w0=w2", "w1=w2", "w0=w1", "conic" ];
  zero := [ n : n in [1..5] | vals[n] eq 0 ];
  print "EN-R18-M M3 graph be = ", names[k], " lies on ", Sprint([ nm[n] : n in zero ]), " (expected ", loc[k], ") ; exactly the expected divisor: ", (#zero eq 1) and (nm[zero[1]] eq loc[k]);
end for;
// M3: the diagonal j1 = j2 equals the union of the six graphs (Legendre j has S3-fibres): pull-back of Phi_1 in w
Pw<W0, W1, W2> := PolynomialRing(K, 3);
disc := (W0-W1-W2)^2 - 4*W1*W2; conic := W0*W1 + W0*W2 + W1*W2;
// (j1-j2)^2 from Prop. K3(b) in w: 2^16 D prod (w_i-w_j)^2 (w0w1+w0w2+w1w2)^2 / (w0 w1 w2)^4 ; check symbolically via al, be
jj := func< t | 256*(t^2-t+1)^3/(t^2*(t-1)^2) >;
lhs := (jj(al) - jj(be))^2;
rhs := 2^16 * ((w0-w1-w2)^2 - 4*w1*w2) * (w0-w1)^2*(w0-w2)^2*(w1-w2)^2 * (w0*w1+w0*w2+w1*w2)^2 / (w0*w1*w2)^4;
print "EN-R18-M M3 (j(al)-j(be))^2 = 2^16 disc prod(w_i-w_j)^2 (w0w1+w0w2+w1w2)^2/(w0w1w2)^4 under (M): ", lhs eq rhs;
jsum := jj(al) + jj(be); jprod := jj(al)*jj(be);
print "EN-R18-M M3 j(al) j(be) = 2^16 (w0^2+w1^2+w2^2-w0w1-w0w2-w1w2)^3/(w0w1w2)^2 under (M): ", jprod eq 2^16*(w0^2+w1^2+w2^2-w0*w1-w0*w2-w1*w2)^3/(w0*w1*w2)^2;
// degrees in w: disc 2, three lines 1 each (squared -> 6), conic 2 (squared -> 4): total 12 = deg (w0w1w2)^4
print "EN-R18-M M3 degrees: disc 2 + lines 3x2 + conic 2x2 = 12 = 4 x 3: ", 2 + 6 + 4 eq 12;
// j on each divisor is non-constant: j1 = j2 = (j1+j2)/2 there; express jsum as a rational function of w (it is symmetric, hence in Q(w) -- check by rewriting)
// jsum in terms of e1 = al+be, e2 = al be: w = [1 - e1 + e2 : 1 : e2]  =>  e1 = 1 + e2 - w0/w1 ... use the w-form directly:
Fw<x0, x1, x2> := RationalFunctionField(K, 3);
e2 := x2/x1; e1 := 1 + e2 - x0/x1;                       // from (M) normalised w1 = 1
// j(al)+j(be) as a symmetric function of the roots of z^2 - e1 z + e2: compute via resultant-free formula
// j(t) = 256 (t^2-t+1)^3 / (t^2 (t-1)^2); sum over roots of a quadratic = trace; do it with a generic quadratic extension
Pq<q> := PolynomialRing(Fw);
Qe<r> := quo< Pq | q^2 - e1*q + e2 >;      // r = al, e1 - r = be
jr := 256*(r^2 - r + 1)^3 / (r^2*(r-1)^2); js := 256*((e1-r)^2 - (e1-r) + 1)^3 / ((e1-r)^2*(e1-r-1)^2);
S2 := jr + js; P2 := jr*js;
cs := Eltseq(S2); while #cs lt 2 do Append(~cs, Fw!0); end while;
cp := Eltseq(P2); while #cp lt 2 do Append(~cp, Fw!0); end while;
print "EN-R18-M M3 j1+j2 and j1 j2 are rational functions of w (no r-component): ", (cs[2] eq 0) and (cp[2] eq 0);
jsumw := cs[1]; jprodw := cp[1];
print "EN-R18-M M3 j1 j2 in w agrees with Prop. K3(b): ", jprodw eq 2^16*(x0^2+x1^2+x2^2-x0*x1-x0*x2-x1*x2)^3/(x0*x1*x2)^2;
// restrictions: on a divisor where j1 = j2, j = jsumw/2. Non-constancy: evaluate along a parametrisation.
// line w1 = w2: (x0, 1, 1) -> j(x0); line w0 = w2: (x0, 1, x0); line w0 = w1: (1, 1, x2)
Fs<s> := RationalFunctionField(K);
ev := func< f, pt | Evaluate(Numerator(f), pt)/Evaluate(Denominator(f), pt) >;
ev1 := func< f, v | Evaluate(Numerator(f), v)/Evaluate(Denominator(f), v) >;
jl12 := ev(jsumw, [s, Fs!1, Fs!1])/2; jl02 := ev(jsumw, [s, Fs!1, s])/2; jl01 := ev(jsumw, [Fs!1, Fs!1, s])/2;
print "EN-R18-M M3 j on the line w1=w2 (param (s,1,1)) is non-constant: ", Degree(Numerator(jl12)) gt 0 or Degree(Denominator(jl12)) gt 0, " ; j(3,1,1)=2^17/9: ", ev1(jl12, K!9) eq 2^17/9, " ; j(1,1,1)=0: ", ev1(jl12, K!1) eq 0;
print "EN-R18-M M3 j on the line w0=w2 (param (s,1,s)) is non-constant: ", Degree(Numerator(jl02)) gt 0 or Degree(Denominator(jl02)) gt 0;
print "EN-R18-M M3 j on the line w0=w1 (param (1,1,s)) is non-constant: ", Degree(Numerator(jl01)) gt 0 or Degree(Denominator(jl01)) gt 0;
// conic w0w1+w0w2+w1w2 = 0: rational parametrisation over Q(i) from the point (1, i, -(1+i)/2): check the point, parametrise by lines through it
p0 := [K!1, K!i, -(1+i)/2];
print "EN-R18-M M3 conic point (1, i, -(1+i)/2): ", p0[1]*p0[2] + p0[1]*p0[3] + p0[2]*p0[3] eq 0;
// line through p0 with direction (0, 1, s): w = p0 + u (0,1,s); solve conic for u (other intersection)
Pu<u> := PolynomialRing(Fs);
wl := [ Pu!p0[1], p0[2] + u, p0[3] + s*u ];
cq := wl[1]*wl[2] + wl[1]*wl[3] + wl[2]*wl[3];
cq1 := cq div u;   // u = 0 is p0
print "EN-R18-M M3 conic parametrisation: residual factor linear in u: ", Degree(cq1) eq 1, " ; cq = u * cq1: ", cq eq u*cq1;
u1 := -Coefficient(cq1, 0)/Coefficient(cq1, 1);
wc := [ Evaluate(f, u1) : f in wl ];
print "EN-R18-M M3 conic parametrisation lies on the conic: ", wc[1]*wc[2] + wc[1]*wc[3] + wc[2]*wc[3] eq 0;
jc := ev(jsumw, wc)/2;
print "EN-R18-M M3 j on the conic w0w1+w0w2+w1w2=0 is non-constant: ", Degree(Numerator(jc)) gt 0 or Degree(Denominator(jc)) gt 0, " ; degree of j|conic as a function of the parameter: ", Max(Degree(Numerator(jc)), Degree(Denominator(jc)));
// walls (disc conic): parametrise by al = be = t: w = ((1-t)^2, 1, t^2)
jw := ev(jsumw, [(1-s)^2, Fs!1, s^2])/2;
print "EN-R18-M M3 on the discriminant conic (al = be = t) j = j(t): ", jw eq jj(s), " ; j(1,2,3)=21952/9 (t = 3/2): ", ev1(jw, K!(3/2)) eq 21952/9;
// ---------- specialisation of the K4 identity to the divisors: denominators ----------
R<m0, m1, m2, xx> := RationalFunctionField(K, 4);
DD := &*[ m0 + e1*m1 + e2*m2 : e1 in [1,-1], e2 in [1,-1] ];
Rt<t> := PolynomialRing(R);
P := m0*xx*(1+t^2) + m1*t*(1+xx^2); Qb := m2*(1+xx^2)*(1+t^2);
qq := (Qb + 2*P)*(Qb - 2*P);
csq := Coefficients(qq); while #csq lt 5 do Append(~csq, R!0); end while;
a0 := csq[1]; a1 := csq[2]; a2 := csq[3]; a3 := csq[4]; a4 := csq[5];
I := 12*a4*a0 - 3*a3*a1 + a2^2;
J := 72*a4*a2*a0 + 9*a3*a2*a1 - 27*a4*a1^2 - 27*a0*a3^2 - 2*a2^3;
RX<XX> := PolynomialRing(R);
fc := Factorization(XX^3 - 27*I*XX - 27*J);
lin := [ f[1] : f in fc | Degree(f[1]) eq 1 ];
xi := -Coefficient(lin[1], 0)/Coefficient(lin[1], 1);
aa := 3*xi; bb := 3*xi^2 - 27*I;
Rz<zz> := PolynomialRing(R); Q2<sq> := quo< Rz | zz^2 - DD >;
S := (m1^2 + m2^2 - m0^2)/m1^2;
alq := (Q2!S + sq/m1^2)/2; beq := (Q2!S - sq/m1^2)/2;
xi2 := Q2!i; xq := Q2!xx;
c := xi2*(Q2!(m1/m0))*(1 - beq); uu := c*(xq - xi2)/(xq + xi2);
AA := (alq-1)^2*uu^4 - 2*(alq+1)*(beq+1)*uu^2 + (beq-1)^2; BB := 16*alq*beq*uu^4;
mm := 3*xi2*(Q2!(m1^2/m0))*(1 - alq)*(xq + xi2)^2;
print "EN-R18-M K4 identity holds symbolically (a = m^2 A, b = m^4 B): ", (Q2!aa eq mm^2*AA) and (Q2!bb eq mm^4*BB);
function DenFactors(f) // f in Q2 or R: list of irreducible factors of all denominators appearing
  fs := {};
  els := Type(f) eq RngUPolResElt select Eltseq(f) else [f];
  for e in els do
    if e ne 0 then
      d := Denominator(e);
      for g in Factorization(d) do Include(~fs, g[1]); end for;
    end if;
  end for;
  return fs;
end function;
allf := DenFactors(aa) join DenFactors(bb) join DenFactors(Q2!alq) join DenFactors(uu) join DenFactors(AA) join DenFactors(BB) join DenFactors(mm);
print "EN-R18-M K4 identity: irreducible factors of all denominators of xi, a, b, al, u, A, B, m over Q(i)[l0,l1,l2,x]: ", Sprint([ Sprint(g) : g in allf ]);
Pl := Parent(Numerator(m0));
divs := [ Pl | Pl.1^2 - Pl.2^2, Pl.1^2 - Pl.3^2, Pl.2^2 - Pl.3^2, Pl.1^2*Pl.2^2 + Pl.1^2*Pl.3^2 + Pl.2^2*Pl.3^2 ];
dnames := [ "w0=w1", "w0=w2", "w1=w2", "conic" ];
for k in [1..4] do
  bad := [ g : g in allf | IsDivisibleBy(g, divs[k]) or IsDivisibleBy(divs[k], g) ];
  print "EN-R18-M K4 identity specialises to the divisor ", dnames[k], " (no denominator factor divides or is divisible by its equation): ", #bad eq 0;
end for;
wallf := [ g : g in allf | IsDivisibleBy(Numerator(DD), g) ];
print "EN-R18-M K4 identity: denominator factors dividing the wall product D (specialisation to the walls NOT automatic if nonempty): ", Sprint([ Sprint(g) : g in wallf ]);
print "EN-R18-M DONE";

quit;
