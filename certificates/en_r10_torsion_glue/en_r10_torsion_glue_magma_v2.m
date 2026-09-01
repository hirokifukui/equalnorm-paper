// en_r10_torsion_glue_magma_v2.m -- Magma second leg (r13, 2026-08-27, A9) of en_r10_torsion_glue v4 (Sage, logos). v2 = v1 with SetColumns(0)
// (no line wrapping of anchor lines), a canonical-class span count, and a planted negative control (S on D3 instead of D4).
// Rebuilt from the intersection data of Lemma D2-Sh only (no Sage data): basis O,F,C1..C7,D1..D7,T,S; chi=2; O.O=T.T=S.S=Cj.Cj=Dj.Dj=-2;
// O.F=T.F=S.F=1; chain Cj.C(j+1)=Dj.D(j+1)=1; T.C2=T.D2=1; S.D4=1 (S on Theta_0 at x=i); T.O=S.O=T.S=0. Anchor EN-R10-GLUE-MG (predicate lines).
SetColumns(0);
n := 18;
names := ["O","F","C1","C2","C3","C4","C5","C6","C7","D1","D2","D3","D4","D5","D6","D7","T","S"];
idx := AssociativeArray(); for k in [1..n] do idx[names[k]] := k; end for;
Q := Rationals(); V := VectorSpace(Q, n);
procedure setv(~G, a, b, v) G[idx[a],idx[b]] := v; G[idx[b],idx[a]] := v; end procedure;
function buildG(Scomp)
  G := ZeroMatrix(Integers(), n, n);
  for k in [1..n] do G[k,k] := -2; end for; G[idx["F"],idx["F"]] := 0;
  setv(~G,"O","F",1); setv(~G,"T","F",1); setv(~G,"S","F",1);
  for pre in ["C","D"] do for j in [1..6] do setv(~G, pre cat IntegerToString(j), pre cat IntegerToString(j+1), 1); end for; end for;
  setv(~G,"T","C2",1); setv(~G,"T","D2",1); setv(~G,"S",Scomp,1);
  return G;
end function;
G := buildG("D4"); GQ := ChangeRing(G, Q);
dL := Determinant(G);
print "EN-R10-GLUE-MG L det =", dL, " == -64:", dL eq -64;
function glue(m) v := V!0; v[idx["O"]] := 1; v[idx["F"]] := 2;
  for j in [1..7] do c := Q!(Min(m,j)*(8-Max(m,j)))/8; v[idx["C" cat IntegerToString(j)]] -:= c; v[idx["D" cat IntegerToString(j)]] -:= c; end for; return v; end function;
function e(nm) v := V!0; v[idx[nm]] := 1; return v; end function;
function ipG(GG,u,w) return (Matrix(u)*GG*Transpose(Matrix(w)))[1,1]; end function;
function ip(u,w) return ipG(GQ,u,w); end function;
P2 := glue(4);
coefC := [P2[idx["C" cat IntegerToString(j)]] : j in [1..7]];
print "EN-R10-GLUE-MG P2 coefficients on C1..C7:", Sprint(coefC), " == -1/2*(1,2,3,4,3,2,1):", coefC eq [-Q!k/2 : k in [1,2,3,4,3,2,1]];
print "EN-R10-GLUE-MG P2 P2.P2 == -2 :", ip(P2,P2) eq -2;
print "EN-R10-GLUE-MG P2 P2.F == 1 :", ip(P2,e("F")) eq 1;
print "EN-R10-GLUE-MG P2 P2.O == 0 :", ip(P2,e("O")) eq 0;
print "EN-R10-GLUE-MG P2 P2.C4 == 1 and P2.D4 == 1 :", ip(P2,e("C4")) eq 1 and ip(P2,e("D4")) eq 1;
print "EN-R10-GLUE-MG P2 P2.Cj == 0 and P2.Dj == 0 for j != 4 :", &and[ip(P2,e(p cat IntegerToString(j))) eq 0 : p in ["C","D"], j in [1,2,3,5,6,7]];
print "EN-R10-GLUE-MG P2 P2.T == 0 and P2.S == 0 (divisor intersection numbers) :", ip(P2,e("T")) eq 0 and ip(P2,e("S")) eq 0;
print "EN-R10-GLUE-MG P2 P2 not in L (a denominator 2) :", &or[Denominator(c) eq 2 : c in Eltseq(P2)];
print "EN-R10-GLUE-MG P2 2*P2 in L :", &and[Denominator(2*c) eq 1 : c in Eltseq(P2)];
B := IdentityMatrix(Q, n); B[idx["C1"]] := P2;
C1inN := -2*P2 + 2*e("O") + 4*e("F") - (2*e("C2")+3*e("C3")+4*e("C4")+3*e("C5")+2*e("C6")+e("C7")) - (e("D1")+2*e("D2")+3*e("D3")+4*e("D4")+3*e("D5")+2*e("D6")+e("D7"));
print "EN-R10-GLUE-MG C1 = -2 P2 + 2 O + 4 F - (2C2+3C3+4C4+3C5+2C6+C7) - (D1+2D2+3D3+4D4+3D5+2D6+D7):", C1inN eq e("C1");
GNQ := B*GQ*Transpose(B);
print "EN-R10-GLUE-MG N integral Gram:", &and[Denominator(x) eq 1 : x in Eltseq(GNQ)];
GN := ChangeRing(GNQ, Integers());
print "EN-R10-GLUE-MG N even:", &and[IsEven(GN[i,i]) : i in [1..n]];
dN := Determinant(GN);
print "EN-R10-GLUE-MG det N =", dN, " == -16:", dN eq -16, " index [N:L] =", Isqrt(Integers()!(dL/dN));
D, P, Qs := SmithForm(GN);   // D = P*GN*Qs
inv := [Abs(D[i,i]) : i in [1..n] | Abs(D[i,i]) ne 1];
print "EN-R10-GLUE-MG Smith invariants of N (entries != 1):", Sprint(inv), " == [2,2,2,2]:", inv eq [2,2,2,2];
// discriminant group A_N = Z^n / GN Z^n (columns); x <-> dual vector GN^-1 x in N-coordinates. canonical form: P*x mod D.
Pinv := P^-1; GNinv := GNQ^-1;
twos := [i : i in [1..n] | Abs(D[i,i]) eq 2];
function canon(x) y := P*x; return [y[i,1] mod D[i,i] : i in [1..n] | Abs(D[i,i]) ne 1]; end function;
reps := [];
for bits in CartesianPower([0,1], #twos) do
  y := ZeroMatrix(Integers(), n, 1); for t in [1..#twos] do y[twos[t],1] := bits[t]; end for;
  Append(~reps, Pinv*y);
end for;
function qv(x) xq := ChangeRing(x, Q); return (Transpose(xq)*GNinv*xq)[1,1]; end function;
function bv(x,x2) return (Transpose(ChangeRing(x,Q))*GNinv*ChangeRing(x2,Q))[1,1]; end function;
function mod2(r) return r - 2*Floor(r/2); end function;
function mod1(r) return r - Floor(r); end function;
qvals := Sort(SetToSequence({mod2(qv(x)) : x in reps}));
print "EN-R10-GLUE-MG #classes of A_N =", #reps, " distinct canonical classes =", #{canon(x) : x in reps}, " == 16:", #reps eq 16 and #{canon(x) : x in reps} eq 16;
print "EN-R10-GLUE-MG q-values on A_N (Q/2Z):", Sprint(qvals), " all integral => delta = 0:", &and[Denominator(v) eq 1 : v in qvals];
iso := [x : x in reps | mod2(qv(x)) eq 0];
print "EN-R10-GLUE-MG #isotropic =", #iso, " == 10:", #iso eq 10;
function spansize(S) T := {ZeroMatrix(Integers(),n,1)}; for s in S do T := {t + c*s : t in T, c in [0,1]}; end for; return #{canon(t) : t in T}; end function;
nz := [x : x in iso | canon(x) ne canon(ZeroMatrix(Integers(),n,1))];
found := false; hb := [];
for a in [1..#nz] do for b in [a+1..#nz] do if mod1(bv(nz[a],nz[b])) ne 1/2 then continue; end if;
 for c in [b+1..#nz] do if mod1(bv(nz[a],nz[c])) ne 0 or mod1(bv(nz[b],nz[c])) ne 0 then continue; end if;
  for d in [c+1..#nz] do
   if mod1(bv(nz[c],nz[d])) eq 1/2 and mod1(bv(nz[a],nz[d])) eq 0 and mod1(bv(nz[b],nz[d])) eq 0 then
     if spansize([nz[a],nz[b],nz[c],nz[d]]) eq 16 then found := true; hb := [nz[a],nz[b],nz[c],nz[d]]; break a; end if;
   end if;
  end for; end for; end for; end for;
print "EN-R10-GLUE-MG hyperbolic basis of A_N found (q=0 on e1,f1,e2,f2; b(e1,f1)=b(e2,f2)=1/2; others 0; span 16):", found;
if found then
  pm := Matrix(Q, 4, 4, [mod1(bv(hb[i],hb[j])) : j in [1..4], i in [1..4]]);
  print "EN-R10-GLUE-MG pairing matrix == [[0,1/2,0,0],[1/2,0,0,0],[0,0,0,1/2],[0,0,1/2,0]]:", pm eq Matrix(Q,4,4,[0,1/2,0,0, 1/2,0,0,0, 0,0,0,1/2, 0,0,1/2,0]);
  print "EN-R10-GLUE-MG q(e1,f1,e2,f2) =", Sprint([mod2(qv(h)) : h in hb]), " == [0,0,0,0]:", &and[mod2(qv(h)) eq 0 : h in hb];
  print "EN-R10-GLUE-MG hyperbolic basis (dual vectors in N-coordinates):", Sprint([Eltseq(Transpose(GNinv*ChangeRing(h,Q))) : h in hb]);
end if;
print "EN-R10-GLUE-MG q_N isometric to u(2)+u(2) (delta = 0, hyperbolic basis exhibited):", found and &and[Denominator(v) eq 1 : v in qvals];
// negative controls
Pbad := glue(2);
print "EN-R10-GLUE-MG NEGCTRL m=2 glue: P.P =", ip(Pbad,Pbad), " != -2 (not the class of a torsion section):", ip(Pbad,Pbad) ne -2;
DL, PL, QL := SmithForm(G); invL := Sort([Abs(DL[i,i]) : i in [1..n] | Abs(DL[i,i]) ne 1]);
print "EN-R10-GLUE-MG NEGCTRL A_L invariants:", Sprint(invL), " != [2,2,2,2]:", invL ne [2,2,2,2];
Gbad := ChangeRing(buildG("D3"), Q);
print "EN-R10-GLUE-MG NEGCTRL planted S on D3 instead of D4: P2.S =", ipG(Gbad,P2,e("S")), " not an integer (P2 would not be a class of the lattice generated with this S):", Denominator(ipG(Gbad,P2,e("S"))) ne 1;
print "EN-R10-GLUE-MG DONE";
quit;
quit;
