SetColumns(0);
// en_r14_lattice_forms_magma_v1.m -- r14 (2026-08-27), Magma V2.29-7 on A9, second leg (independent of the Sage leg).
// Invariants of NS_cand = U + E8(-1) + D4(-1)^2 and T_cand = U(2) + U(2): rank, parity, signature (symmetric elimination over Q),
// det, Smith invariants, l, delta, q-values of the discriminant form (classes via Smith form: dual lattice = Z^n * Q * D^-1 * P),
// isotropic count, hyperbolic basis; Nikulin/Dolgachev Thm 1.5.2 conditions; -u(2)+u(2) = u(2)+u(2); negative controls NC1/NC2/NC3.
// Anchor prefix EN-R14-LFM.  ASCII only.

Z := IntegerRing(); Q := RationalField();
function Umat(m) return Matrix(Z, 2, 2, [0, m, m, 0]); end function;
function Amat(n) M := 2*IdentityMatrix(Z, n); for i in [1..n-1] do M[i,i+1] := -1; M[i+1,i] := -1; end for; return M; end function;
function D4mat() M := 2*IdentityMatrix(Z, 4); for p in [[1,2],[2,3],[2,4]] do M[p[1],p[2]] := -1; M[p[2],p[1]] := -1; end for; return M; end function;
function E8mat() M := 2*IdentityMatrix(Z, 8); for p in [[1,3],[3,4],[4,5],[5,6],[6,7],[7,8],[2,4]] do M[p[1],p[2]] := -1; M[p[2],p[1]] := -1; end for; return M; end function;
function dsum(L) M := L[1]; for i in [2..#L] do M := DiagonalJoin(M, L[i]); end for; return M; end function;

function Sylvester(G)
  M := ChangeRing(G, Q); n := Nrows(M); pos := 0; neg := 0; zer := 0; k := 1;
  while k le n do
    piv := 0;
    for i in [k..n] do if M[i,i] ne 0 then piv := i; break; end if; end for;
    if piv eq 0 then
      found := false;
      for i in [k..n] do for j in [i+1..n] do
        if M[i,j] ne 0 then
          AddRow(~M, 1, j, i); AddColumn(~M, 1, j, i); piv := i; found := true; break;
        end if;
      end for; if found then break; end if; end for;
      if not found then zer := zer + n - k + 1; break; end if;
    end if;
    SwapRows(~M, k, piv); SwapColumns(~M, k, piv);
    d := M[k,k];
    for i in [k+1..n] do c := M[i,k]/d; AddRow(~M, -c, k, i); AddColumn(~M, -c, k, i); end for;
    if d gt 0 then pos := pos + 1; else neg := neg + 1; end if;
    k := k + 1;
  end while;
  return [pos, neg, zer];
end function;

function DiscClasses(G)
  n := Nrows(G); D, P, Qm := SmithForm(G); assert P*G*Qm eq D;
  inv := [D[i,i] : i in [1..n]];
  gens := [<ChangeRing(P[i], Q)/inv[i], inv[i]> : i in [1..n] | inv[i] ne 1];
  reps := [];
  if #gens eq 0 then return [ChangeRing(Zero(RSpace(Z, n)), Q)], inv; end if;
  for cs in CartesianProduct([[0..g[2]-1] : g in gens]) do
    v := &+[cs[t]*gens[t][1] : t in [1..#gens]];
    Append(~reps, v);
  end for;
  return reps, inv;
end function;

function qval(v, G) x := (v*ChangeRing(G, Q)*Transpose(Matrix(v)))[1]; return x - 2*Floor(x/2); end function;
function bval(v, w, G) x := (v*ChangeRing(G, Q)*Transpose(Matrix(w)))[1]; return x - Floor(x); end function;
function Frac(v) return [x - Floor(x) : x in Eltseq(v)]; end function;

function HypBasis(reps, G)
  iso := [v : v in reps | qval(v, G) eq 0 and exists{x : x in Eltseq(v) | Denominator(x) gt 1}];
  half := Q!1/2;
  for e1 in iso do for f1 in iso do
    if bval(e1, f1, G) ne half then continue; end if;
    for e2 in iso do
      if bval(e2, e1, G) ne 0 or bval(e2, f1, G) ne 0 then continue; end if;
      for f2 in iso do
        if bval(f2, e1, G) ne 0 or bval(f2, f1, G) ne 0 or bval(f2, e2, G) ne half then continue; end if;
        span := {Frac(a*e1 + b*f1 + c*e2 + d*f2) : a, b, c, d in [0,1]};
        if #span eq #reps then return true, [e1, f1, e2, f2]; end if;
      end for;
    end for;
  end for; end for;
  return false, [];
end function;

function NikulinConds(tp, tm, l, delta)
  c := [ (tp + tm ge l),
         ((tp + tm + l) mod 2 eq 0),
         (delta ne 0) or ((tp - tm) mod 4 eq 0),
         (l ne 0) or (delta eq 0 and (tp - tm) mod 8 eq 0),
         (l ne 1) or ((tp - tm) mod 8 eq 1),
         (not (l eq 2 and (tp - tm) mod 8 eq 4)) or (delta eq 0),
         (not (delta eq 0 and l eq tp + tm)) or ((tp - tm) mod 8 eq 0) ];
  return c;
end function;

procedure Report(tag, G, exp)
  n := Nrows(G); even := &and[G[i,i] mod 2 eq 0 : i in [1..n]];
  sig := Sylvester(G); det := Determinant(G);
  reps, inv := DiscClasses(G);
  nontriv := [d : d in inv | d ne 1]; l := #nontriv; twoel := &and[d eq 2 : d in nontriv] or l eq 0;
  qs := Sort(SetToSequence({qval(v, G) : v in reps}));
  delta := (&and[q in {0, 1} : q in qs]) select 0 else 1;
  niso := #[v : v in reps | qval(v, G) eq 0];
  printf "%o rank = %o  == %o: %o\n", tag, n, exp[1], n eq exp[1];
  printf "%o even = %o  == true: %o\n", tag, even, even;
  printf "%o signature (pos,neg,zero) = %o  == %o: %o\n", tag, sig, exp[2], sig eq exp[2];
  printf "%o det = %o  == %o: %o\n", tag, det, exp[3], det eq exp[3];
  printf "%o Smith nontrivial invariants = %o  == %o: %o\n", tag, nontriv, exp[4], nontriv eq exp[4];
  printf "%o l = %o, 2-elementary = %o  == (%o, true): %o\n", tag, l, twoel, exp[5], l eq exp[5] and twoel;
  printf "%o #classes = %o, q-values (Q/2Z) = %o, delta = %o  == delta %o: %o\n", tag, #reps, qs, delta, exp[6], delta eq exp[6];
  printf "%o #isotropic = %o  == %o: %o\n", tag, niso, exp[7], niso eq exp[7];
  if exp[8] eq 1 then
    ok, hb := HypBasis(reps, G);
    if ok then
      Pm := [ [bval(a, b, G) : b in hb] : a in hb ]; Pms := &cat[ "[" cat &cat[ Sprint(x) cat " " : x in r ] cat "]" : r in Pm ];
      printf "%o hyperbolic basis of the discriminant form found: pairing matrix rows %o (u(2)+u(2)), q = %o  == true: %o\n", tag, Pms, [qval(x, G) : x in hb], ok;
    else
      printf "%o hyperbolic basis of the discriminant form found  == true: %o\n", tag, ok;
    end if;
  end if;
end procedure;

print "EN-R14-LFM start: candidate lattices for NS(X_etabar) and T(X_etabar), r14 second leg (Magma)";
GNS := dsum(<Umat(1), -E8mat(), -D4mat(), -D4mat()>);
GT  := dsum(<Umat(2), Umat(2)>);
blocks := Determinant(E8mat()) eq 1 and Determinant(D4mat()) eq 4 and Sylvester(E8mat()) eq [8,0,0] and Sylvester(D4mat()) eq [4,0,0];
printf "EN-R14-LFM blocks: det E8 = %o, det D4 = %o, sig E8 = %o, sig D4 = %o  == (1, 4, [8,0,0], [4,0,0]): %o\n", Determinant(E8mat()), Determinant(D4mat()), Sylvester(E8mat()), Sylvester(D4mat()), blocks;
Report("EN-R14-LFM NS_cand=U+E8(-1)+D4(-1)^2", GNS, <18, [1,17,0], -16, [2,2,2,2], 4, 0, 10, 1>);
Report("EN-R14-LFM T_cand=U(2)+U(2)", GT, <4, [2,2,0], 16, [2,2,2,2], 4, 0, 10, 1>);
repsNS, invNS := DiscClasses(GNS); repsT, invT := DiscClasses(GT);
negT := &and[ ((-qval(v, GT)) - 2*Floor((-qval(v, GT))/2)) eq qval(v, GT) : v in repsT ];
printf "EN-R14-LFM -q_T == q_T classwise on all 16 classes of U(2)^2 (so -u(2)+u(2) = u(2)+u(2))  == true: %o\n", negT;
msNS := Sort([ (-qval(v, GNS)) - 2*Floor((-qval(v, GNS))/2) : v in repsNS ]); msT := Sort([ qval(v, GT) : v in repsT ]);
printf "EN-R14-LFM multiset of values of -q_NS_cand equals that of q_T_cand (%o vs %o)  == true: %o\n", SetToSequence(Set(msNS)), SetToSequence(Set(msT)), msNS eq msT;
for t in [<"NS (1,17,4,0)", 1, 17, 4, 0>, <"T (2,2,4,0)", 2, 2, 4, 0>] do
  c := NikulinConds(t[2], t[3], t[4], t[5]);
  printf "EN-R14-LFM (D4) conditions 1..7 for %o: %o ; all satisfied and indefinite  == true: %o\n", t[1], c, (&and c) and t[2] ge 1 and t[3] ge 1;
end for;
print "EN-R14-LFM NEGCTRL NC1 = U+E8(-1)+A1(-1)^4 (det -16, l = 4 but delta = 1):";
GNC1 := dsum(<Umat(1), -E8mat(), -Amat(1), -Amat(1), -Amat(1), -Amat(1)>);
Report("EN-R14-LFM NEGCTRL NC1", GNC1, <14, [1,13,0], -16, [2,2,2,2], 4, 1, 2, 0>);
r1, i1 := DiscClasses(GNC1); d1 := (&and[qval(v, GNC1) in {0,1} : v in r1]) select 0 else 1;
printf "EN-R14-LFM NEGCTRL NC1 fails the delta = 0 predicate (delta = %o)  == true: %o\n", d1, d1 eq 1;
print "EN-R14-LFM NEGCTRL NC2 = U(2)+U (l = 2 != 4):";
GNC2 := dsum(<Umat(2), Umat(1)>);
Report("EN-R14-LFM NEGCTRL NC2", GNC2, <4, [2,2,0], 4, [2,2], 2, 0, 3, 0>);
r2, i2 := DiscClasses(GNC2); l2 := #[d : d in i2 | d ne 1];
printf "EN-R14-LFM NEGCTRL NC2 fails the l = 4 predicate (l = %o)  == true: %o\n", l2, l2 eq 2;
print "EN-R14-LFM NEGCTRL NC3 = U+E8(-1)+D4(+1)^2 (wrong signature):";
GNC3 := dsum(<Umat(1), -E8mat(), D4mat(), D4mat()>);
Report("EN-R14-LFM NEGCTRL NC3", GNC3, <18, [9,9,0], -16, [2,2,2,2], 4, 0, 10, 0>);
s3 := Sylvester(GNC3);
printf "EN-R14-LFM NEGCTRL NC3 fails the signature (1,17) predicate (sig = %o)  == true: %o\n", s3, s3 ne [1,17,0];
print "R14 EN-R14-LFM DONE";
quit;
