SetColumns(0);
// en_r14_embedding_surj_magma_v1.m -- r14 (2026-08-27), Magma V2.29-7 on A9, second leg (independent of the Sage leg).
// Surjectivity of O(T) -> O(q_T), T = U(2)+U(2).  Here T is taken directly as Z^4 with Gram 2*(U+U) in a hyperbolic basis e1,f1,e2,f2;
// T^vee = (1/2)T, A_T = T/2T = F_2^4, q_T(a,b,c,d) = ab + cd in Z/2Z, and the reduction map is g -> g mod 2.
// Generators of a subgroup of O(T): permutation of the two hyperbolic planes, swap e1<->f1, -1, and the Eichler transvections
// E(e,v): x -> x + <x,e> v - <x,v> e - (1/2)<v,v><x,e> e for isotropic e in {e1,f1,e2,f2} and v orthogonal to e, with <,> the pairing of U+U = Gram/2
// (isometries of U+U and of U(2)+U(2) coincide; with the U(2)+U(2) pairing every <x,e> is even and the transvections would be trivial mod 2) -- checked to be integral isometries of Gram.
// O(q_T) is enumerated by brute force in GL_4(F_2).  Anchor prefix EN-R14-SURJM.  ASCII only.
Z := IntegerRing(); F2 := GF(2);
Gram := 2*DiagonalJoin(Matrix(Z,2,2,[0,1,1,0]), Matrix(Z,2,2,[0,1,1,0]));
n := 4; I4 := IdentityMatrix(Z, n);
Gram0 := DiagonalJoin(Matrix(Z,2,2,[0,1,1,0]), Matrix(Z,2,2,[0,1,1,0]));   // U+U = Gram/2: O(U(2)+U(2)) = O(U+U); the Eichler formula is applied to the U+U pairing
function ip(x, y) return (Matrix(x)*Gram0*Transpose(Matrix(y)))[1,1]; end function;
function IsIso(M) return M*Gram*Transpose(M) eq Gram and Abs(Determinant(M)) eq 1; end function;
e := [I4[i] : i in [1..4]];   // e1, f1, e2, f2 = e[1], e[2], e[3], e[4]
gens := [];
// swap planes
P := PermutationMatrix(Z, [3,4,1,2]); Append(~gens, P);
// swap e1 <-> f1
Q := PermutationMatrix(Z, [2,1,3,4]); Append(~gens, Q);
// -1
Append(~gens, -I4);
// Eichler transvections: for isotropic e = e[i] and v orthogonal to e with v in {e[j], e[j]+e[k]}: rows = images of basis vectors
function Eichler(ev, v)
  rows := [];
  for i in [1..n] do
    x := e[i];
    y := x + ip(x, ev)*v - ip(x, v)*ev - (ip(v, v) div 2)*ip(x, ev)*ev;   // <v,v> is even (Gram even)
    Append(~rows, Eltseq(y));
  end for;
  return Matrix(Z, n, n, &cat rows);
end function;
for i in [1..4] do
  ev := e[i];
  for j in [1..4] do
    if ip(e[j], ev) eq 0 and j ne i then Append(~gens, Eichler(ev, e[j])); end if;
  end for;
end for;
isoOK := &and[IsIso(M) : M in gens];
printf "EN-R14-SURJM %o generators (2 permutations, -1, %o Eichler transvections) are integral isometries of Gram(U(2)+U(2))  == true: %o\n", #gens, #gens - 3, isoOK;
// q_T on F_2^4 in the hyperbolic basis
V := VectorSpace(F2, 4);
function qhyp(v) return v[1]*v[2] + v[3]*v[4]; end function;
function preserves(M, q) return &and[ q(v*M) eq q(v) : v in V ]; end function;
GL := GL(4, F2);
Oq := [Matrix(g) : g in GL | preserves(Matrix(g), qhyp)];
printf "EN-R14-SURJM |GL_4(F_2)| = %o, |O(q_T)| (brute force, q = ab+cd) = %o  == (20160, 72): %o\n", #GL, #Oq, #GL eq 20160 and #Oq eq 72;
img := sub< GL | [GL!ChangeRing(M, F2) : M in gens] >;
OqSet := {GL!M : M in Oq};
imgSet := {g : g in img};
printf "EN-R14-SURJM image of <generators> mod 2: order %o, contained in O(q_T): %o, equal to O(q_T): %o  == (72, true, true): %o\n", #img, imgSet subset OqSet, imgSet eq OqSet, #img eq 72 and imgSet eq OqSet;
printf "EN-R14-SURJM hence O(U(2)+U(2)) -> O(q_T) is surjective  == true: %o\n", imgSet eq OqSet;
// structure check: O^+_4(2) = (S3 x S3) : 2, order 72
printf "EN-R14-SURJM O(q_T) group order 72 and non-abelian, |center| = %o  == (true, 1): %o\n", #Center(sub<GL|Oq>), #sub<GL|Oq> eq 72 and not IsAbelian(sub<GL|Oq>) and #Center(sub<GL|Oq>) eq 1;
// NEGCTRL NC1: minus-type form ab + c^2 + cd + d^2 (u(2)+v(2)), |O| = 120, not preserved by the image
function qminus(v) return v[1]*v[2] + v[3]*v[3] + v[3]*v[4] + v[4]*v[4]; end function;
Oqm := [Matrix(g) : g in GL | preserves(Matrix(g), qminus)];
imgM := #[g : g in img | preserves(Matrix(g), qminus)];
printf "EN-R14-SURJM NEGCTRL NC1 |O(q_minus)| = %o (O^-_4(2)), #image elements preserving q_minus = %o  == (120, <72): %o\n", #Oqm, imgM, #Oqm eq 120 and imgM lt 72;
// NEGCTRL NC2: only the two permutations and -1: proper subgroup
sub2 := sub< GL | [GL!ChangeRing(M, F2) : M in gens[1..3]] >;
printf "EN-R14-SURJM NEGCTRL NC2 image of {P, Q, -1} mod 2 has order %o  == < 72: %o\n", #sub2, #sub2 lt 72;
print "R14 EN-R14-SURJM DONE";
quit;
