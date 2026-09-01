// en_r7_nonc_ws_weight2.m -- E-R7-3 (GPT R6 sec 3.2, items 4-6): Lemma D2-glue hypothesis (H2) strengthened to EVERY chart of X_(k-1) in the blow-up tree outside L_k
// (siblings AND charts untouched since an earlier stage), G = Q(i)(m1,m2), R_1 chain. Derived from en_r6_ws_transition_weight2.m (r6): the centre tables, fwd/inv/evalpt are
// copied verbatim from that certificate; only the pair enumeration is new. Predicate: tau_(U->W) := inv(W) o fwd(U), reduced, is NOT regular at c_U
// (some component has vanishing reduced denominator) -- exact on the smooth ambient chart (UFD), and equivalent to c_k not in W (Lemma D2-glue, Remark). Expected 140 pairs per chain (2 + 12 + 56 per section): 28 sibling (= r6) + 112 untouched.
SetColumns(0);
K<i> := QuadraticField(-1);
Kf<m1,m2> := RationalFunctionField(K, 2);   // G = Q(i)(mu1, mu2), fraction field of R_1
F<z1,z2,z3> := RationalFunctionField(Kf, 3);
print "EN-R7-NC-W2 START transition certificate (K = Q(i), charts of en_r5_gr_resolution_v8, chart j: z_j = T, z_l = v_l)";
centP := [
  <"C", 1, [Kf| -48, 0, i ]>,
  <"C1", 2, [Kf| 0, 0, -1/96*i ]>,
  <"C3", 2, [Kf| 96*i, 0, 0 ]>,
  <"C11", 3, [Kf| 0, 0, -1/18432*i*m1^2 - 1/18432*i*m2^2 - 1/18432*i ]>,
  <"C13", 3, [Kf| 18432*i/(m1^2 + m2^2 + 1), 0, 0 ]>,
  <"C31", 3, [Kf| 0, 0, 1/48/(m1^2 + m2^2 + 1) ]>,
  <"C33", 3, [Kf| 48*m1^2 + 48*m2^2 + 48, 0, 0 ]>,
  <"C111", 4, [Kf| 0, 0, -1/1769472*i*m1^4 - 1/884736*i*m1^2*m2^2 - 1/1769472*i*m1^2 - 1/1769472*i*m2^4 - 1/1769472*i*m2^2 - 1/1769472*i ]>,
  <"C113", 4, [Kf| 1769472*i/(m1^4 + 2*m1^2*m2^2 + m1^2 + m2^4 + m2^2 + 1), 0, 0 ]>,
  <"C131", 4, [Kf| 0, 0, (1/3538944*m1^6 + 1/1179648*m1^4*m2^2 + 1/1179648*m1^4 + 1/1179648*m1^2*m2^4 + 1/589824*m1^2*m2^2 + 1/1179648*m1^2 + 1/3538944*m2^6 + 1/1179648*m2^4 + 1/1179648*m2^2 + 1/3538944)/(m1^4 + 2*m1^2*m2^2 + m1^2 + m2^4 + m2^2 + 1) ]>,
  <"C133", 4, [Kf| (3538944*m1^4 + 7077888*m1^2*m2^2 + 3538944*m1^2 + 3538944*m2^4 + 3538944*m2^2 + 3538944)/(m1^6 + 3*m1^4*m2^2 + 3*m1^4 + 3*m1^2*m2^4 + 6*m1^2*m2^2 + 3*m1^2 + m2^6 + 3*m2^4 + 3*m2^2 + 1), 0, 0 ]>,
  <"C311", 4, [Kf| 0, 0, (1/2304*i*m1^2 + 1/2304*i*m2^2)/(m1^6 + 3*m1^4*m2^2 + 3*m1^4 + 3*m1^2*m2^4 + 6*m1^2*m2^2 + 3*m1^2 + m2^6 + 3*m2^4 + 3*m2^2 + 1) ]>,
  <"C313", 4, [Kf| (-2304*i*m1^6 - 6912*i*m1^4*m2^2 - 6912*i*m1^4 - 6912*i*m1^2*m2^4 - 13824*i*m1^2*m2^2 - 6912*i*m1^2 - 2304*i*m2^6 - 6912*i*m2^4 - 6912*i*m2^2 - 2304*i)/(m1^2 + m2^2), 0, 0 ]>,
  <"C331", 4, [Kf| 0, 0, 1/48*i/(m1^2 + m2^2) ]>,
  <"C333", 4, [Kf| -48*i*m1^2 - 48*i*m2^2, 0, 0 ]>
];
centM := [
  <"C", 1, [Kf| -48, 0, -i ]>,
  <"C1", 2, [Kf| 0, 0, 1/96*i ]>,
  <"C3", 2, [Kf| -96*i, 0, 0 ]>,
  <"C11", 3, [Kf| 0, 0, 1/18432*i*m1^2 + 1/18432*i*m2^2 + 1/18432*i ]>,
  <"C13", 3, [Kf| -18432*i/(m1^2 + m2^2 + 1), 0, 0 ]>,
  <"C31", 3, [Kf| 0, 0, 1/48/(m1^2 + m2^2 + 1) ]>,
  <"C33", 3, [Kf| 48*m1^2 + 48*m2^2 + 48, 0, 0 ]>,
  <"C111", 4, [Kf| 0, 0, 1/1769472*i*m1^4 + 1/884736*i*m1^2*m2^2 + 1/1769472*i*m1^2 + 1/1769472*i*m2^4 + 1/1769472*i*m2^2 + 1/1769472*i ]>,
  <"C113", 4, [Kf| -1769472*i/(m1^4 + 2*m1^2*m2^2 + m1^2 + m2^4 + m2^2 + 1), 0, 0 ]>,
  <"C131", 4, [Kf| 0, 0, (1/3538944*m1^6 + 1/1179648*m1^4*m2^2 + 1/1179648*m1^4 + 1/1179648*m1^2*m2^4 + 1/589824*m1^2*m2^2 + 1/1179648*m1^2 + 1/3538944*m2^6 + 1/1179648*m2^4 + 1/1179648*m2^2 + 1/3538944)/(m1^4 + 2*m1^2*m2^2 + m1^2 + m2^4 + m2^2 + 1) ]>,
  <"C133", 4, [Kf| (3538944*m1^4 + 7077888*m1^2*m2^2 + 3538944*m1^2 + 3538944*m2^4 + 3538944*m2^2 + 3538944)/(m1^6 + 3*m1^4*m2^2 + 3*m1^4 + 3*m1^2*m2^4 + 6*m1^2*m2^2 + 3*m1^2 + m2^6 + 3*m2^4 + 3*m2^2 + 1), 0, 0 ]>,
  <"C311", 4, [Kf| 0, 0, (-1/2304*i*m1^2 - 1/2304*i*m2^2)/(m1^6 + 3*m1^4*m2^2 + 3*m1^4 + 3*m1^2*m2^4 + 6*m1^2*m2^2 + 3*m1^2 + m2^6 + 3*m2^4 + 3*m2^2 + 1) ]>,
  <"C313", 4, [Kf| (2304*i*m1^6 + 6912*i*m1^4*m2^2 + 6912*i*m1^4 + 6912*i*m1^2*m2^4 + 13824*i*m1^2*m2^2 + 6912*i*m1^2 + 2304*i*m2^6 + 6912*i*m2^4 + 6912*i*m2^2 + 2304*i)/(m1^2 + m2^2), 0, 0 ]>,
  <"C331", 4, [Kf| 0, 0, -1/48*i/(m1^2 + m2^2) ]>,
  <"C333", 4, [Kf| 48*i*m1^2 + 48*i*m2^2, 0, 0 ]>
];
function steps(lab, cent)
  // list of <j, centre-of-parent> along the label (digits after "C")
  out := [];
  for d in [1..#lab-1] do
    parent := lab[1..d]; j := StringToInteger(lab[d+1]);
    idx := [t : t in [1..#cent] | cent[t][1] eq parent];
    assert #idx eq 1;
    Append(~out, <j, cent[idx[1]][3]>);
  end for;
  return out;
end function;
function fwd(lab, cent)   // chart coordinates -> root coordinates (polynomial), as in the v8 'back' maps
  e := [F.1, F.2, F.3];
  st := steps(lab, cent);
  for s in Reverse(st) do
    j := s[1]; c := s[2]; sub := [F!0, F!0, F!0]; sub[j] := F.j + c[j];
    for l in [1..3] do if l ne j then sub[l] := F.j*F.l + c[l]; end if; end for;
    e := [Evaluate(pp, e) : pp in sub];   // compose: root = sub_parent( ... sub_leaf(z) ), innermost first
  end for;
  return e;
end function;
function inv(lab, cent)   // root coordinates -> chart coordinates (rational)
  e := [F.1, F.2, F.3];
  for s in steps(lab, cent) do
    j := s[1]; c := s[2]; n := [F!0, F!0, F!0]; n[j] := e[j] - c[j];
    for l in [1..3] do if l ne j then n[l] := (e[l] - c[l])/(e[j] - c[j]); end if; end for;
    e := n;
  end for;
  return e;
end function;
function evalpt(q, c)   // rational function at a point; returns <ok, value>
  num := Evaluate(Numerator(q), c); den := Evaluate(Denominator(q), c);
  if den eq 0 then return <false, Kf!0>; end if;
  return <true, num/den>;
end function;
grand := true; npairs := 0; nsib := 0; nunt := 0;
for sec in [1, -1] do
  cent := sec eq 1 select centP else centM;
  for k in [2..4] do
    labs := [t[1] : t in cent | t[2] eq k];
    // charts of X_(k-1) in the tree = children of every centre chart of stage <= k-1, minus the charts themselves blown up at a stage <= k-1
    blown := {t[1] : t in cent | t[2] le k-1};
    charts := {};
    for t in cent do if t[2] le k-1 then for jj in [1..3] do Include(~charts, t[1] cat IntegerToString(jj)); end for; end if; end for;
    charts := charts diff blown;
    others := [W : W in Sort(SetToSequence(charts)) | not (W in labs)];
    print "EN-R7-NC-W2 section", sec, " stage", k, " charts of X_(k-1) in the tree outside L_k:", #others, " == 2^(k-1)-1:", #others eq 2^(k-1)-1, " labels", Sprint(others), " L_k", Sprint(labs);
    grand := grand and (#others eq 2^(k-1)-1) and (#labs eq 2^(k-1));
    // planted negative control: W = another chart of L_k (contains the centre by (H1)) must make the predicate FALSE
    if #labs ge 2 then
      U0 := labs[1]; W0 := labs[2]; cU0 := [t[3] : t in cent | t[1] eq U0][1];
      ev0 := [evalpt(q, cU0) : q in [Evaluate(q, fwd(U0, cent)) : q in inv(W0, cent)]];
      nc0 := #[l : l in [1..3] | not ev0[l][1]] gt 0;
      print "EN-R7-NC-W2 section", sec, " stage", k, " NEGCTRL", U0, "->", W0, " (centre chart, must be false):", nc0, " expected false, ok:", nc0 eq false;
      grand := grand and (nc0 eq false);
    end if;
    for U in labs do
      cU := [t[3] : t in cent | t[1] eq U][1];
      fU := fwd(U, cent);
      for W in others do
        kind := (W[1..#W-1] eq U[1..#U-1]) select "sibling" else "untouched(stage " cat IntegerToString(#W-1) cat ")";
        iW := inv(W, cent);
        tauW := [Evaluate(q, fU) : q in iW]; evW := [evalpt(q, cU) : q in tauW];
        nonreg := [l : l in [1..3] | not evW[l][1]];
        notcont := #nonreg gt 0;
        npairs +:= 1; if kind eq "sibling" then nsib +:= 1; else nunt +:= 1; end if;
        print "EN-R7-NC-W2 section", sec, " stage", k, " non-containment", U, "->", W, " ", kind, " tau not regular at c_U (centre not in the chart):", notcont, " nonregular components", Sprint(nonreg);
        grand := grand and notcont;
      end for;
    end for;
  end for;
end for;
print "EN-R7-NC-W2 ALL NON-CENTRE CHARTS EXCLUDED (H2 strengthened: for every stage k = 2..4 and every chart of X_(k-1) in the tree outside L_k, tau_(U->W) is not regular at c_U; both sections):", grand, " pairs", npairs, " sibling", nsib, " untouched", nunt, " pairs == 140:", npairs eq 140;
print "R7 EN-R7-NC-W2 DONE";
