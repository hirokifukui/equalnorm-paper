// en_r6_ws_transition_weight2.m -- transition certificate over G = Q(i)(m1,m2) (the R_1 step of Theorem D2-rho(iii)); centres = the 30 G-centres of en_r5_ws_weight2_v5 (EN-R5-W2 CENTRE lines). Same predicates as en_r6_gr_transition.
// For each section and each stage k = 2..4, for every pair (U, U') of stage-k charts that contain the current singular point, the ambient
// standard-chart transition tau_{U->U'} (composite of the blow-up substitutions of U back to the root chart (X,Y,x), followed by the inverse
// substitutions of U') is computed as a rational map, reduced in K(z1,z2,z3), checked regular at the centre c_U, and evaluated: tau(c_U) = c_U'.
// Centres embedded verbatim from the named r5 log; the 30 transitions are the same rational maps as in en_r6_gr_transition. ASCII only; Sprint for printing.
SetColumns(0);
K<i> := QuadraticField(-1);
Kf<m1,m2> := RationalFunctionField(K, 2);   // G = Q(i)(mu1, mu2), fraction field of R_1
F<z1,z2,z3> := RationalFunctionField(Kf, 3);
print "EN-R6-W2TR START transition certificate (K = Q(i), charts of en_r5_gr_resolution_v8, chart j: z_j = T, z_l = v_l)";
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
grand := true; npairs := 0;
for sec in [1, -1] do
  cent := sec eq 1 select centP else centM;
  for k in [1..4] do
    labs := [t[1] : t in cent | t[2] eq k];
    print "EN-R6-W2TR section", sec, " stage", k, " charts containing the centre:", #labs, " labels", Sprint(labs);
    // consistency of the round count: 1, 2, 4, 8
    print "EN-R6-W2TR section", sec, " stage", k, " chart count == 2^(k-1):", #labs eq 2^(k-1);
    grand := grand and (#labs eq 2^(k-1));
    for a in [1..#labs] do for b in [a+1..#labs] do
      U := labs[a]; V := labs[b];
      cU := [t[3] : t in cent | t[1] eq U][1]; cV := [t[3] : t in cent | t[1] eq V][1];
      fU := fwd(U, cent); iV := inv(V, cent);
      tau := [Evaluate(q, fU) : q in iV];   // reduced rational map U -> V
      ev := [evalpt(q, cU) : q in tau];
      regular := &and[e[1] : e in ev];
      same := regular and &and[ev[l][2] eq cV[l] : l in [1..3]];
      // and back: tau^{-1} = fwd(V) then inv(U), at cV
      fV := fwd(V, cent); iU := inv(U, cent);
      tau2 := [Evaluate(q, fV) : q in iU]; ev2 := [evalpt(q, cV) : q in tau2];
      regular2 := &and[e[1] : e in ev2];
      same2 := regular2 and &and[ev2[l][2] eq cU[l] : l in [1..3]];
      npairs +:= 1;
      if k eq 2 then print "EN-R6-W2TR section", sec, " stage 2 transition tau_{", U, "->", V, "} =", Sprint(tau); end if;
      print "EN-R6-W2TR section", sec, " stage", k, " pair", U, V, " tau regular at c_U:", regular, " tau(c_U) == c_V:", same, " tau^-1 regular at c_V:", regular2, " tau^-1(c_V) == c_U:", same2;
      grand := grand and same and same2;
    end for; end for;
    // (G3) the sibling charts NOT containing the singular point do not contain the centre: tau_{U -> W} is not regular at c_U
    if k ge 2 then
      for U in labs do
        parent := U[1..#U-1];
        for jj in [1..3] do
          W := parent cat IntegerToString(jj);
          if W in labs then continue; end if;
          cU := [t[3] : t in cent | t[1] eq U][1];
          fU := fwd(U, cent); iW := inv(W, cent);
          tauW := [Evaluate(q, fU) : q in iW]; evW := [evalpt(q, cU) : q in tauW];
          allreg := &and[e[1] : e in evW]; notcont := not allreg;
          print "EN-R6-W2TR section", sec, " stage", k, " non-containment", U, "->", W, " tau not regular at c_U (centre not in the untouched sibling chart):", notcont;
          grand := grand and notcont;
        end for;
      end for;
    end if;
  end for;
end for;
print "EN-R6-W2TR ALL PAIRS IDENTIFIED (every stage-k centre occurrence is one point of the stage-(k-1) scheme, both sections, both directions):", grand, " pairs", npairs;
print "R6 EN-R6-W2TR DONE";
