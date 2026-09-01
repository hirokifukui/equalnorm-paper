# en_r14_lattice_forms_v1.sage -- r14 (2026-08-27), Sage 10.8 on logos, first leg (from scratch).
# Invariants (rank, parity, signature, det, Smith, l, delta, q-values, isotropic count, hyperbolic basis)
# of the candidate lattices  NS_cand = U + E8(-1) + D4(-1)^2  and  T_cand = U(2) + U(2),
# the seven existence conditions of Nikulin's 2-elementary classification (Dolgachev Thm 1.5.2, ledger GR_PHASE_MINUS1 sec 9 (D4)),
# and -u(2)+u(2) = u(2)+u(2) in Q/2Z.  Negative controls: NC1 (delta = 1), NC2 (l = 2), NC3 (wrong signature).
# Anchor prefix EN-R14-LF.  All predicates are exact (QQ arithmetic); no numerical step.
from itertools import product

def U(m=1): return matrix(ZZ, [[0, m], [m, 0]])
def A(n):   # A_n Cartan (positive definite)
    M = 2*identity_matrix(ZZ, n)
    for i in range(n-1): M[i,i+1] = -1; M[i+1,i] = -1
    return M
def D4():   # D_4 Cartan: node 2 central
    M = 2*identity_matrix(ZZ, 4)
    for (i,j) in [(0,1),(1,2),(1,3)]: M[i,j] = -1; M[j,i] = -1
    return M
def E8():   # E_8 Cartan, Bourbaki numbering: chain 1-3-4-5-6-7-8, node 2 attached to 4
    M = 2*identity_matrix(ZZ, 8)
    for (i,j) in [(1,3),(3,4),(4,5),(5,6),(6,7),(7,8),(2,4)]:
        M[i-1,j-1] = -1; M[j-1,i-1] = -1
    return M
def dsum(*Ms): return block_diagonal_matrix(list(Ms), subdivide=False)

def sylvester(G):   # signature by symmetric Gaussian elimination over QQ (no eigenvalues)
    M = matrix(QQ, G); n = M.nrows(); pos = neg = zer = 0
    M = copy(M)
    for k in range(n):
        piv = None
        for i in range(k, n):
            if M[i,i] != 0: piv = i; break
        if piv is None:
            # find off-diagonal nonzero and symmetrise
            found = False
            for i in range(k, n):
                for j in range(i+1, n):
                    if M[i,j] != 0:
                        M.add_multiple_of_row(i, j, 1); M.add_multiple_of_column(i, j, 1); piv = i; found = True; break
                if found: break
            if not found: zer += n - k; break
        M.swap_rows(k, piv); M.swap_columns(k, piv)
        d = M[k,k]
        for i in range(k+1, n):
            c = M[i,k]/d
            M.add_multiple_of_row(i, k, -c); M.add_multiple_of_column(i, k, -c)
        if d > 0: pos += 1
        else: neg += 1
    return (pos, neg, zer)

def disc_group(G):
    """classes of G^{-1}Z^n / Z^n via Smith form; returns list of representative row vectors (QQ), invariants."""
    G = matrix(ZZ, G); n = G.nrows()
    D, P, Q = G.smith_form()        # D = P*G*Q
    assert D == P*G*Q
    inv = [D[i,i] for i in range(n)]
    # dual lattice = Z^n G^{-1} = Z^n Q D^{-1} P  (Q unimodular) => generators (1/d_i) * row_i(P)
    gens = [(vector(QQ, P.row(i))/inv[i], inv[i]) for i in range(n) if inv[i] != 1]
    reps = []
    for cs in product(*[range(d) for (_, d) in gens]):
        v = sum((c*g for c, (g, d) in zip(cs, gens)), vector(QQ, [0]*n))
        reps.append(v)
    return reps, inv

def qval(v, G):
    x = v*matrix(QQ, G)*v; return x - 2*floor(x/2)      # in Q/2Z, representative in [0,2); floor form (Rational % fails for even denominators)
def bval(v, w, G):
    x = v*matrix(QQ, G)*w; return x - floor(x)           # in Q/Z

def hyperbolic_basis(reps, G):
    """search e1,f1,e2,f2 with q = 0, b(e_i,f_i) = 1/2, other pairings 0, spanning 16 classes (2-elementary)."""
    iso = [v for v in reps if qval(v, G) == 0 and any(x.denominator() > 1 for x in v)]
    n = len(reps)
    for e1 in iso:
        for f1 in iso:
            if bval(e1, f1, G) != QQ(1)/2: continue
            for e2 in iso:
                if bval(e2, e1, G) != 0 or bval(e2, f1, G) != 0: continue
                for f2 in iso:
                    if bval(f2, e1, G) != 0 or bval(f2, f1, G) != 0 or bval(f2, e2, G) != QQ(1)/2: continue
                    span = set()
                    for cs in product(range(2), repeat=4):
                        w = cs[0]*e1 + cs[1]*f1 + cs[2]*e2 + cs[3]*f2
                        span.add(tuple(x - floor(x) for x in w))
                    if len(span) == n: return (e1, f1, e2, f2)
    return None

def nikulin_conditions(tp, tm, l, delta):
    c = {}
    c[1] = (tp + tm >= l)
    c[2] = ((tp + tm + l) % 2 == 0)
    c[3] = (delta != 0) or ((tp - tm) % 4 == 0)
    c[4] = (l != 0) or (delta == 0 and (tp - tm) % 8 == 0)
    c[5] = (l != 1) or ((tp - tm) % 8 == 1)
    c[6] = not (l == 2 and (tp - tm) % 8 == 4) or (delta == 0)
    c[7] = not (delta == 0 and l == tp + tm) or ((tp - tm) % 8 == 0)
    return c

def report(tag, G, exp):
    G = matrix(ZZ, G); n = G.nrows()
    even = all(G[i,i] % 2 == 0 for i in range(n))
    sig = sylvester(G); det = G.det()
    reps, inv = disc_group(G)
    nontriv = [d for d in inv if d != 1]
    l = len(nontriv); twoel = all(d == 2 for d in nontriv)
    qs = sorted(set(qval(v, G) for v in reps))
    delta = 0 if all(q in (0, 1) for q in qs) else 1
    niso = sum(1 for v in reps if qval(v, G) == 0)
    print("%s rank = %d  == %d: %s" % (tag, n, exp['rank'], n == exp['rank']))
    print("%s even = %s  == True: %s" % (tag, even, even == True))
    print("%s signature (pos,neg,zero) = %s  == %s: %s" % (tag, sig, exp['sig'], sig == exp['sig']))
    print("%s det = %d  == %d: %s" % (tag, det, exp['det'], det == exp['det']))
    print("%s Smith nontrivial invariants = %s  == %s: %s" % (tag, nontriv, exp['smith'], nontriv == exp['smith']))
    print("%s l = %d, 2-elementary = %s  == (%d, True): %s" % (tag, l, twoel, exp['l'], (l, twoel) == (exp['l'], True)))
    print("%s #classes = %d, q-values (Q/2Z) = %s, delta = %d  == delta %d: %s" % (tag, len(reps), qs, delta, exp['delta'], delta == exp['delta']))
    print("%s #isotropic = %d  == %s: %s" % (tag, niso, exp['iso'], niso == exp['iso']))
    if exp.get('hyp', False):
        hb = hyperbolic_basis(reps, G)
        ok = hb is not None
        if ok:
            e1, f1, e2, f2 = hb
            Pm = matrix(QQ, [[bval(a, b, G) for b in (e1, f1, e2, f2)] for a in (e1, f1, e2, f2)])
            print("%s hyperbolic basis of the discriminant form found: pairing matrix rows %s (u(2)+u(2)), q = %s  == True: %s" %
                  (tag, [list(r) for r in Pm.rows()], [qval(x, G) for x in hb], ok))
        else:
            print("%s hyperbolic basis of the discriminant form found  == True: %s" % (tag, ok))
    return (sig, l, delta, reps)

print("EN-R14-LF start: candidate lattices for NS(X_etabar) and T(X_etabar), r14 first leg (Sage)")
GNS = dsum(U(1), -E8(), -D4(), -D4())
GT  = dsum(U(2), U(2))
# sanity of the building blocks
print("EN-R14-LF blocks: det E8 = %d, det D4 = %d, E8 even+pos.def = %s, D4 pos.def = %s  == (1, 4, True, True): %s" %
      (E8().det(), D4().det(), all(E8()[i,i] % 2 == 0 for i in range(8)) and sylvester(E8()) == (8,0,0), sylvester(D4()) == (4,0,0),
       (E8().det(), D4().det(), sylvester(E8()), sylvester(D4())) == (1, 4, (8,0,0), (4,0,0))))
sigNS, lNS, dNS, repsNS = report("EN-R14-LF NS_cand=U+E8(-1)+D4(-1)^2", GNS,
        dict(rank=18, sig=(1,17,0), det=-16, smith=[2,2,2,2], l=4, delta=0, iso=10, hyp=True))
sigT, lT, dT, repsT = report("EN-R14-LF T_cand=U(2)+U(2)", GT,
        dict(rank=4, sig=(2,2,0), det=16, smith=[2,2,2,2], l=4, delta=0, iso=10, hyp=True))
# -u(2)+u(2) == u(2)+u(2): the negated form has the same q-values classwise (values in Z/2Z are their own negatives in Q/2Z)
def mod2(x): return x - 2*floor(x/2)
negT = all(mod2(-qval(v, GT)) == qval(v, GT) for v in repsT)
print("EN-R14-LF -q_T == q_T classwise on all 16 classes of U(2)^2 (so -u(2)+u(2) = u(2)+u(2))  == True: %s" % negT)
# q_T = -q_NS: the multiset of q-values of -q_NS equals that of q_T
msNS = sorted(mod2(-qval(v, GNS)) for v in repsNS); msT = sorted(qval(v, GT) for v in repsT)
print("EN-R14-LF multiset of values of -q_NS_cand = %s ; of q_T_cand = %s ; equal  == True: %s" % (sorted(set(msNS)), sorted(set(msT)), msNS == msT))
# Nikulin/Dolgachev Thm 1.5.2 conditions
for (name, tp, tm, l, delta) in [("NS (1,17,4,0)", 1, 17, 4, 0), ("T (2,2,4,0)", 2, 2, 4, 0)]:
    c = nikulin_conditions(tp, tm, l, delta)
    print("EN-R14-LF (D4) conditions 1..7 for %s: %s ; all satisfied and indefinite (tp,tm >= 1)  == True: %s" %
          (name, [c[i] for i in range(1, 8)], all(c.values()) and tp >= 1 and tm >= 1))
# negative controls
print("EN-R14-LF NEGCTRL NC1 = U+E8(-1)+A1(-1)^4 (det -16, l = 4 but delta = 1):")
GNC1 = dsum(U(1), -E8(), -A(1), -A(1), -A(1), -A(1))
s1, l1, d1, r1 = report("EN-R14-LF NEGCTRL NC1", GNC1, dict(rank=14, sig=(1,13,0), det=-16, smith=[2,2,2,2], l=4, delta=1, iso=2))
print("EN-R14-LF NEGCTRL NC1 fails the delta = 0 predicate (delta = %d)  == True: %s" % (d1, d1 == 1))
print("EN-R14-LF NEGCTRL NC2 = U(2)+U (l = 2 != 4):")
GNC2 = dsum(U(2), U(1))
s2, l2, d2, r2 = report("EN-R14-LF NEGCTRL NC2", GNC2, dict(rank=4, sig=(2,2,0), det=4, smith=[2,2], l=2, delta=0, iso=3))
print("EN-R14-LF NEGCTRL NC2 fails the l = 4 predicate (l = %d)  == True: %s" % (l2, l2 == 2))
print("EN-R14-LF NEGCTRL NC3 = U+E8(-1)+D4(+1)^2 (wrong signature):")
GNC3 = dsum(U(1), -E8(), D4(), D4())
s3, l3, d3, r3 = report("EN-R14-LF NEGCTRL NC3", GNC3, dict(rank=18, sig=(9,9,0), det=-16, smith=[2,2,2,2], l=4, delta=0, iso=10))
print("EN-R14-LF NEGCTRL NC3 fails the signature (1,17) predicate (sig = %s)  == True: %s" % (s3, s3 != (1,17,0)))
# SELFCTRL: Sage's own lattice machinery agrees with the hand computation
LNS = IntegralLattice(GNS); LT = IntegralLattice(GT)
sc = (LNS.signature_pair() == (1,17), LT.signature_pair() == (2,2), LNS.discriminant_group().invariants() == (2,2,2,2),
      LT.discriminant_group().invariants() == (2,2,2,2), LNS.determinant() == -16, LT.determinant() == 16)
print("EN-R14-LF SELFCTRL IntegralLattice signature/discriminant_group/det agree with the hand computation: %s  == all True: %s" % (sc, all(sc)))
DNS = LNS.discriminant_group(); DT = LT.discriminant_group()
qNSvals = sorted(set(QQ(x.q().lift()) for x in DNS)); qTvals = sorted(set(QQ(x.q().lift()) for x in DT))
print("EN-R14-LF SELFCTRL discriminant_group q-values NS %s T %s  == [0, 1] both: %s" % (qNSvals, qTvals, qNSvals == [0,1] and qTvals == [0,1]))
print("EN-R14-LF DONE")
