# en_r14_embedding_surj_v1.sage -- r14 (2026-08-27), Sage 10.8 on logos, first leg.
# Surjectivity of O(T) -> O(q_T) for T = U(2)+U(2) (GPT R13 sec 10.2, items 35-42; ledger GR_PHASE_MINUS1 sec 9(c)).
# Model: T = (M_2(Z), 4 det) in the basis (E11, E22, E12, -E21): Gram = 2 * (U + U).  T^vee = (1/2) T, so A_T = T/2T = F_2^4 and the
# reduction O(T) -> O(q_T) is g -> g mod 2.  q_T on A_T is q(a,b,c,d) = ab + cd in Z/2Z (hyperbolic basis).
# Generators used: X -> A X B^{-1} for A, B in {S, Tm} (generators of SL_2(Z)) and X -> X^T; each is checked to be an integral isometry of the Gram.
# O(q_T) is enumerated by brute force in GL_4(F_2) (20160 matrices).  Anchor prefix EN-R14-SURJ.
# Negative controls: NC1 wrong quadratic form (minus type ab + c^2 + cd + d^2) is not preserved by the image; NC2 a proper generator subset has image order < 72.
from itertools import product
F2 = GF(2)
Gram = 2*block_diagonal_matrix([matrix(ZZ,[[0,1],[1,0]]), matrix(ZZ,[[0,1],[1,0]])], subdivide=False)   # basis E11, E22, E12, -E21
def X_of(v):  # coordinates (a,d,b,c') with c' = -c : X = [[a, b],[-c', d]]
    a, d, b, cp = v
    return matrix(ZZ, [[a, b], [-cp, d]])
def v_of(X):
    return vector(ZZ, [X[0,0], X[1,1], X[0,1], -X[1,0]])
S = matrix(ZZ, [[0,-1],[1,0]]); Tm = matrix(ZZ, [[1,1],[0,1]])
def mat_of_map(f):   # 4x4 integer matrix of a linear map on coordinates (row-vector convention: v -> v*M)
    cols = [v_of(f(X_of(e))) for e in identity_matrix(ZZ,4).rows()]
    return matrix(ZZ, cols)   # rows = images of basis vectors, so v -> v*M
gens = {}
for (nameA, A) in [("S", S), ("T", Tm)]:
    gens["L_"+nameA] = mat_of_map(lambda X, A=A: A*X)
    gens["R_"+nameA] = mat_of_map(lambda X, A=A: X*A.inverse())
gens["transpose"] = mat_of_map(lambda X: X.transpose())
ok_iso = {k: (M*Gram*M.transpose() == Gram and M.det() in (1,-1)) for k, M in gens.items()}
print("EN-R14-SURJ generators are integral isometries of Gram(U(2)+U(2)): %s  == all True: %s" % (ok_iso, all(ok_iso.values())))
# check the Gram really is 2*det in the chosen basis
chk = all(v*Gram*v == 4*X_of(v).det() for v in (vector(ZZ,t) for t in product(range(-2,3), repeat=4)))
print("EN-R14-SURJ v*Gram*v = 4 det X(v) on the box [-2,2]^4 (U(2)+U(2) = (M_2(Z), 4 det); U+U = (M_2(Z), 2 det))  == True: %s" % chk)
def q_hyp(v): a, d, b, c = [F2(x) for x in v]; return a*d + b*c          # ab+cd in the (E11,E22,E12,-E21) pairing: pairs (a,d), (b,c')
V = [vector(F2, t) for t in product(range(2), repeat=4)]
def preserves(M, q): return all(q(v*M) == q(v) for v in V)
GL4 = [M for M in MatrixSpace(F2, 4) if M.is_invertible()]
Oq = [M for M in GL4 if preserves(M, q_hyp)]
print("EN-R14-SURJ |GL_4(F_2)| = %d, |O(q_T)| (brute force, q = ab+cd) = %d  == (20160, 72): %s" % (len(GL4), len(Oq), (len(GL4), len(Oq)) == (20160, 72)))
def generate(mats):
    G = set(); frontier = [identity_matrix(F2, 4)]
    G.add(tuple(frontier[0].list()))
    while frontier:
        new = []
        for M in frontier:
            for g in mats:
                N = M*g; key = tuple(N.list())
                if key not in G: G.add(key); new.append(N)
        frontier = new
    return G
img = generate([M.change_ring(F2) for M in gens.values()])
OqKeys = set(tuple(M.list()) for M in Oq)
print("EN-R14-SURJ image of <generators> mod 2: order %d, contained in O(q_T): %s, equal to O(q_T): %s  == (72, True, True): %s" %
      (len(img), img <= OqKeys, img == OqKeys, (len(img), img <= OqKeys, img == OqKeys) == (72, True, True)))
print("EN-R14-SURJ hence O(U(2)+U(2)) -> O(q_T) is surjective  == True: %s" % (img == OqKeys))
# NC1: minus-type form ab + c^2 + cd + d^2 (u(2)+v(2)); the image does not preserve it
def q_minus(v): a, d, b, c = [F2(x) for x in v]; return a*d + b*b + b*c + c*c
Oq_minus = [M for M in GL4 if preserves(M, q_minus)]
imgM = [M for M in (matrix(F2,4,4,list(k)) for k in img) if preserves(M, q_minus)]
print("EN-R14-SURJ NEGCTRL NC1 |O(q_minus)| = %d (O^-_4(2)), #image elements preserving q_minus = %d  == (120, <72): %s" % (len(Oq_minus), len(imgM), len(Oq_minus) == 120 and len(imgM) < 72))
# NC2: generators without transpose and without R_S: proper subgroup
sub = generate([gens[k].change_ring(F2) for k in ("L_S", "L_T", "R_T")])
print("EN-R14-SURJ NEGCTRL NC2 image of {L_S, L_T, R_T} mod 2 has order %d  == < 72: %s" % (len(sub), len(sub) < 72))
print("EN-R14-SURJ DONE")
