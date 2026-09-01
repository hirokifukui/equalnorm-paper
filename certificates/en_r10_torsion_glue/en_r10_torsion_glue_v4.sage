# en_r10_torsion_glue_v4.sage -- r10/r11 control for GPT R9 sec 9: index-2 overlattice N = L + Z*P2, P2 = class of the generic 2-torsion section
# (Corollary D1-geom: P2.O = 0, P2 meets Theta_4 at both I_8), in the basis of en_r5_lattice18 (O,F,C1..C7,D1..D7,T,S). Tag [MC] single leg (Sage).
# v4 (r11, E-R11-5) = v3 + the discriminant form q_N determined exactly (all 16 classes, delta = 0, two hyperbolic bases: one found by search, one = GPT R10 sec 5) + the P2.T/P2.S wording (divisor intersection numbers, not the Shioda pairing).
# v3 = v2 with the isotropic-count comment corrected (v(2)+v(2) is isometric to u(2)+u(2); the contrasting form is u(2)+v(2)). v2: v1 replaced O by P2 in the basis (wrong: O is then not in the span, index 1); v2 replaces C1 (coefficient -1/2 on C1 in P2).
n = 18
names = ['O','F'] + ['C%d'%j for j in range(1,8)] + ['D%d'%j for j in range(1,8)] + ['T','S']
idx = {nm:k for k,nm in enumerate(names)}
G = matrix(ZZ, n, n, 0)
def setv(a,b,v): G[idx[a],idx[b]] = v; G[idx[b],idx[a]] = v
for nm in names: G[idx[nm],idx[nm]] = -2
G[idx['F'],idx['F']] = 0
setv('O','F',1); setv('T','F',1); setv('S','F',1)
for pre in ['C','D']:
    for j in range(1,7): setv(pre+str(j), pre+str(j+1), 1)
setv('T','C2',1); setv('T','D2',1); setv('S','D4',1)
print("EN-R10-GLUE L det =", G.det(), " == -64:", G.det() == -64)
def glue(m):
    v = vector(QQ, n); v[idx['O']] = 1; v[idx['F']] = 2
    for j in range(1,8):
        c = QQ(min(m,j)*(8-max(m,j)))/8
        v[idx['C%d'%j]] -= c; v[idx['D%d'%j]] -= c
    return v
def e(nm): return vector(QQ,[1 if x==nm else 0 for x in names])
def ip(u,w): return (u*G*w)
P2 = glue(4)
print("EN-R10-GLUE P2 coefficients on C1..C7:", [P2[idx['C%d'%j]] for j in range(1,8)], " == -1/2*(1,2,3,4,3,2,1):", [P2[idx['C%d'%j]] for j in range(1,8)] == [-QQ(k)/2 for k in (1,2,3,4,3,2,1)])
pred = {}
pred['P2.P2 == -2'] = ip(P2,P2) == -2
pred['P2.F == 1'] = ip(P2, e('F')) == 1
pred['P2.O == 0'] = ip(P2, e('O')) == 0
pred['P2.C4 == 1 and P2.D4 == 1'] = ip(P2, e('C4')) == 1 and ip(P2, e('D4')) == 1
pred['P2.Cj == 0 and P2.Dj == 0 for j != 4'] = all(ip(P2, e(p+str(j))) == 0 for p in 'CD' for j in (1,2,3,5,6,7))
pred['P2.T == 0 and P2.S == 0 (divisor intersection numbers from the displayed relation and the component indices T on Theta_2, S on Theta_0/Theta_4; NOT the Shioda pairing)'] = ip(P2, e('T')) == 0 and ip(P2, e('S')) == 0
pred['P2 not in L (a denominator 2)'] = any(c.denominator() == 2 for c in P2)
pred['2*P2 in L'] = all((2*c).denominator() == 1 for c in P2)
for k,v in pred.items(): print("EN-R10-GLUE P2", k, ":", v)
# N = L + Z P2: Z-basis = L basis with C1 replaced by P2 (P2 has coefficient -1/2 on C1, so C1 = -2 P2 + (integral combination) is in the span)
B = matrix(QQ, n, n, 0)
for k in range(n): B[k,k] = 1
B[idx['C1']] = P2
C1_in_N = -2*P2 + 2*e('O') + 4*e('F') - sum(QQ(k)*e('C%d'%j) for j,k in zip(range(2,8),(2,3,4,3,2,1))) - sum(QQ(k)*e('D%d'%j) for j,k in zip(range(1,8),(1,2,3,4,3,2,1)))
print("EN-R10-GLUE C1 = -2 P2 + 2 O + 4 F - (2C2+3C3+4C4+3C5+2C6+C7) - (D1+2D2+3D3+4D4+3D5+2D6+D7):", C1_in_N == e('C1'))
GN = B * G * B.transpose()
print("EN-R10-GLUE N integral Gram:", all(x in ZZ for x in GN.list()))
GN = GN.change_ring(ZZ)
print("EN-R10-GLUE N even:", all(GN[i,i] % 2 == 0 for i in range(n)))
print("EN-R10-GLUE det N =", GN.det(), " == -16:", GN.det() == -16, " index [N:L] =", (QQ(G.det())/GN.det()).sqrt())
inv = [abs(e0) for e0 in GN.smith_form()[0].diagonal() if abs(e0) != 1]
print("EN-R10-GLUE Smith invariants of N (entries != 1):", sorted(inv), " == [2,2,2,2]:", sorted(inv) == [2,2,2,2])
L = IntegralLattice(GN)
Disc = L.discriminant_group()
print("EN-R10-GLUE discriminant group invariants:", Disc.invariants())
iso = [a for a in Disc if a.q() == 0]
ord2 = [a for a in Disc if a != Disc.zero()]
print("EN-R10-GLUE #isotropic elements of A_N (q = 0 in Q/2Z):", len(iso), " (u(2)+u(2) = v(2)+v(2): 10 of 16; u(2)+v(2): 6 of 16; parity delta not tested) == 10:", len(iso) == 10)
Pbad = glue(2)
# ---- r11 (E-R11-5): exact discriminant form q_N on A_N = N^vee/N ----
def fr(x): return x - floor(x)
def m2(x): return x - 2*floor(x/2)
def red(v): return tuple(fr(c) for c in v)
GNi = GN.inverse()
dualgens = [GNi.column(k) for k in range(n)]
seen = {red(vector(QQ,[0]*n))}; frontier = [vector(QQ,[0]*n)]; allc = [vector(QQ,[0]*n)]
while frontier:
    new = []
    for a in frontier:
        for g in dualgens:
            b = vector(QQ, red(a+g))
            if tuple(b) not in seen:
                seen.add(tuple(b)); new.append(b); allc.append(b)
    frontier = new
def qN(v): return m2(v*GN*v)
def bN(u,v): return fr(u*GN*v)
qs = [qN(v) for v in allc]
print("EN-R11-QN #classes of A_N =", len(allc), " == 16:", len(allc) == 16, " all classes in (1/2)N:", all(all((2*c) in ZZ for c in v) for v in allc))
print("EN-R11-QN q-values on A_N (Q/2Z):", sorted(set(qs)), " all integral => delta = 0:", all(x in ZZ for x in qs))
print("EN-R11-QN #isotropic =", sum(1 for x in qs if x == 0), " == 10:", sum(1 for x in qs if x == 0) == 10)
nm2 = list(names); nm2[idx['C1']] = 'P2'   # N-basis names
def cls(lst):
    v = vector(QQ,[0]*n)
    for nm in lst: v[idx['C1'] if nm == 'P2' else idx[nm]] += QQ(1)/2
    return v
from itertools import product
def check_basis(label, B4):
    inN = all(all(c in ZZ for c in GN*v) for v in B4)
    qz = [qN(v) for v in B4]
    M = matrix(QQ, [[bN(a,b) for b in B4] for a in B4])
    H = matrix(QQ, [[0,1/2,0,0],[1/2,0,0,0],[0,0,0,1/2],[0,0,1/2,0]])
    span = set(red(sum(c*v for c,v in zip(cf,B4))) for cf in product([0,1],repeat=4))
    print("EN-R11-QN", label, "classes in N^vee:", inN, " q(e1,f1,e2,f2) =", qz, " == [0,0,0,0]:", qz == [0,0,0,0])
    print("EN-R11-QN", label, "pairing matrix == hyperbolic u(2)+u(2) form [[0,1/2],[1/2,0]]^2:", M == H, " span size =", len(span), " == 16:", len(span) == 16)
    return inN and qz == [0,0,0,0] and M == H and len(span) == 16
# basis A: found by search in r11 (r11_qN_rederive_v2, blind before reading GPT R10)
BA = [cls(['P2','C5','C7','D1','D3','D5','D7','S']), cls(['O','D1','D3','S']), cls(['D1','D3','D5','D7']), cls(['C3','C5','C7','D1','D5','D7','T','S'])]
# basis B: GPT R10 sec 5
BB = [cls(['P2','C5','C7','S']), cls(['O','D5','D7','S']), cls(['D1','D3','D5','D7']), cls(['O','P2','C3','D3','D5','D7','T','S'])]
okA = check_basis("basis A (r11 search):", BA)
okB = check_basis("basis B (GPT R10 sec 5):", BB)
print("EN-R11-QN q_N isometric to u(2)+u(2) (delta = 0, hyperbolic basis of A_N exhibited):", okA and okB and all(x in ZZ for x in qs))
# negative control for the form: the sublattice L itself has A_L = (Z/2)^2 + (Z/4)^2, not 2-elementary
DL = IntegralLattice(G).discriminant_group()
print("EN-R11-QN NEGCTRL A_L invariants:", DL.invariants(), " != (2,2,2,2):", tuple(DL.invariants()) != (2,2,2,2))
print("EN-R10-GLUE NEGCTRL m=2 glue: P.P =", ip(Pbad,Pbad), " != -2 (not the class of a torsion section):", ip(Pbad,Pbad) != -2)
print("EN-R10-GLUE DONE")
