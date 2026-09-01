# en_r10_torsion_glue_v2.sage -- r10 control for GPT R9 sec 9: index-2 overlattice N = L + Z*P2, P2 = class of the generic 2-torsion section
# (Corollary D1-geom: P2.O = 0, P2 meets Theta_4 at both I_8), in the basis of en_r5_lattice18 (O,F,C1..C7,D1..D7,T,S). Tag [MC] single leg (Sage).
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
pred['P2.T == 0 and P2.S == 0 (torsion is orthogonal to MW under Shioda pairing; here P2.T = P2.S = 0 as classes)'] = ip(P2, e('T')) == 0 and ip(P2, e('S')) == 0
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
print("EN-R10-GLUE NEGCTRL m=2 glue: P.P =", ip(Pbad,Pbad), " != -2 (not the class of a torsion section):", ip(Pbad,Pbad) != -2)
print("EN-R10-GLUE DONE")
