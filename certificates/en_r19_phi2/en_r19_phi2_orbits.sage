
# en_r19_phi2_orbits — homogenise, S3-orbit classification, absolute irreducibility (items 59-61 completion)
import sys
sys.stdout.reconfigure(line_buffering=True)
H.<W0,W1,W2> = PolynomialRing(QQ)
K.<w0,w2> = PolynomialRing(QQ)
facs_chart = [K(-w0^2 + 16*w2), K(w2^2 - 16*w0), K(16*w0*w2 - 1),
  K(-16*w0^4 + 48*w0^3*w2 - 48*w0^2*w2^2 + 16*w0*w2^3 + 48*w0^3 + 208*w0^2*w2 - 48*w0^2 + w2^2 + 16*w0),
  K(-16*w0^3*w2 + 48*w0^2*w2^2 - 48*w0*w2^3 + 16*w2^4 - 208*w0*w2^2 - 48*w2^3 - w0^2 + 48*w2^2 - 16*w2),
  K(w0^2*w2^2 + 16*w0^3 + 16*w2^3 - 48*w0^2 + 208*w0*w2 - 48*w2^2 + 48*w0 + 48*w2 - 16)]
def homog(f):
    d = f.degree()
    g = H(0)
    for mono, c in f.dict().items():
        a, b = mono
        g += c * W0^a * W2^b * W1^(d - a - b)
    return g
Fh = [homog(f) for f in facs_chart]
for i, g in enumerate(Fh):
    print("HOMOG deg", g.degree(), ":", str(g)[:150])
import itertools
def normalize(g):
    # up to scalar: divide by leading coeff sign/content
    c = g.content() if hasattr(g,'content') else 1
    g = g / gcd([QQ(cc) for cc in g.coefficients()])
    lc = g.lc()
    return g / lc
perms = list(itertools.permutations([0,1,2]))
V = [W0,W1,W2]
def act(g, p):
    return g(*[V[p.index(k)] for k in range(3)])
norm = [normalize(g) for g in Fh]
orbits = []
used = set()
for i in range(6):
    if i in used: continue
    orb = [i]
    used.add(i)
    for jx in range(i+1, 6):
        if jx in used: continue
        if any(normalize(act(norm[i], p)) == norm[jx] for p in perms):
            orb.append(jx); used.add(jx)
    orbits.append(orb)
print("S3 ORBITS (indices):", orbits)
print("CONIC ORBIT is {W_i^2 = 16 W_j W_k}:",
      normalize(Fh[2]) == normalize(H(W1^2 - 16*W0*W2)) or normalize(Fh[2]) == normalize(H(16*W0*W2 - W1^2)))
# absolute irreducibility: conic W1^2-16W0W2 is smooth => abs irred; quartics: factor over a splitting field / QQbar via chart curve
for i in [3,4,5]:
    f = facs_chart[i]
    C = f.change_ring(QQbar)
    ff = C.factor()
    print("QUARTIC", i, "abs-irreducible over QQbar:", len(ff) == 1 and ff[0][1] == 1)
print("EN-R19-PHI2-ORB DONE")
