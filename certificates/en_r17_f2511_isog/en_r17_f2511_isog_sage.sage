import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r17_f2511_isog_sage.sage -- r17 (2026-08-27), Sage 10.8 on logos. Non-isogeny (over Qbar) of the Legendre pair E_al, E_be of Theorem K2 at (2,5,11)
# (and, as a consistency check, at (1,3,7)) by reduction: an isogeny E_al -> E_be over Qbar is defined over a finite extension K'/L; at a prime of K' above a
# split prime p of L of good reduction it reduces to an isogeny over a finite field; isogenous curves over F_p-bar have the same isogeny class over F_p-bar,
# and that class is detected by (i) supersingular vs ordinary and (ii) for ordinary curves the field Q(sqrt(a_p^2 - 4p)) = End^0. Hence one split prime p with
# different invariants proves non-isogeny. Witnesses are listed for p < 200. Controls: (P) E_al vs E_{1/al} (isomorphic, Legendre symmetry) never separates;
# (P') E_al vs E_al/<2-torsion> (2-isogenous) never separates. Anchor EN-R17-F2511.
from sage.all import *
y = polygen(QQ, 'y')
def legendre(K, t): return EllipticCurve(K, [0, -(1+t), 0, t, 0])
def invariants(E, P):
    p = P.smallest_integer(); r = E.reduction(P); a = r.trace_of_frobenius()
    ss = (a % p == 0)
    return (p, a, 'ss' if ss else squarefree_part(a^2 - 4*p))
def separate(E1, E2, L, bad, pmax=200):
    wit = []
    for p in primes(3, pmax):
        if p in bad: continue
        Ps = L.primes_above(p)
        if len(Ps) != 2: continue
        P = Ps[0]
        i1 = invariants(E1, P); i2 = invariants(E2, P)
        if i1[2] != i2[2]: wit.append((p, i1[1], i2[1], i1[2], i2[2]))
    return wit
for (label, D, alnum, alden) in [("(2,5,11)", 14, (71, 12), 25), ("(1,3,7)", 165, (19, 1), 6)]:
    L = NumberField(y^2 - D, 's'); s = L.gen()
    al = (alnum[0] + alnum[1]*s)/alden; be = (alnum[0] - alnum[1]*s)/alden
    Ea = legendre(L, al); Eb = legendre(L, be)
    bad = set()
    for E in (Ea, Eb):
        for P in E.discriminant().support(): bad.add(P.smallest_integer())
    bad |= {2}
    wit = separate(Ea, Eb, L, bad)
    print("EN-R17-F2511 %s L = Q(sqrt %d), al = (%d %s %d sqrt%d)/%d: bad primes %s ; separating split primes (p, a_p(E_al), a_p(E_be), class(E_al), class(E_be)) below 200: %s" % (label, D, alnum[0], '+', alnum[1], D, alden, sorted(bad), wit))
    print("EN-R17-F2511 %s VERDICT: E_al and E_be are NOT isogenous over Qbar (at least one split prime of good reduction separates the F_p-bar isogeny classes): %s ; number of witnesses %d" % (label, len(wit) > 0, len(wit)))
    # controls at this fibre
    Ec = legendre(L, 1/al)                       # isomorphic to E_al (Legendre symmetry t -> 1/t)
    T2 = Ea(0, 0)                                # 2-torsion point (0,0)
    Eiso = Ea.isogeny(T2).codomain()             # 2-isogenous curve
    badc = set(bad)
    for E in (Ec, Eiso):
        for P in E.discriminant().support(): badc.add(P.smallest_integer())
    w1 = separate(Ea, Ec, L, badc); w2 = separate(Ea, Eiso, L, badc)
    print("EN-R17-F2511 %s CONTROLS: E_al vs E_{1/al} (isomorphic) separating primes: %s (expect none) ; E_al vs its 2-isogenous curve separating primes: %s (expect none) ; both empty: %s" % (label, w1, w2, len(w1) == 0 and len(w2) == 0))
print("EN-R17-F2511 DONE")
