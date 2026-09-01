# en_r20_phi2_prov (Sage leg, v3): q-expansion checker; GATE6 with explicit models
# (v2 defect: EllipticCurve(j=0) has no rational 2-torsion, GATE6d was vacuous)
R2.<X,Y> = PolynomialRing(QQ)
Phi2 = X^3 + Y^3 - X^2*Y^2 + 1488*(X^2*Y + X*Y^2) - 162000*(X^2 + Y^2) \
       + 40773375*X*Y + 8748000000*(X + Y) - 157464000000000
print("GATE2 SYMMETRY:", Phi2 == Phi2(Y, X))
prec = 80
j1 = j_invariant_qexp(prec)
Lq = j1.parent(); q = Lq.gen()
j2 = j1(q^2)
F = Phi2(j1, j2)
vanish = (F == 0) or (F.valuation() >= prec//2)
print("GATE5 Phi2(j(q), j(q^2)) vanishes to O(q^%d):" % (prec//2), vanish)
E1 = EllipticCurve([-1, 0])   # y^2 = x^3 - x, j = 1728, full rational 2-torsion
print("GATE6a j(E1) == 1728:", E1.j_invariant() == 1728)
t1 = sorted(set(phi.codomain().j_invariant() for phi in E1.isogenies_prime_degree(2)))
print("GATE6b derived 2-isogenous j from y^2=x^3-x:", t1)
assert len(t1) >= 2 and 287496 in t1, "nonvacuity"
E0 = EllipticCurve([0, 1])    # y^2 = x^3 + 1, j = 0, rational 2-torsion at x = -1
print("GATE6c j(E0) == 0:", E0.j_invariant() == 0)
t0 = sorted(set(phi.codomain().j_invariant() for phi in E0.isogenies_prime_degree(2)))
print("GATE6d derived 2-isogenous j from y^2=x^3+1:", t0)
assert len(t0) >= 1 and 54000 in t0, "nonvacuity"
print("GATE6e Phi2(1728, t) = 0 for all derived t:", all(Phi2(1728, t) == 0 for t in t1))
print("GATE6f Phi2(0, t) = 0 for all derived t:", all(Phi2(0, t) == 0 for t in t0))
Mut = Phi2 + 1
FM = Mut(j1, j2)
mvanish = (FM == 0) or (FM.valuation() >= prec//2)
print("GATE7 mutated series vanishing (expected False):", mvanish)
try:
    DBP = ClassicalModularPolynomialDatabase()[2]
    print("GATE8 kohel DB present; eq:", R2(DBP) == Phi2)
except Exception as e:
    print("GATE8 kohel DB absent (not an error):", type(e).__name__)
print("R20 PHI2PROV SAGE DONE")
