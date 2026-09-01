import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r4_p13_upper_cert.sage -- GPT R3 items 57, 63-68: the Frobenius characteristic polynomial of X_(1,3,7) over F_13 on H^2 from the point counts,
# with every predicate exact (no floating point). Anchor EN-R4-P13 (predicate lines).
# INPUT (provenance, not recomputed here -- item 56): the point counts of the r2 Magma certificate en_r2_picard_pilot3:
#   N_13   =  392     (en_r2_picard_pilot3_v7.log   line "EN-R2-PIL q= 13  N_q = 392  good fibres: 12  bad degree-1 fibres: 2")
#   N_169  = 31384    (en_r2_picard_pilot3_v7.log   line "EN-R2-PIL q= 169  N_q = 31384  good fibres: 160  bad degree-1 fibres: 10")
#   N_2197 = 4865096  (en_r2_picard_pilot3_n3_13.log line "EN-R2-PIL q= 2197  N_q = 4865096  good: 2196  bad deg-1: 2")
# and the 18 F_13-rational algebraic classes: zero section, fibre, 2 x 7 components of the split I_8 fibres at x = +-i (i = 5 in F_13,
# split flags true: en_r4_p13_good_reduction), T = (i, -2 l1 (1+x^2)) (F_13-rational since i in F_13), and S_a with a^2 = -11/15 = 1 in F_13 (a = +-1,
# so S_a is F_13-rational; en_r3_contact_identity: a^2 = 1 mod 13). Their intersection form is the char-0 lattice (reduction preserves it,
# en_r4_shioda_exact: Gram(T, S_a) = [[1,1],[1,2]] on the section part), so they span a rank-18 sublattice of NS(X_F13bar) fixed by Frobenius.
p = 13; N = [392, 31384, 4865096]
R.<T> = ZZ[]
print("EN-R4-P13 inputs p=", p, " N=", N)
# (A) known-18 method: 18 eigenvalues equal to p^k on H^2 (rank 22), the remaining four have power sums s_k = N_k - 1 - p^{2k} - 18 p^k
s = [N[k-1] - 1 - p^(2*k) - 18*p^k for k in [1,2,3]]
e1 = s[0]; e2 = (e1*s[0] - s[1])/2; e3 = (e2*s[0] - e1*s[1] + s[2])/3
# the remaining factor q(T) = T^4 - e1 T^3 + e2 T^2 - e3 T + e4 must satisfy the functional equation with sign eps: e4 = eps p^4, e3 = eps p^2 e1
print("EN-R4-P13 known-18 power sums s=", s, " e1=", e1, " e2=", e2, " e3=", e3)
eps_ok = [eps for eps in [1,-1] if e3 == eps*p^2*e1]
print("EN-R4-P13 functional-equation sign consistent with N_3: eps in", eps_ok, " (predicate: exactly one sign)")
assert len(eps_ok) == 1
eps = eps_ok[0]
q = T^4 - e1*T^3 + e2*T^2 - e3*T + eps*p^4
print("EN-R4-P13 quartic q(T) =", q, " integral coefficients:", all(c in ZZ for c in q.list()))
# (B) forced-root method of r3 (17 rational classes + one forced root e p): must give the same quartic for e = +1 and be inconsistent for e = -1 (item 64)
for e in [1,-1]:
    s17 = [N[k-1] - 1 - p^(2*k) - 17*p^k - e^k*p^k for k in [1,2,3]]
    f1 = s17[0]; f2 = (f1*s17[0] - s17[1])/2; f3 = (f2*s17[0] - f1*s17[1] + s17[2])/3
    print("EN-R4-P13 forced-root method e=", e, " reciprocity e3 == p^2 e1:", f3 == p^2*f1, " quartic equals known-18 quartic:", (T^4 - f1*T^3 + f2*T^2 - f3*T + p^4 == q))
# (C) exact predicates
print("EN-R4-P13 predicate reciprocal (q(T) = T^4 q(p^2/T)/p^4):", q == R(T^4 * q(p^2/T) / p^4))
print("EN-R4-P13 predicate irreducible over Q:", q.is_irreducible())
print("EN-R4-P13 predicate Weil polynomial (exact, Sage is_weil_polynomial):", q.is_weil_polynomial())
# no root of the form p * (root of unity): such a root would make q (irreducible, degree 4) equal to p^4 Phi_n(T/p) with phi(n) = 4, n in {5, 8, 10, 12},
# or a root p*zeta with phi(n) < 4 would give a factor of degree < 4 (excluded by irreducibility); check the four candidates exactly
cyc = [n for n in [5,8,10,12] if q == R(p^4 * cyclotomic_polynomial(n)(T/p))]
print("EN-R4-P13 predicate no root p*zeta (q != p^4 Phi_n(T/p), n in {5,8,10,12}; degree < 4 excluded by irreducibility):", cyc == [])
qn = q(p*T)/p^4
print("EN-R4-P13 normalised factor q(pT)/p^4 =", qn, " (reviewer's u^4 + 12/13 u^3 + 14/13 u^2 + 12/13 u + 1)")
# (D) conclusion: number of Frobenius eigenvalues on H^2 of the form p * (root of unity) = 18 + 0
rho_F13bar = 18 + (4 - 0 if cyc != [] else 0)
print("EN-R4-P13 eigenvalues of Frob on H^2 of the form p*zeta: 18 (the known classes) + 0 (from q) =", rho_F13bar,
      " => rho(X_F13bar) = 18 under the Tate conjecture for K3 surfaces over finite fields (Charles 2013 / Madapusi Pera 2015, p = 13 >= 5)")
print("EN-R4-P13 VERDICT: rho(X_(1,3,7), F13bar) = 18 (Tate) and hence rho(X_(1,3,7), Qbar) <= 18 given good reduction (en_r4_p13_good_reduction):",
      len(eps_ok) == 1 and q.is_irreducible() and q.is_weil_polynomial() and cyc == [] and all(c in ZZ for c in q.list()))
