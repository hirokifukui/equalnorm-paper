#!/usr/bin/env python3
# en_r14_p13_checker.py -- v2, r15 (2026-08-27; v1 = r14, kept in exploration/r15_p13/). Independent small checker for the residual Frobenius quartic at p = 13 (GPT R13 Q46 priority A, items 45-49).
# v2 (GPT R14 sec 8, items 11-19): the quadratic-factor search is an exact finite enumeration over the divisor pairs (b, d) of 13^4 (no search range), with the b = d case treated
# separately; the VERDICT line no longer says 'under Tate' (the upper bound is the cycle-class / Frobenius-eigenvalue bound of van Luijk 2004 Cor. 6.3, no Tate conjecture);
# two planted reducible reciprocal quartics (one per branch) are added as negative controls.
# v1 first run: the Phi_n comparison used p^(4-i) instead of p^i and the planted-cyclotomic control caught it (Phi hits [] instead of [5]); fixed before this log.
# Pure Python 3 standard library (fractions, itertools): no Sage, no Magma, no numerics.  Second leg of the exact predicates of en_r4_p13_upper_cert.
# Inputs (provenance, not recomputed here): N_1 = 392, N_2 = 31384, N_3 = 4865096 = #X_(1,3,7)(F_13^k) [MCx2 en_r2_picard_pilot3 + en_r5_f13_second_leg],
# and the 18 known F_13-rational algebraic classes (eigenvalue 13 each) [en_r4_p13_upper_cert README].  Anchor prefix EN-R14-P13C.
from fractions import Fraction as Fr
from itertools import product
p = 13; N = [392, 31384, 4865096]; known = 18
# power sums of the 4 residual eigenvalues: Tr(Frob^k | H^2) = N_k - 1 - p^{2k}; minus known*p^k
s = [N[k-1] - 1 - p**(2*k) - known * p**k for k in (1, 2, 3)]
# Newton: e1 = s1; e2 = (e1 s1 - s2)/2; e3 = (e2 s1 - e1 s2 + s3)/3
e1 = Fr(s[0]); e2 = (e1*s[0] - s[1]) / 2; e3 = (e2*s[0] - e1*s[1] + s[2]) / 3
print("EN-R14-P13C inputs p=%d N=%s known=%d ; power sums s=%s ; Newton e1=%s e2=%s e3=%s  == (-12, 182, -2028): %s" %
      (p, N, known, s, e1, e2, e3, (e1, e2, e3) == (-12, 182, -2028)))
integral = all(x.denominator == 1 for x in (e1, e2, e3))
print("EN-R14-P13C e1,e2,e3 integral  == True: %s" % integral)
# functional-equation sign: for a degree-4 factor of the weight-2 Frobenius polynomial with e4 = eps*p^4, reciprocity forces e3 = eps*p^2*e1.
signs = [eps for eps in (1, -1) if e3 == eps * p**2 * e1]
print("EN-R14-P13C functional-equation signs consistent with (e1,e3): %s  == exactly [1]: %s" % (signs, signs == [1]))
eps = 1; e4 = eps * p**4
# q(T) = T^4 - e1 T^3 + e2 T^2 - e3 T + e4, coefficients high to low
q = [1, -int(e1), int(e2), -int(e3), e4]
print("EN-R14-P13C quartic q(T) coefficients (T^4..T^0) = %s  == [1, 12, 182, 2028, 28561]: %s" % (q, q == [1, 12, 182, 2028, 28561]))
# reciprocity: T^4 q(p^2/T) / p^4 == q(T)  <=>  a_{4-i} = p^{2(2-i)} a_i
recip = all(Fr(q[4-i]) == Fr(p)**(2*(2-i)) * q[i] for i in range(5))
print("EN-R14-P13C reciprocal (T^4 q(p^2/T)/p^4 = q(T))  == True: %s" % recip)
def qval(T): return sum(Fr(c) * Fr(T)**(4-i) for i, c in enumerate(q))
# irreducibility over Q (Gauss: over Z). No linear factor: rational roots divide 28561 = 13^4.
lin = [r for r in [sgn * p**k for sgn in (1, -1) for k in range(5)] if qval(r) == 0]
# no quadratic factor (T^2 + a T + b)(T^2 + c T + d) with b d = 28561, a + c = 12, ac + b + d = 182, ad + bc = 2028
# Exact finite enumeration (v2): b runs over the 10 integer divisors +-13^k of 13^4, d = 13^4/b; the T-coefficient identity a d + b c = 2028 with c = 12 - a reads
# a (d - b) + 12 b = 2028, so for d != b the only candidate is a = (2028 - 12 b)/(d - b) (must be an integer), and for d = b it forces 12 b = 2028, i.e. b = 169, after which
# a + c = 12, a c = 182 - 2 b, so a, c are the integer roots (if any) of z^2 - 12 z + (182 - 2 b). No search bound is used.
def quad_factors(qq):
    e4q = qq[4]; t3, t2, t1 = qq[1], qq[2], qq[3]
    out = []
    for b in [sgn * p**k for sgn in (1, -1) for k in range(5)]:
        d = Fr(e4q, b)
        if d.denominator != 1: continue
        d = int(d)
        if d != b:
            a = Fr(t1 - t3 * b, d - b)
            if a.denominator != 1: continue
            a = int(a); c = t3 - a
            if a*c + b + d == t2 and a*d + b*c == t1: out.append((a, b, c, d))
        else:
            if t3 * b != t1: continue
            m = t2 - 2*b   # a c = m, a + c = t3
            D = t3*t3 - 4*m
            if D < 0: continue
            r = int(round(D ** 0.5))
            while r*r > D: r -= 1
            while (r+1)*(r+1) <= D: r += 1
            if r*r != D or (t3 - r) % 2: continue
            a = (t3 - r)//2; c = t3 - a
            if a*c + b + d == t2 and a*d + b*c == t1: out.append((a, b, c, d))
    return out
divisor_pairs = [(b, int(Fr(e4, b))) for b in [sgn * p**k for sgn in (1, -1) for k in range(5)]]
quad = quad_factors(q)
print("EN-R14-P13C exact enumeration: divisor pairs (b,d) of 13^4 = %s (%d pairs); b=d branch needs 12 b = 2028 i.e. b = 169 with a c = 182 - 338 = -156, disc 12^2 + 4*156 = 768 not a square; d!=b branch a = (2028 - 12 b)/(d - b) integral for no pair  == 10 pairs, no factor: %s" % (divisor_pairs, len(divisor_pairs), len(divisor_pairs) == 10 and quad == []))
print("EN-R14-P13C rational roots %s, integral quadratic factorisations %s ; irreducible over Q  == True: %s" % (lin, quad, not lin and not quad))
# Weil (exact): q(T) = T^2 P(T + p^2/T) with P(u) = u^2 + q1 u + (q2 - 2 p^2); all roots of q have |alpha| = p iff P has two real roots in [-2p, 2p]
q1, q2 = q[1], q[2]; c0 = q2 - 2*p**2
def P(u): return Fr(u)**2 + q1*Fr(u) + c0
disc = q1*q1 - 4*c0; vtx = Fr(-q1, 2)
weil = (disc > 0) and (P(2*p) >= 0) and (P(-2*p) >= 0) and (-2*p < vtx < 2*p) and (P(vtx) < 0)
print("EN-R14-P13C Weil check via P(u) = u^2 + %d u + %d: disc=%d>0, P(26)=%s>=0, P(-26)=%s>=0, vertex %s in (-26,26), P(vertex)=%s<0  == True: %s" %
      (q1, c0, disc, P(2*p), P(-2*p), vtx, P(vtx), weil))
# no root of the form p*zeta (zeta a root of unity): if q irreducible had such a root, q(pT)/p^4 would be the minimal polynomial Phi_n(T) of zeta, monic in Z[T].
scaled = [Fr(c) * Fr(p)**(4-i) / Fr(p)**4 for i, c in enumerate(q)]   # q(pT)/p^4 coefficients
scaled_integral = all(x.denominator == 1 for x in scaled)
print("EN-R14-P13C q(pT)/p^4 = %s ; integral  == False (hence no root p*zeta, given irreducibility): %s" % ([str(x) for x in scaled], not scaled_integral))
# explicit comparison with the degree-4 cyclotomic polynomials Phi_5, Phi_8, Phi_10, Phi_12
Phi = {5: [1, 1, 1, 1, 1], 8: [1, 0, 0, 0, 1], 10: [1, -1, 1, -1, 1], 12: [1, 0, -1, 0, 1]}
hits = [n for n, ph in Phi.items() if all(Fr(ph[i]) * Fr(p)**i == q[i] for i in range(5))]   # coefficient of T^{4-i} in p^4 Phi_n(T/p) is ph[i] p^i
print("EN-R14-P13C q == p^4 Phi_n(T/p) for n in %s ; none  == True: %s" % (hits, hits == []))
print("EN-R14-P13C VERDICT residual quartic has no root of the form 13*zeta; together with the 18 exhibited algebraic classes this gives geometric Picard number 18 at p = 13 by the Frobenius-eigenvalue (cycle-class) bound, no Tate conjecture  (all predicates above true): %s" %
      (integral and signs == [1] and q == [1, 12, 182, 2028, 28561] and recip and not lin and not quad and weil and not scaled_integral and hits == []))
# NEGCTRL 1: planted wrong N_3 (off by one) -> no consistent sign
Nb = [392, 31384, 4865096 + 1]
sb = [Nb[k-1] - 1 - p**(2*k) - known * p**k for k in (1, 2, 3)]
f1 = Fr(sb[0]); f2 = (f1*sb[0] - sb[1]) / 2; f3 = (f2*sb[0] - f1*sb[1] + sb[2]) / 3
sb_signs = [eps for eps in (1, -1) if f3 == eps * p**2 * f1]
print("EN-R14-P13C NEGCTRL planted N_3+1: e3=%s, consistent signs %s  == [] (detected): %s" % (f3, sb_signs, sb_signs == []))
# NEGCTRL 2: planted cyclotomic quartic p^4 Phi_5(T/p) = T^4 + 13 T^3 + 169 T^2 + 2197 T + 28561 -> scaled integral, hits [5]
qc = [1, 13, 169, 2197, 28561]
sc = [Fr(c) * Fr(p)**(4-i) / Fr(p)**4 for i, c in enumerate(qc)]
hc = [n for n, ph in Phi.items() if all(Fr(ph[i]) * Fr(p)**i == qc[i] for i in range(5))]
print("EN-R14-P13C NEGCTRL planted 13^4 Phi_5(T/13): scaled integral %s, Phi hits %s  == (True, [5]) (detected): %s" %
      (all(x.denominator == 1 for x in sc), hc, all(x.denominator == 1 for x in sc) and hc == [5]))
# NEGCTRL 3: planted non-Weil reciprocal quartic T^4 + 40 T^3 + 500 T^2 + 6760 T + 28561 (q1 = 40 > 2*2p): P has a root outside [-26,26]
q1b, q2b = 40, 500; c0b = q2b - 2*p**2
def Pb(u): return Fr(u)**2 + q1b*Fr(u) + c0b
vb = Fr(-q1b, 2); wb = (q1b*q1b - 4*c0b > 0) and (Pb(26) >= 0) and (Pb(-26) >= 0) and (-26 < vb < 26) and (Pb(vb) < 0)
print("EN-R14-P13C NEGCTRL planted non-Weil quartic: Weil predicate %s  == False (detected): %s" % (wb, wb == False))
# NEGCTRL 4 (v2): planted reducible reciprocal quartic (T^2 + 5T + 169)(T^2 + 7T + 169) = T^4 + 12T^3 + 373T^2 + 2028T + 28561 -> the b = d = 169 branch must find (5,169,7,169)
qr1 = [1, 12, 373, 2028, 28561]; fr1 = quad_factors(qr1)
print("EN-R14-P13C NEGCTRL planted (T^2+5T+169)(T^2+7T+169): factors found %s  == [(5, 169, 7, 169)] (detected): %s" % (fr1, fr1 == [(5, 169, 7, 169)]))
# NEGCTRL 5 (v2): planted reducible reciprocal quartic (T^2 - T - 13)(T^2 + 13T - 2197) = T^4 + 12T^3 - 2223T^2 + 2028T + 28561 -> the d != b branch must find (-1,-13,13,-2197)
qr2 = [1, 12, -2223, 2028, 28561]; fr2 = quad_factors(qr2)
print("EN-R14-P13C NEGCTRL planted (T^2-T-13)(T^2+13T-2197): factors found %s (the two orderings of one factorisation)  == {(-1,-13,13,-2197), (13,-2197,-1,-13)} (detected): %s" % (fr2, set(fr2) == {(-1, -13, 13, -2197), (13, -2197, -1, -13)}))
print("EN-R14-P13C DONE")
