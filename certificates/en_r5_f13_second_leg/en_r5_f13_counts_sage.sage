# en_r5_f13_counts_sage.sage -- SECOND LEG (Sage 10.8, logos; GPT R4 items 26-38) for the point counts N_13, N_169, N_2197 of en_r2_picard_pilot3
# (Magma): N_q = sum over x in P^1(F_q) of #(fibre of the Kodaira-Neron model of J_(1,3,7) over F_13(x))(F_q), computed from scratch:
#   Weierstrass model Y^2 = X^3 + A4(x) X + A6(x) over F_13[x] (A4 = -27 I, A6 = -27 J, I, J the invariants of the quartic in t);
#   good fibre x = a: #E_a(F_q) by Sage's cardinality(); multiplicative fibre with v_a(Delta) = n and v_a(c4) = 0 (I_n): n q if split
#   (-c6(a) a nonzero square in F_q), q + 2 (n odd) / 2q + 2 (n even) if non-split; the fibre at x = infinity via the w = 1/x chart (weights 4, 6).
#   Consistency controls: the multiplicative places are exactly x = +-i (n = 8) and the eight roots of the residual (n = 1); no additive place.
# Anchor EN-R5-F13-CNT (predicate lines). Compare: Magma en_r2_picard_pilot3 N_13 = 392, N_169 = 31384, N_2197 = 4865096.
import sys; sys.stdout.reconfigure(line_buffering=True)
print("EN-R5-F13-CNT START")
p = 13
Fp = GF(p); Rx = PolynomialRing(Fp, 'x'); x = Rx.gen(); Rt = PolynomialRing(Rx, 't'); t = Rt.gen()
l0, l1, l2 = Fp(1), Fp(3), Fp(7)
P = l0*x*(1+t^2) + l1*t*(1+x^2); Qb = l2*(1+x^2)*(1+t^2)
q = (Qb+2*P)*(Qb-2*P)
a, b, c, d, e = [q[j] for j in [4,3,2,1,0]]
I = 12*a*e - 3*b*d + c^2; J = 72*a*c*e + 9*b*c*d - 27*a*d^2 - 27*b^2*e - 2*c^3
A4 = -27*I; A6 = -27*J
Delta = -16*(4*A4^3 + 27*A6^2); c4 = -48*A4; c6 = -864*A6
print("EN-R5-F13-CNT deg I, J, Delta over F_13:", I.degree(), J.degree(), Delta.degree())
fac = Delta.factor()
print("EN-R5-F13-CNT Delta factorisation over F_13[x]:", [(str(g), n) for g, n in fac])
bad = {}
for g, n in fac:
    bad[g] = n
mult_ok = all(c4 % g != 0 for g in bad)
print("EN-R5-F13-CNT every bad finite place is multiplicative (c4 nonzero there):", mult_ok, " I8 places: x = +-i i.e. x+8, x+5:", sorted(str(g) for g, n in fac if n == 8) == ['x + 5', 'x + 8'], " sum of I1 degrees = 8:", sum(g.degree() for g, n in fac if n == 1) == 8)
# chart at infinity: A4inf(w) = w^8 A4(1/w), A6inf(w) = w^12 A6(1/w)
# w^8 A4(1/w): reverse the coefficient list and pad with LOW-order zeros when deg A4 < 8 (over F_13 deg A4 = 6: the leading coefficient
# 432(l1^4 - l1^2 l2^2 + l2^4) = 432*2041 = 432*13*157 vanishes mod 13). v1 of this script padded at the high end (w^6 A4(1/w)), giving a wrong
# fibre at infinity (9 instead of 16 at q = 13) -- caught by the disagreement with the Magma leg (N_13 385 vs 392); kept as en_r5_f13_counts_sage_v1_bug.*
A4inf = Rx([0]*(8 - A4.degree()) + list(reversed(A4.list()))); A6inf = Rx([0]*(12 - A6.degree()) + list(reversed(A6.list())))
assert A4inf == Rx([A4[8-k] if 8-k <= A4.degree() else 0 for k in range(9)]) and A6inf == Rx([A6[12-k] if 12-k <= A6.degree() else 0 for k in range(13)])
Dinf = -16*(4*A4inf(0)^3 + 27*A6inf(0)^2)
print("EN-R5-F13-CNT fibre at x = infinity good (Disc(w=0) nonzero):", Dinf != 0, " value", Dinf, " (stage01: 3 mod 13)", " A4inf(0), A6inf(0):", A4inf(0), A6inf(0))
results = {}
for k in [1, 2, 3]:
    Q = p^k; Fq = GF(Q, 'g'); N = 0; ngood = 0; nbad = 0; badlist = []
    for aa in Fq:
        D = Delta.change_ring(Fq)(aa)
        if D != 0:
            E = EllipticCurve(Fq, [0, 0, 0, A4.change_ring(Fq)(aa), A6.change_ring(Fq)(aa)])
            N += E.cardinality(); ngood += 1
        else:
            # multiplicative place: n = v_aa(Delta) computed over F_q
            Dq = Delta.change_ring(Fq); n = 0; lin = Dq.parent().gen() - aa
            while Dq % lin == 0: Dq = Dq // lin; n += 1
            assert c4.change_ring(Fq)(aa) != 0
            split = (-c6.change_ring(Fq)(aa)).is_square()
            fc = n*Q if split else (Q + 2 if n % 2 == 1 else 2*Q + 2)
            N += fc; nbad += 1; badlist.append((str(aa) if k == 1 else '.', n, split, fc))
    Einf = EllipticCurve(Fq, [0, 0, 0, A4inf.change_ring(Fq)(0), A6inf.change_ring(Fq)(0)])
    N += Einf.cardinality(); ngood += 1
    results[Q] = N
    print("EN-R5-F13-CNT q=", Q, " N_q =", N, " good fibres (incl. infinity):", ngood, " bad degree-1 places:", nbad, " bad fibres (a, n, split, count):", badlist if k <= 2 else "(%d places)" % nbad)
print("EN-R5-F13-CNT N_13, N_169, N_2197 =", results[13], results[169], results[2197], " == Magma en_r2_picard_pilot3 (392, 31384, 4865096):", (results[13], results[169], results[2197]) == (392, 31384, 4865096))
print("EN-R5-F13-CNT DONE")
