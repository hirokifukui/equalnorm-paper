# en_r19_k4_ordering.sage — root-ordering control for Theorem K4 (E-R19-3, GPT R18 items 53-54)
# Claim: in S = (Q[l0,l1,l2,ii]/(ii^2+1))[z]/(z^2-D), with s = l1^2+l2^2-l0^2 and D = wall product:
#   2 l1^2 (1 - alpha_plus)  = (l0^2+l1^2-l2^2) - z   [the -sqrt(D) display of m_lambda, common factor 3ii/(2l0)(x+ii)^2 removed]
#   2 l1^2 (1 - alpha_minus) = (l0^2+l1^2-l2^2) + z   [conjugate; the -sqrt(D) display FAILS for the minus root]
P0.<l0,l1,l2,ii> = PolynomialRing(QQ)
s  = l1^2 + l2^2 - l0^2
D  = (l0+l1+l2)*(l0+l1-l2)*(l0-l1+l2)*(l0-l1-l2)
print("FIDELITY disc q == wall product:", (s^2 - 4*l1^2*l2^2 - D).is_zero())
R.<z> = P0.quotient(ii^2+1)[]
S = R.quotient(z^2 - D); zz = S.gen()
lhsP = S((2*l1^2 - s)) - zz
lhsM = S((2*l1^2 - s)) + zz
rhsM = S((l0^2 + l1^2 - l2^2)) - zz
rhsP = S((l0^2 + l1^2 - l2^2)) + zz
print("P1 plus-root matches minus-z display:", (lhsP - rhsM).is_zero())
print("N1 minus-root vs minus-z display (must be False):", (lhsM - rhsM).is_zero())
print("N2 minus-root matches plus-z display (conjugate):", (lhsM - rhsP).is_zero())
d = (rhsM - rhsP).lift()
print("N3 displays differ off the walls (coefficient of z = -2):", d[0].is_zero() and (d[1].lift() == -2))
print("EN-R19-K4ORD SAGE ALL DONE")
