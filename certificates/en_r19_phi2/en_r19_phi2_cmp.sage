
K.<w0,w2> = PolynomialRing(QQ)
sage_f = [K(-w0^2 + 16*w2), K(w2^2 - 16*w0), K(16*w0*w2 - 1),
  K(-16*w0^4 + 48*w0^3*w2 - 48*w0^2*w2^2 + 16*w0*w2^3 + 48*w0^3 + 208*w0^2*w2 - 48*w0^2 + w2^2 + 16*w0),
  K(-16*w0^3*w2 + 48*w0^2*w2^2 - 48*w0*w2^3 + 16*w2^4 - 208*w0*w2^2 - 48*w2^3 - w0^2 + 48*w2^2 - 16*w2),
  K(w0^2*w2^2 + 16*w0^3 + 16*w2^3 - 48*w0^2 + 208*w0*w2 - 48*w2^2 + 48*w0 + 48*w2 - 16)]
magma_f = [K(w0 - w2^2/16), K(w0*w2 - QQ(1)/16), K(w0^2 - 16*w2),
  K(w0^3 + w0^2*w2^2/16 - 3*w0^2 + 13*w0*w2 + 3*w0 + w2^3 - 3*w2^2 + 3*w2 - 1),
  K(w0^3*w2 - 3*w0^2*w2^2 + w0^2/16 + 3*w0*w2^3 + 13*w0*w2^2 - w2^4 + 3*w2^3 - 3*w2^2 + w2),
  K(w0^4 - 3*w0^3*w2 - 3*w0^3 + 3*w0^2*w2^2 - 13*w0^2*w2 + 3*w0^2 - w0*w2^3 - w0 - w2^2/16)]
def prim(f):
    d = lcm([c.denominator() for c in f.coefficients()])
    f = f*d
    g = gcd([ZZ(c) for c in f.coefficients()])
    f = f/g
    if f.lc() < 0: f = -f
    return f
S = set(prim(f) for f in sage_f)
M = set(prim(f) for f in magma_f)
print("FACTOR SETS EQUAL (Sage leg == Magma leg, primitive normal form):", S == M)
print("EN-R19-PHI2-CMP DONE")
