R.<l0,l1,l2,c,x0,t> = PolynomialRing(QQ)
def IJ(l0,l1,l2):
    Pq = l0*x0*(1+t^2) + l1*t*(1+x0^2); Qb = l2*(1+x0^2)*(1+t^2)
    q = (Qb+2*Pq)*(Qb-2*Pq)
    a,b,cc,d,e = [q.coefficient({t:k}) for k in (4,3,2,1,0)]
    I = 12*a*e - 3*b*d + cc^2
    J = 72*a*cc*e + 9*b*cc*d - 27*a*d^2 - 27*b^2*e - 2*cc^3
    return I,J
I,J = IJ(l0,l1,l2); Ic,Jc = IJ(c*l0,c*l1,c*l2)
print("I(c l) == c^4 I(l):", Ic == c^4*I, " J(c l) == c^6 J(l):", Jc == c^6*J)
print("I homogeneous deg in lambda:", I.degree(l0)+0, "total lambda-degree check:", all(m.degree(l0)+m.degree(l1)+m.degree(l2)==4 for m in I.monomials()), all(m.degree(l0)+m.degree(l1)+m.degree(l2)==6 for m in J.monomials()))
