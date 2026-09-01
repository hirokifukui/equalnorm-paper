import sys; sys.stdout.reconfigure(line_buffering=True)
# en_r5_f13_shioda_sage.sage -- Sage leg over F_13(x) (GPT R4 items 26-38): the from-scratch Shioda implementation of en_r4_shioda_sage.sage
# with the constant field K = F_13 (i = 5, a = 1 resp. 12, a^2 = -11/15 = 1 mod 13). Original header follows.
# en_r4_shioda_sage.sage -- second (Sage) leg of en_r4_shioda_exact: EXACT Shioda heights on the elliptic K3 surface X_lambda -> P^1_x,
# implemented from scratch (no Magma data used): quartic -> Weierstrass by the classical completion of the square (t = t0 + 1/s), explicit map,
# global integral model minimal at every place of P^1 (finite places = irreducible factors of Delta over K[x]; place at infinity via x = 1/u),
# then  hat-h(P) = 2 chi + 2 (P.O) - sum_v contr_v(P),  chi = deg(Delta_min)/12,  P.O = sum_v max(0, -v(X_P))/2 (model minimal at v),
# contr_v(P) = m(n-m)/n at an I_n fibre if P reduces to the node, with m = min(v(2Y + a1 X + a3), n/2)  (Silverman, Computing heights, Thm 5.2;
# = the component index of the Neron model), 0 if P reduces to a smooth point. Pairing <P,Q> = (h(P+Q) - h(P) - h(Q))/2.
# Controls inside the script: parallelogram law h(P+Q) + h(P-Q) = 2h(P) + 2h(Q); Kodaira shape from the factorisation of Delta_min;
# torsion sections must get height 0 (pair: T; wall: S_0 - T). Anchor EN-R5-F13-SG (predicate lines).
y = polygen(QQ,'y')
from sage.schemes.elliptic_curves.constructor import EllipticCurve_from_cubic

def val(f, p):
    """valuation of f in K(x) at the irreducible p in K[x]."""
    if f == 0: return +Infinity
    num, den = f.numerator(), f.denominator()
    def v(g):
        k = 0
        while True:
            q, r = g.quo_rem(p)
            if r != 0: return k
            g = q; k += 1
    return v(num) - v(den)

def run(lam, apol, label):
    l0,l1,l2 = lam
    K = GF(13); i = K(5); a = K(apol)
    assert i^2 == K(-1) and a^2 == K(-11)/K(15), "F_13 data"
    Kx = PolynomialRing(K,'x'); x = Kx.gen(); F = Kx.fraction_field()
    R = PolynomialRing(F,'t'); t = R.gen()
    P = l0*x*(1+t^2) + l1*t*(1+x^2); Qb = l2*(1+x^2)*(1+t^2)
    q = (Qb+2*P)*(Qb-2*P)
    zO = F(2*l1*(1+x^2))
    if apol == 0:
        tS = F(1/x); zS = F((x^2+1)*(l0+l1)*(x^2-1)/x^2)
    else:
        tS = F((a*x+1)/(x-a)); H = (a^2*(l0-l1)+l0+l1)*(x^2-1) - 4*a*l1*x; zS = F((x^2+1)*H/(x-a)^2)
    print("EN-R5-F13-SG", label, "lam=", lam, " a^2=", a^2, " S on curve:", q(tS) == zS^2, " O,T on curve:", q(i) == zO^2)
    # quartic -> Weierstrass by hand (no factorisation needed): t = t0 + 1/s, Y = s^2 z, so Y^2 = g(s) = A^2 s^4 + B s^3 + C s^2 + D s + Ecoef
    # with A = -zO (the branch Y ~ -A s^2 = +zO s^2, i.e. O = (i, +zO), goes to the point at infinity = origin). Write Y = A s^2 + (B/2A) s + w;
    # then alpha(w) s^2 + beta(w) s + gamma(w) = 0 with alpha = 2A w + B^2/(4A^2) - C, beta = (B/A) w - D, gamma = w^2 - Ecoef, and
    # v^2 = beta^2 - 4 alpha gamma is a cubic in w: (w, v) with v = 2 alpha s + beta. Weierstrass: W = c3 w, V = c3 v (c3 = leading coeff).
    t0 = F(i)
    # g(s) = s^4 q(t0 + 1/s): compute via the reversed polynomial of q(t0 + T) in T
    qT = q(t + t0); cq = qT.list() + [F(0)]*(5 - len(qT.list()))      # q(t0+T) = sum cq[k] T^k, so s^4 q(t0+1/s) = sum cq[k] s^{4-k}
    A2c, Bc, Cc, Dc, Ec = cq[0], cq[1], cq[2], cq[3], cq[4]      # g(s) = A2c s^4 + Bc s^3 + Cc s^2 + Dc s + Ec, A2c = q(t0) = zO^2
    assert A2c == zO^2
    A = -zO
    Rw = PolynomialRing(F,'w'); w_ = Rw.gen()
    alpha = 2*A*w_ + Bc^2/(4*A^2) - Cc; beta = (Bc/A)*w_ - Dc; gamma = w_^2 - Ec
    cub = beta^2 - 4*alpha*gamma
    assert cub.degree() == 3
    c3, c2, c1, c0 = cub[3], cub[2], cub[1], cub[0]
    E0 = EllipticCurve(F, [0, c2, 0, c1*c3, c0*c3^2])         # V^2 = W^3 + c2 W^2 + c1 c3 W + c0 c3^2, W = c3 w, V = c3 v
    def to_E(tpt, zpt):
        if tpt == t0:
            assert zpt == zO or zpt == -zO
            if zpt == zO: return E0(0)
            # T = (t0, -zO) is the branch Y ~ +A s^2 + (B/2A) s + wT + kappa/s + ..., wT = C/(2A) - B^2/(8A^3), kappa = D/(2A) - BC/(4A^3) + B^3/(16A^5);
            # alpha(wT) = 0 and v = lim (2 alpha s + beta) = 4 A kappa + beta(wT) = -beta(wT)  (expansion of sqrt(g), checked below by the involution test)
            wT = Cc/(2*A) - Bc^2/(8*A^3); assert alpha(wT) == 0
            return E0(c3*wT, -c3*beta(wT))
        sv = 1/(tpt - t0); Yv = sv^2*zpt; assert Yv^2 == A^2*sv^4 + Bc*sv^3 + Cc*sv^2 + Dc*sv + Ec
        wv = Yv - A*sv^2 - (Bc/(2*A))*sv; vv = 2*alpha(wv)*sv + beta(wv)
        assert vv^2 == cub(wv)
        return E0(c3*wv, c3*vv)
    Tq = to_E(t0, -zO); Sq = to_E(tS, zS)
    assert to_E(t0, zO) == E0(0)
    # involution test (fixes the sign of T independently of the expansion): iota: (t,z) -> (t,-z) is P -> T - P on the group, so iota(S) = T - S
    assert to_E(tS, -zS) == Tq - Sq, "sign of T"
    print("EN-R5-F13-SG", label, " involution test iota(S) == T - S:", to_E(tS, -zS) == Tq - Sq)
    # ---- integral model over K[x], then minimal at every finite place
    ai = list(E0.a_invariants())
    D = lcm([Kx(ainv.denominator()) for ainv in ai])
    E = E0.scale_curve(F(D)); Tq = E(Tq[0]*D^2, Tq[1]*D^3); Sq = E(Sq[0]*D^2, Sq[1]*D^3)
    ai = [Kx(ainv) for ainv in E.a_invariants()]; assert all(F(v)==w for v,w in zip(ai,E.a_invariants()))
    Delta = Kx(E.discriminant()); c4 = Kx(E.c4()); c6 = Kx(E.c6())
    for p, mult in Delta.factor():
        while val(F(Delta),p) >= 12 and val(F(c4),p) >= 4 and val(F(c6),p) >= 6:
            u = F(1/p)
            E = E.scale_curve(u); Tq = E(Tq[0]*u^2, Tq[1]*u^3); Sq = E(Sq[0]*u^2, Sq[1]*u^3)
            Delta = Kx(E.discriminant()); c4 = Kx(E.c4()); c6 = Kx(E.c6())
    ai = [F(v) for v in E.a_invariants()]
    # ---- place at infinity: x = 1/u, a_i -> u^{i k} a_i(1/u) with k = smallest integer making all integral, then minimise at u = 0
    Ku = PolynomialRing(K,'u'); u = Ku.gen(); Fu = Ku.fraction_field()
    k = max(ceil(Kx(ainv).degree()/idx) for ainv, idx in zip(ai, [1,2,3,4,6]) if ainv != 0)
    def inf_model(k):
        aiu = [Fu(Kx(ainv).reverse(idx*k)) if ainv != 0 else Fu(0) for ainv, idx in zip(ai,[1,2,3,4,6])]   # x^{ik} a_i(1/x) as poly in u
        # careful: reverse(n) of a_i gives u^n a_i(1/u) when n >= deg; only valid if n = i*k >= deg(a_i)
        return EllipticCurve(Fu, aiu)
    Einf = inf_model(k)
    def vu(f): return val(Fu(f), u)
    while vu(Einf.discriminant()) >= 12 and vu(Einf.c4()) >= 4 and vu(Einf.c6()) >= 6:
        k -= 1; Einf = inf_model(k)
    vDinf = vu(Einf.discriminant())
    # points in the infinity chart: X_u = u^{2k} X(1/u), Y_u = u^{3k} Y(1/u) (computed inside height())
    # ---- Kodaira data (multiplicative everywhere: v(c4) = 0 at every bad place is asserted)
    bad = [(p, val(F(Delta),p)) for p,_ in Delta.factor()]
    for p,n in bad: assert val(F(c4),p) == 0, ("additive fibre at", p)
    if vDinf > 0: assert vu(Einf.c4()) == 0
    degDmin = sum(n*p.degree() for p,n in bad) + vDinf
    chi = degDmin/12
    shape = sorted([n for p,n in bad for _ in range(p.degree())] + ([vDinf] if vDinf>0 else []), reverse=True)
    I8 = [p for p,n in bad if n == 8]
    print("EN-R5-F13-SG", label, " I8 places are exactly {x - i, x + i}:", sorted(I8, key=str) == sorted([x - i, x + i], key=str) and len(I8) == 2)
    print("EN-R5-F13-SG", label, " deg(Delta_min)=", degDmin, " chi=", chi, " I_n list=", shape, " I8 places:", [str(p) for p,n in bad if n==8], " v_inf(Delta)=", vDinf)
    assert chi == 2
    # ---- local contribution at a finite place
    def local(Pt, p, n, ainv):
        a1,a2,a3,a4,a6 = ainv
        X0, Y0 = Pt[0], Pt[1]
        vX = val(X0, p)
        if vX < 0:
            assert vX % 2 == 0, ("odd pole order at", p, vX)
            return (-vX/2, 0, 0)       # (P.O local, contr, component index m)
        # reduces to a finite point; singular iff both partials vanish mod p (and the point is on the curve)
        Fx = 3*X0^2 + 2*a2*X0 + a4 - a1*Y0
        Fy = 2*Y0 + a1*X0 + a3
        if val(Fx,p) <= 0 or val(Fy,p) <= 0:
            return (0, 0, 0)
        assert n >= 2, ("section through the node of an I_1 fibre: model not minimal/regular at", p)
        m = min(val(Fy,p), n/2)
        return (0, m*(n-m)/n, m)
    def height(Pt, name):
        # P.O over the finite places: the model is minimal at every finite place, so the pole divisor of X_P is a square: P.O_fin = deg(den X_P)/2
        # (poles at GOOD places count too -- the section meets O at a smooth fibre there); local() below only adds the singular-fibre corrections.
        denX = Kx(Pt[0].denominator())
        assert all(e % 2 == 0 for _, e in denX.factor()), ("odd pole order in X_P", denX)
        PO = denX.degree()/2; contr = 0; comps = []
        for p,n in bad:
            po, cn, m = local(Pt, p, n, ai)
            contr += cn*p.degree()
            if cn != 0: comps.append((str(p), n, "m=%s" % m, cn))
        # infinity
        Xu = Fu(Kx(Pt[0].numerator()).reverse()) / Fu(Kx(Pt[0].denominator()).reverse()) * u^(Kx(Pt[0].denominator()).degree() - Kx(Pt[0].numerator()).degree())
        Yu = Fu(Kx(Pt[1].numerator()).reverse()) / Fu(Kx(Pt[1].denominator()).reverse()) * u^(Kx(Pt[1].denominator()).degree() - Kx(Pt[1].numerator()).degree())
        # X(1/u) = Xu ; scaled coordinates in the u-model with exponent k: u^{2k} X(1/u), u^{3k} Y(1/u)
        Ptu = (u^(2*k)*Xu, u^(3*k)*Yu)
        assert Einf.is_on_curve(Ptu[0], Ptu[1]) if hasattr(Einf,'is_on_curve') else True
        po, cn, m = local(Ptu, u, vDinf, [Fu(v) for v in Einf.a_invariants()]) if vDinf > 0 else ((-val(Ptu[0],u)/2 if val(Ptu[0],u) < 0 else 0), 0, 0)
        PO += po; contr += cn                     # po = pole order/2 of X at u = 0 (P.O at infinity), cn = correction if I_n at infinity
        if cn != 0: comps.append(("u=0", vDinf, "m=%s" % m, cn))
        h = 2*chi + 2*PO - contr
        print("EN-R5-F13-SG", label, " ", name, ": P.O=", PO, " sum contr=", contr, " contributions=", comps, " hat-h=", h)
        return h
    hT = height(Tq, "T"); hS = height(Sq, "S"); hSpT = height(Sq+Tq, "S+T"); hSmT = height(Sq-Tq, "S-T")
    pair = (hSpT - hT - hS)/2
    print("EN-R5-F13-SG", label, " parallelogram h(S+T)+h(S-T) == 2h(S)+2h(T):", hSpT + hSmT == 2*hS + 2*hT)
    print("EN-R5-F13-SG", label, " hat-h(T)=", hT, " hat-h(S)=", hS, " <T,S>=", pair, " det Gram(T,S)=", hT*hS - pair^2, " <T,S-T>=", pair - hT, " hat-h(S-T)=", hSmT)
    print("EN-R5-F13-SG", label, " independent (det != 0):", hT*hS - pair^2 != 0)

run((1,3,7), 1, "F13a1")
run((1,3,7), 12, "F13a12")
print("EN-R5-F13-SG DONE")
