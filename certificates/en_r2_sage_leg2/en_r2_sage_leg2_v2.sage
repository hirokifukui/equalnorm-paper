import sys; sys.stdout.reconfigure(line_buffering=True)
print("EN-R2 SAGE LEG2 V2 START (K69-K75, Z4)"); nfail=0
def chk(tag,c):
    global nfail; print(tag, "OK" if c else "FAIL"); nfail += 0 if c else 1
K=QuadraticField(-1,'i'); i=K.gen()
Fw=FractionField(PolynomialRing(QQ,'W0,W1')); W0,W1=Fw.gens()
# K69-K75 over polynomial rings
R4=PolynomialRing(QQ,'L0,L1,L2,X'); L0,L1,L2,X=R4.gens(); Rt=PolynomialRing(R4,'T'); T=Rt.gen()
Pq=L0*X*(1+T^2)+L1*T*(1+X^2); Qq=L2*(1+X^2)*(1+T^2); q=(Qq+2*Pq)*(Qq-2*Pq)
a0,a1_,a2_,a3,a4=q[4],q[3],q[2],q[1],q[0]
I=12*a0*a4-3*a1_*a3+a2_^2; J=72*a0*a2_*a4-27*a0*a3^2-27*a1_^2*a4+9*a1_*a2_*a3-2*a2_^3
res=[(L1+d*L2)*X^2+2*e*L0*X+(L1+d*L2) for e in [1,-1] for d in [1,-1]]
for k,r in enumerate(res):
    Rk=I.resultant(r,X); f=Rk.factor(); chk("SG-K69 Res_X(I,r%d)=%s supported on {l0,l1,l2}"%(k,f), all(p in [L0,L1,L2] for p,_ in f))
R4i=PolynomialRing(K,'M0,M1,M2,U'); M0,M1,M2,U=R4i.gens(); Rti=PolynomialRing(R4i,'V'); V=Rti.gen()
Pqi=M0*U*(1+V^2)+M1*V*(1+U^2); Qqi=M2*(1+U^2)*(1+V^2); qi=(Qqi+2*Pqi)*(Qqi-2*Pqi)
b0,b1,b2,b3,b4=qi[4],qi[3],qi[2],qi[1],qi[0]; Ii=12*b0*b4-3*b1*b3+b2^2
chk("SG-K70 I(i)=I(-i)=256 l0^4", Ii.subs({U:i})==256*M0^4 and Ii.subs({U:-i})==256*M0^4)
Rwx=PolynomialRing(Fw,'Y'); Y=Rwx.gen()
for e0 in [1,-1]:
    for e1 in [1,-1]:
        w2=e0*W0+e1*W1; Iw=Rwx([R4(c)(W0,W1,w2,0) if False else None for c in []]) if False else None
        Iw=sum(Rwx(I.coefficient({X:k})(W0,W1,w2,0))*Y^k for k in range(9))
        for e in [1,-1]:
            for d in [1,-1]:
                r=(W1+d*w2)*Y^2+2*e*W0*Y+(W1+d*w2)
                if r.discriminant()==0:
                    root=-e*W0/(W1+d*w2); chk("SG-K71 wall(%d,%d) (e,d)=(%d,%d) root=%s I(root)!=0"%(e0,e1,e,d,root), root in [Fw(1),Fw(-1)] and Iw(root)!=0)
for d in [1,-1]:
    Ip=sum(Rwx(I.coefficient({X:k})(W0,W1,-d*W1,0))*Y^k for k in range(9))
    chk("SG-K72 pair l2=%d*l1: I(0)=16 l1^4 and deg I=8"%(-d), Ip(0)==16*W1^4 and Ip.degree()==8)
RZ=PolynomialRing(R4,'Z'); Z=RZ.gen(); cub=Z^3-27*I*Z-27*J
lin=-((12*L1^2+12*L2^2)*X^4+(-48*L0^2+24*L1^2+24*L2^2)*X^2+12*L1^2+12*L2^2)
chk("SG-K73 cubic(lin)=0 (rational 2-torsion point)", cub(lin)==0)
quo,rem=cub.quo_rem(Z-lin); chk("SG-K73 exact division", rem==0)
dq=quo.discriminant(); pr=prod(res)
qq_,rr_=dq.quo_rem(pr); chk("SG-K75 disc(quadratic factor) = (square) * prod residual factors; cofactor=%s"%(qq_.factor() if rr_==0 else None), rr_==0 and qq_.is_square())
# pair Z4 consistency: specialisations (a,x0) over Q(i): ord(T-O)=4
def to_w(qq,base):
    Rt_=qq.parent(); F=Rt_.base_ring(); t0,s0=base; qt=qq(Rt_.gen()+t0); co=[qt[k] for k in range(5)]
    b,cc,d,e=co[1],co[2],co[3],co[4]; cp=cc-b^2/(4*s0^2); R3=PolynomialRing(F,'U,W,V'); U_,W_,V_=R3.gens()
    Fc=2*s0*U_^2*W_+(b/s0)*U_*W_*V_+W_^2*V_-cp*U_^2*V_-d*U_*V_^2-e*V_^3
    from sage.schemes.elliptic_curves.constructor import EllipticCurve_from_cubic
    phi=EllipticCurve_from_cubic(Fc,[1,0,0],morphism=True); E=phi.codomain()
    def mp(pt):
        tt,y=pt; uu=1/(tt-t0); YY=y*uu^2; ww=YY-s0*uu^2-b*uu/(2*s0); return phi([uu,ww,1])
    return E,mp
for sgn in [1,-1]:
    for a_,x0_ in [(2,2),(3,5),(5,3)]:
        Rk=PolynomialRing(K,'t'); tk=Rk.gen(); l0_,l1_,l2_=a_,1,sgn
        Pk=l0_*x0_*(1+tk^2)+l1_*tk*(1+x0_^2); Qk=l2_*(1+x0_^2)*(1+tk^2); qk=(Qk+2*Pk)*(Qk-2*Pk); sk=2*l1_*(1+x0_^2)
        E,mp=to_w(qk,(-i,sk)); O=mp((i,sk)); T_=mp((i,-sk)); d=T_-O
        o=0; Qp=d
        for n in range(1,9):
            if Qp.is_zero(): o=n; break
            Qp=Qp+d
        chk("SG-Z4 (a,1,%d) a=%d x0=%d ord(T-O)=%d"%(sgn,a_,x0_,o), o==4)
print("EN-R2 SAGE LEG2 nfail =",nfail); print("EN-R2 SAGE LEG2 DONE" if nfail==0 else "EN-R2 SAGE LEG2 FAILED")
