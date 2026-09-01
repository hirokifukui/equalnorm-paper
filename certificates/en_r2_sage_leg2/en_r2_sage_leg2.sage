# en_r2_sage_leg2.sage -- Sage third leg for en_r2_coreC_premises (P1-P3), en_r2_coreC_charts (C1,C2,C4), en_r2_symbolic_kodaira (K69-K73,K75),
# en_r2_pair_Z4 (specialisation consistency). Polynomial rings / Singular; line-buffered.
import sys; sys.stdout.reconfigure(line_buffering=True)
print("EN-R2 SAGE LEG2 START"); nfail=0
def chk(tag,c):
    global nfail; print(tag, "OK" if c else "FAIL"); nfail += 0 if c else 1
R=PolynomialRing(QQ,'l0,l1,l2,x0,x1',order='lex'); l0,l1,l2,x0,x1=R.gens()
P=l0*x0*(1+x1^2)+l1*x1*(1+x0^2); Q=l2*(1+x0^2)*(1+x1^2); Dp=Q+2*P; Dm=Q-2*P
Fl=FractionField(PolynomialRing(QQ,'L0,L1,L2')); L0,L1,L2=Fl.gens()
Rf=PolynomialRing(Fl,'y0,y1'); y0,y1=Rf.gens()
Pf=L0*y0*(1+y1^2)+L1*y1*(1+y0^2); Qf=L2*(1+y0^2)*(1+y1^2); Dpf=Qf+2*Pf; Dmf=Qf-2*Pf
charts=[("00",Dpf,Dmf),("10",(Dpf(1/y0,y1)*y0^2).numerator(),(Dmf(1/y0,y1)*y0^2).numerator()),("01",(Dpf(y0,1/y1)*y1^2).numerator(),(Dmf(y0,1/y1)*y1^2).numerator()),("11",(Dpf(1/y0,1/y1)*y0^2*y1^2).numerator(),(Dmf(1/y0,1/y1)*y0^2*y1^2).numerator())]
# P1
for nm,A,B in charts:
    res=A.resultant(B,y1); res=Rf(res).univariate_polynomial() if hasattr(Rf(res),'univariate_polynomial') else res
    f=Rf(res).factor(); fl=[(p,e) for p,e in f]
    ok=len(fl)==1 and fl[0][1]==4 and Rf(fl[0][0])==y0^2+1
    I=Rf.ideal([A,B]); ok2=(I.dimension()==0 and I.vector_space_dimension()==8)
    print("SG-P1 chart",nm,"Res factor:",f," colength:",I.vector_space_dimension()); chk("SG-P1 chart "+nm,ok and ok2)
# P2 elimination (chart 00 and 11), saturated by l0 l1 l2
wall=(l0+l1+l2)*(l0+l1-l2)*(l0-l1+l2)*(l0-l1-l2)
for nm,D in [("D+",Dp),("D-",Dm)]:
    for ch,Dk in [("00",D),("11",(D(l0,l1,l2,1/x0,1/x1)*x0^2*x1^2).numerator())]:
        I=R.ideal([Dk,Dk.derivative(x0),Dk.derivative(x1)]).saturation(R.ideal(l0*l1*l2))[0]
        E=I.elimination_ideal([x0,x1]); g=E.gens()
        ok=len(g)==1 and (g[0]/g[0].lc())==wall/wall.lc()
        print("SG-P2",nm,"chart",ch,"elim:",g); chk("SG-P2 "+nm+" chart "+ch,ok)
# P3 + C4 four walls
Fw=FractionField(PolynomialRing(QQ,'W0,W1')); W0,W1=Fw.gens(); Rw=PolynomialRing(Fw,'z0,z1'); z0,z1=Rw.gens()
for e0 in [1,-1]:
    for e1 in [1,-1]:
        w2=e0*W0+e1*W1; Pw=W0*z0*(1+z1^2)+W1*z1*(1+z0^2); Qw=w2*(1+z0^2)*(1+z1^2)
        for nm,D,Do in [("D+",Qw+2*Pw,Qw-2*Pw),("D-",Qw-2*Pw,Qw+2*Pw)]:
            I=Rw.ideal([D,D.derivative(z0),D.derivative(z1)]); G=I.groebner_basis()
            pts=[(-e0,-e1)] if nm=="D+" else [(e0,e1)]
            ok=set(G)==set([z0-pts[0][0],z1-pts[0][1]])
            pt={z0:pts[0][0],z1:pts[0][1]}; vo=Do.subs(pt); H=matrix(Fw,2,2,[D.derivative(a).derivative(b).subs(pt) for a in [z0,z1] for b in [z0,z1]])
            loc=D.subs({z0:pts[0][0]+z0, z1:pts[0][1]+z1}); quad=sum(loc.monomial_coefficient(m)*m for m in [z0^2,z0*z1,z1^2])
            A_=quad.monomial_coefficient(z0^2); B_=quad.monomial_coefficient(z0*z1); C_=quad.monomial_coefficient(z1^2)
            chk("SG-P3/C4 wall(%d,%d) %s node %s other=8l2 Hess!=0 quad nondeg"%(e0,e1,nm,pts[0]), ok and vo==8*w2 and H.det()!=0 and (B_^2-4*A_*C_)!=0)
# C1/C2 tacnodes over Q(i)(lambda)
K=QuadraticField(-1,'i'); i=K.gen(); Fli=FractionField(PolynomialRing(K,'M0,M1,M2')); M0,M1,M2=Fli.gens()
Ri=PolynomialRing(Fli,'u0,u1'); u0,u1=Ri.gens(); Pi=M0*u0*(1+u1^2)+M1*u1*(1+u0^2); Qi=M2*(1+u0^2)*(1+u1^2); Dpi=Qi+2*Pi; Dmi=Qi-2*Pi
S=PowerSeriesRing(Fli,'s',default_prec=4); s=S.gen()
for p in [(i,i),(i,-i),(-i,i),(-i,-i)]:
    gp=[Dpi.derivative(v).subs({u0:p[0],u1:p[1]}) for v in [u0,u1]]; gm=[Dmi.derivative(v).subs({u0:p[0],u1:p[1]}) for v in [u0,u1]]
    chk("SG-C1 tacnode %s grad ratio -1"%(p,), gp!=[0,0] and gm==[-gp[0],-gp[1]] and gp[1]!=0)
    # implicit function to order 2: x1 = p1 + a1 s + a2 s^2 with x0 = p0 + s
    Ra=PolynomialRing(Fli,'a1,a2'); a1,a2=Ra.gens(); Rs=PolynomialRing(Ra,'sa'); sa=Rs.gen()
    phi=p[1]+a1*sa+a2*sa^2; e=Dpi(p[0]+sa,phi)
    c1=e[1]; c2=e[2]; a1v=-c1.subs({a1:0,a2:0})/(c1.subs({a1:1,a2:0})-c1.subs({a1:0,a2:0}))
    c2a=c2.subs({a1:a1v,a2:0}); c2b=c2.subs({a1:a1v,a2:1}); a2v=-c2a/(c2b-c2a)
    Rs2=PolynomialRing(Fli,'t'); t=Rs2.gen(); phiv=p[1]+a1v*t+a2v*t^2
    r=Dmi(p[0]+t,phiv); w=r[2]
    chk("SG-C2 tacnode %s D-|D+=0 = w s^2, w=%s"%(p,w), r[0]==0 and r[1]==0 and w!=0 and Dpi(p[0]+t,phiv)[0]==0 and Dpi(p[0]+t,phiv)[1]==0 and Dpi(p[0]+t,phiv)[2]==0)
# K69-K73, K75
Rx=PolynomialRing(Fl,'X'); X=Rx.gen(); Rt=PolynomialRing(Rx,'T'); T=Rt.gen()
Pq=L0*X*(1+T^2)+L1*T*(1+X^2); Qq=L2*(1+X^2)*(1+T^2); q=(Qq+2*Pq)*(Qq-2*Pq)
a0,a1_,a2_,a3,a4=q[4],q[3],q[2],q[1],q[0]
I=12*a0*a4-3*a1_*a3+a2_^2; J=72*a0*a2_*a4-27*a0*a3^2-27*a1_^2*a4+9*a1_*a2_*a3-2*a2_^3
res=[(L1+d*L2)*X^2+2*e*L0*X+(L1+d*L2) for e in [1,-1] for d in [1,-1]]
for k,r in enumerate(res):
    Rk=I.resultant(r); chk("SG-K69 Res(I,r%d) supported on lambda_i"%k, all(p.degree()==1 and len(p.variables())==1 for p,_ in Rk.numerator().factor()))
Rxi=PolynomialRing(Fli,'U'); U=Rxi.gen(); Rti=PolynomialRing(Rxi,'V'); V=Rti.gen()
Pqi=M0*U*(1+V^2)+M1*V*(1+U^2); Qqi=M2*(1+U^2)*(1+V^2); qi=(Qqi+2*Pqi)*(Qqi-2*Pqi)
b0,b1,b2,b3,b4=qi[4],qi[3],qi[2],qi[1],qi[0]; Ii=12*b0*b4-3*b1*b3+b2^2
chk("SG-K70 I(i)=I(-i)=256 l0^4", Ii(i)==256*M0^4 and Ii(-i)==256*M0^4)
for e0 in [1,-1]:
    for e1 in [1,-1]:
        Rwx=PolynomialRing(Fw,'Y'); Y=Rwx.gen(); w2=e0*W0+e1*W1
        Iw=Rwx([c(W0,W1,w2) for c in I.list()])
        for e in [1,-1]:
            for d in [1,-1]:
                r=(W1+d*w2)*Y^2+2*e*W0*Y+(W1+d*w2)
                if r.discriminant()==0:
                    root=-e*W0/(W1+d*w2); chk("SG-K71 wall(%d,%d) (e,d)=(%d,%d) root %s I!=0"%(e0,e1,e,d,root), root in [1,-1] and Iw(root)!=0)
for d in [1,-1]:
    Rwx=PolynomialRing(Fw,'Y'); Y=Rwx.gen(); Ip=Rwx([c(W0,W1,-d*W1) for c in I.list()])
    chk("SG-K72 pair l2=%d l1: I(0)=16 l1^4, deg I = 8"%(-d), Ip(0)==16*W1^4 and Ip.degree()==8)
RX=PolynomialRing(FractionField(Rx),'Z'); Z=RX.gen(); cub=Z^3-27*I*Z-27*J
lin=-((12*L1^2+12*L2^2)*X^4+(-48*L0^2+24*L1^2+24*L2^2)*X^2+12*L1^2+12*L2^2)
chk("SG-K73 cubic(lin)=0", cub(lin)==0)
quo=cub//(Z-lin); dq=quo.discriminant(); prodres=prod(res)
ratio=(Rx(dq.numerator())*1)/prodres if False else None
num=dq.numerator(); den=dq.denominator()
sq=Rx(num)/Rx(prodres) if Rx(num)%Rx(prodres)==0 else None
chk("SG-K75 disc(quadratic factor) = square * prod residual factors", sq is not None and Rx(sq).is_square() and Rx(den).is_square())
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
