"""923: the steady flow at the circle r = R0 = 199,296.80 , where the spline of the localised part of the wake is joined to the explicit formula: terms on the circle that come from the jump of the vorticity.
 D = (formula inside) - (formula outside) = S - Pi (1 - alpha) - L + (2 r^-5 - 3 r^-3) sin(theta) ,  S: spline of i_wake0 , Pi = P on the axis , L: localised part (explicit_wake.npz).
 J_m = d^m D / d rho^m at fixed theta , m = 0..3 , at r = R0 , from Taylor series in ball arithmetic at 16 Gauss nodes of each of the 104 angular cells ; derivatives in theta from the interpolating polynomials.
 With N = 2 F+ (half plane), ||z(R,.)||_{L2(0,pi)} <= (ln R)^(1/2) |grad z| (half plane):   the terms on the circle
     - int psi ( Psi_theta [W] + J0_theta W_out ) dtheta - nu int ( [W] psi_rho - psi [W_rho] ) dtheta ,   R^2 [W] = - (J2 + J0_tt) , R^2 [W_rho] = 2 (J2 + J0_tt) - (J3 + J1_tt)
 and, because the correction outside is estimated in the velocity form div(U x w' + w' x U), the term  R int |U| |w'| |z| dtheta  with  R |w'| = |(J0_t , J1)|  on the circle.   Together they are at most  X (2 ln R/(eta nu))^(1/2) in the dual norm,
     X = |J0_t| (2 sup|Psi_theta| + sup|Psi_thetatheta| + R^2 sup|W_out|)/R + (|J1| + |J2|) sup|Psi_theta|/R + (nu/R) ( |J2 + J0_tt| + |2 (J2 + J0_tt) - (J3 + J1_tt)| ) .
 usage: join0.py i_wake0.npz explicit_wake.npz R0"""
import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import numpy as np
from math import comb
from flint import arb,arb_poly,arb_series,ctx
from wakearb import Wake,mag
ctx.prec=320;TAN=len(sys.argv)>4;z=np.load(sys.argv[1]);data=dict(np.load(sys.argv[2]));R=float(sys.argv[3]);rk=z['rk'];PD=11;nx=int(z['nxi']);C=np.load(sys.argv[4],allow_pickle=True)['A'][0] if TAN else z['c'][0,:,:,0];C=np.pad(C,((0,0),(1,1)))
kn=np.log(rk);nT='T' if TAN else '';PH=0 if TAN else 1;nu=arb(4)/100;sq=nu.sqrt();ld=lambda v:arb(float(v))+arb(float(v-np.longdouble(float(v))))
rR=np.log(R);e=int(np.searchsorted(kn,rR-1e-9))-1;rR=kn[e+1] if abs(rR-kn[e+1])<1e-9 else rR;assert kn[e]<rR<=kn[e+1];K=5                              # the spline inside of the circle
def pieces(kt,l,p,x0):
    """the p+1 B-splines that are not zero on the interval l of the break points kt, as polynomials in (x - x0)"""
    t=[kt[0]]*p+list(kt)+[kt[-1]]*p;i=l+p;t=[arb(v) if not isinstance(v,arb) else v for v in t];N=[arb_poly([1])];X=arb_poly([x0,1])
    for d in range(1,p+1):
        o=[];sv=arb_poly([0])
        for m in range(d): r_,l_=t[i+m+1],t[i+m+1-d];q=N[m]*(1/(r_-l_));o.append(sv+(r_-X)*q);sv=(X-l_)*q
        N=o+[sv]
    return N
rho0=arb(float(rR));BR=pieces([float(v) for v in kn],e,PD,rho0);cr=[[sum((ld(C[e+i,j])*(list(BR[i])[q] if q<len(list(BR[i])) else 0) for i in range(PD+1)),arb(0)) for j in range(C.shape[1])] for q in range(K)]      # Taylor coefficients in rho of the angular coefficients
d_=arb(2)/100;m0=arb(22)/10;rs=arb_series([rho0,1],prec=K).exp();Cs=((rs*rs*(4*(rs+100)).inv()+1/(m0*m0)).inv()).sqrt()
sh=lambda f:(lambda E:(E-E.inv())*(arb(1)/2))(f.exp())
ch=lambda f:(lambda E:(E+E.inv())*(arb(1)/2))(f.exp())
Kt=(arb.pi()*Cs.inv()-(1-d_))*(1/d_)                                                         # sinh(g)/g = Kt
g0=float(np.log(2*float(Kt[0].mid())));g0=g0+np.log(g0)
gs=arb_series([arb(g0)],prec=K)
for _ in range(60):
    f=sh(gs)*gs.inv()-Kt;f1=(ch(gs)*gs-sh(gs))*(gs*gs).inv();gs=arb_series([c.mid() for c in list(gs-f*f1.inv())],prec=K)
res=sh(gs)*gs.inv()-Kt;print('gamma = %.12f , residual of the map %.1e'%(float(gs[0].mid()),max(mag(c) for c in list(res))))
w=Wake(data,nT,M=2);pi=arb.pi();ax={}
for kind,n,j,co in w.H:
    c,dd=arb(1),arb(0)
    for q in range(j+1): ax[n,j-q]=ax.get((n,j-q),arb(0))-co*comb(j,q)*(c if kind==0 else dd);c,dd=dd*pi/2,-c*pi/2
ls=arb_series([rho0,1],prec=K)*(arb(1)/2);es=ls.exp();Pi=arb_series([0],prec=K)
for (n,j),v in ax.items(): Pi=Pi-(-n*ls).exp()*ls**j*v
gn,gw=np.polynomial.legendre.leggauss(16);T0=8*sq
def node(l,x):
    """Taylor coefficients of D in rho at fixed theta at the angular variable alpha = (l + (1+x)/2)/nx"""
    a0=(arb(l)+(1+arb(float(x)))/2)/nx;th=(Cs*(((1-d_)*a0)+d_*sh(gs*a0)*gs.inv()))[0]
    a=arb_series([a0],prec=K)
    for _ in range(5):
        F=Cs*(a*(1-d_)+sh(gs*a)*gs.inv()*d_)-th;F1=Cs*(ch(gs*a)*d_+(1-d_));a=arb_series([c for c in list(a-F*F1.inv())],prec=K);a=arb_series([a0]+list(a)[1:],prec=K)
    v=a-a0;BA=pieces([arb(q)/nx for q in range(nx+1)],l,PD,a0);S=arb_series([0],prec=K)
    for i in range(PD+1):
        co=arb_series([cr[q][l+i] for q in range(K)],prec=K);b=arb_series([0],prec=K);bl=list(BA[i])[:K]
        for q in range(len(bl)-1,-1,-1): b=b*v+bl[q]
        S=S+co*b
    s,t=es*(th/2).cos(),es*(th/2).sin();o=S-Pi*(1-a)+((-3*ls*2).exp()*(-3)+(-5*ls*2).exp()*2)*th.sin()*PH
    zt=t*(1/sq);L=arb_series([0],prec=K)
    if float(zt[0].mid())<11: L=L-w.p0*zt.erfc()
    if t[0]<T0:
        X=t*(2/T0)-1;lns=s.log();si=s.inv()
        for (n,j),p in w.P.items():
            cf=list(p(arb_poly([X[0],1])))[:K];u=X-X[0];q=arb_series([0],prec=K)
            for c in reversed(cf): q=q*u+c
            L=L+q*si**n*lns**j
    o=o-L;c=list(o);ta=(Cs[0]*((1-d_)+d_*(gs[0]*a0).cosh()));return [float(c[q].mid())*[1,1,2,6][q] if q<len(c) else 0. for q in range(4)],max(mag(x-x.mid()) for x in c[:4]),float(ta.mid()),float(th.mid())
D=np.zeros((4,nx,16));TA=np.zeros((nx,16));TH=np.zeros((nx,16));rad=0
for l in range(nx):
    for i,x in enumerate(gn): v,rr,ta,th=node(l,x);D[:,l,i]=v;TA[l,i]=ta;TH[l,i]=th;rad=max(rad,rr)
W_=np.array([1/np.prod(gn[a]-np.delete(gn,a)) for a in range(16)]);DM=np.array([[W_[b]/W_[a]/(gn[a]-gn[b]) if a!=b else 0. for b in range(16)] for a in range(16)]);DM-=np.diag(DM.sum(1))
dt=lambda f:np.einsum('ab,lb->la',DM,f)*2*nx/TA;W=gw/(2*nx)*TA;N=lambda f:float((f*f*W).sum())**.5*1.001
J0,J1,J2,J3=D;J0t,J0tt,J1tt=dt(J0),dt(dt(J0)),dt(dt(J1))
print('radius of the balls %.1e ; sup |J_m| '%rad+' '.join('%.2e'%abs(f).max() for f in D)+' ; L2 norms on the half circle: J0 %.2e , J0_t %.2e , J0_tt %.2e , J1 %.2e , J1_tt %.2e , J2 %.2e , J3 %.2e'%tuple(N(f) for f in (J0,J0t,J0tt,J1,J1tt,J2,J3)))
J1t=dt(J1);A0=(6/5)**.5*N(J0)+(2/15)**.5*N(J1)+(13/35)**.5*N(J0t)+(1/105)**.5*N(J1t);A1=12**.5*N(J0)+2*N(J1)+(13/35)**.5*N(J0tt)+(1/105)**.5*N(J1tt)
print('price of the correction outside (Lemma 1 of 914): %.2e'%((4/.012)**.5*(2.02*A0+.04*A1/R)))
A=J2+J0tt;B=2*A-J3-J1tt;X=N(J0t)*(2*1.005+5.5+4.5)+(N(J1)+N(J2))*1.005+.04/R*(N(A)+N(B));print('X = %.2e ; contribution of the jump of the vorticity to the dual norm of harmonic 0: %.2e'%(X,X*(2*rR/.012)**.5))
# the same with a better inequality:  int_0^a |z(R,theta)|^2 dtheta <= a ( 2 ln R/pi + (4/pi)(1 + ln(1/a)) + 2.1 ) |grad z|^2   for the part of the jumps in the wake (theta < a) ; |psi| <= R a^(1/2) (int_0^a |z|^2)^(1/2)
a_=1.02*3.2/R**.5;i_=TH<=a_;In=lambda f:N(f*i_);Ou=lambda f:N(f*~i_);h_=lambda n:n(J0t)*(2*1.005+5.5+4.5)+(n(J1)+n(J2))*1.005+.04/R*(n(A)+n(B));q_=a_*(2*rR/np.pi+4/np.pi*(1+np.log(1/a_))+2.1);print('jumps in the wake X = %.2e , outside X = %.2e ; contribution to the dual norm: %.2e'%(h_(In),h_(Ou),(h_(In)*q_**.5+h_(Ou)*rR**.5)*(2/.012)**.5))
