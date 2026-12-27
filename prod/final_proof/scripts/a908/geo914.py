"""914: tables of the angular map with guaranteed accuracy (python-flint, ball arithmetic).
   Theta(rho,x) = a(rho) x + b(rho) sinh(g(rho) x) ,  a = (1-d) C , b = d C/g , C^-2 = 1/MC1^2 + r^2/(4(r+MCA)) , sinh(g)/g = K = (pi/C - (1-d))/d .  MC1 = 2.2, MCA = 100, d = 0.02 (doubles).
   tables(kn, s): kn = edges of the radial cells (doubles, ln r), s = nodes on [-1,1] (doubles).  The returned numbers (64-bit mantissa) are the rounded midpoints of enclosures of relative width < 1e-20.
   majorants(kn, nxi, rhos): upper bounds on complex neighbourhoods of the cells (see rg.c)."""
import numpy as np,time,sys
from flint import arb,acb,arb_series,acb_series,ctx
MC1,MCA,MCD=2.2,100,.02
def _K(e,real=True):
    """series of C and K at the series e = rho + x"""
    r=e.exp();A=arb if real else acb;w=1/(A(MC1)*A(MC1))+r*r/(4*(r+MCA));C=w.rsqrt();d=A(MCD);return r,C,(C.inv()*A(arb.pi())-(1-d))/d
def _g0(K):
    """float solution of sinh(g)/g = K"""
    b=np.log(2*K*np.log(2*K*max(np.log(2*K),1)))
    for _ in range(60):
        db=(np.sinh(b)/b-K)/((b*np.cosh(b)-np.sinh(b))/b**2);b-=db
        if abs(db)<1e-14: break
    return float(b)
def _solve(K,A):
    """ball that contains the solution g of S(g) = K for every K in the given ball.  S(g) = sinh(g)/g = int_0^1 cosh(gt) dt , |S''(g)| <= S''(Re g).  The map g -> g - (S(g)-K)/S'(c) sends the disc |g-c| <= q into itself and contracts if  dl + kp q <= q ,  dl = |S(c)-K|/S'(c) , kp = S''(c+q) q/S'(c) < 1"""
    c=arb(_g0(float(K.real.mid()) if A is acb else float(K.mid())));S=lambda g:g.sinh()/g;dS=lambda g:(g*g.cosh()-g.sinh())/(g*g);d2=lambda g:(g*g*g.sinh()-2*g*g.cosh()+2*g.sinh())/(g*g*g)
    if A is arb:
        for _ in range(3): c=c-(S(c)-A(K.mid()))/dS(c);c=A(c.mid())
    dl=float(abs((S(A(c))-K)/dS(c)).upper())*(1+1e-10)+1e-28;q=dl
    for _ in range(60):
        kp=float((d2(c+arb(q))*arb(q)/dS(c)).upper())
        if kp<1 and dl+kp*q<=q: return c+(arb(0,q) if A is arb else acb(arb(0,q),arb(0,q)))
        q=1.05*dl/(1-kp) if kp<1 else 2*q
    raise ValueError('no enclosure')
def _series(e,real):
    """Taylor coefficients (balls) of r, a, b, g at the series e = rho + x, order 4"""
    A=arb if real else acb;Se=arb_series if real else acb_series;r,C,K=_K(e,real);k=[K[i] for i in range(5)];g0=_solve(k[0],A);sh,ch=g0.sinh(),g0.cosh();dS=(g0*ch-sh)/(g0*g0);v=[g0]
    for n in range(1,5): q=Se(v+[A(0)]*(5-len(v)));s=q.sinh_()/q if hasattr(q,'sinh_') else ((q.exp()-(-q).exp())/2)/q;v.append((k[n]-s[n])/dS)
    g=Se(v);a=C*(1-A(MCD));b=C*A(MCD)/g;return r[0],[a[i] for i in range(5)],[b[i] for i in range(5)],v
def tables(kn,s,nxi,log=None):
    ctx.prec=100;ctx.cap=5;m=len(s);NE=len(kn)-1;RT,EA,EL,SA,CA,S2,C2=[np.zeros((NE,m,q),np.longdouble) for q in (17,nxi,m,nxi,nxi,nxi,nxi)];xs=[(1+arb(float(v)))/(2*nxi) for v in s];f=lambda z:(lambda h:np.longdouble(h)+np.longdouble(float((z-arb(h)).mid())))(float(z.mid()));t0=time.time()
    for e in range(NE):
        u0,u1=arb(float(kn[e])),arb(float(kn[e+1]))
        for q in range(m):
            rho=u0+(u1-u0)*(1+arb(float(s[q])))/2;r,a,b,g=_series(arb_series([rho,1]),True);RT[e,q]=[f(1/(r*r)),f(r)]+[f(v) for v in a]+[f(v) for v in b]+[f(v) for v in g];st=(g[0]/nxi).exp();E=arb(1);xa=arb(0)
            for n in range(nxi): EA[e,q,n]=f(E);xa=arb(n)/nxi;th=a[0]*xa+b[0]*(E-1/E)/2;sn,cs=th.sin_cos();SA[e,q,n]=f(sn);CA[e,q,n]=f(cs);sn,cs=(th/2).sin_cos();S2[e,q,n]=f(sn);C2[e,q,n]=f(cs);E=E*st
            for j in range(m): EL[e,q,j]=f((g[0]*xs[j]).exp())
        if log and e%200==0: log('  geometry %d/%d (%.0fs)'%(e,NE,time.time()-t0))
    return RT,EA,EL,SA,CA,S2,C2
def edge(rho):
    """Taylor coefficients of a, b, g at rho (doubles)"""
    ctx.prec=100;ctx.cap=5;_,a,b,g=_series(arb_series([arb(float(rho)),1]),True);return [np.array([float(v.mid()) for v in w]) for w in (a,b,g)]
def wall(): return [np.zeros(1)]+edge(0.)
def majorants(kn,nxi,rhos):
    """MR (NE,2,nr,17), MA (NE,nxi,2,nr,5) ; mode 0: rho in the ellipse, x real ; mode 1: x in the ellipse, rho real"""
    ctx.prec=60;ctx.cap=5;NE=len(kn)-1;nr=len(rhos);MR=np.zeros((NE,2,nr,17));MA=np.zeros((NE,nxi,2,nr,5));up=lambda z:float(abs(z).upper())*(1+1e-12);hx=1/nxi;xc=(np.arange(nxi)+.5)*hx
    for e in range(NE):
        h=float(kn[e+1]-kn[e]);c=.5*(float(kn[e])+float(kn[e+1]));_,C0,_=_K(arb_series([arb(c),1]));_,ac,bc,gc=_series(arb_series([arb(c),1]),True);a0,b0,g0=[float(v[0].mid()) for v in (ac,bc,gc)];txc=a0+b0*g0*np.cosh(g0*xc)
        for md in range(2):
            for i,R in enumerate(rhos):
                if md==1 and i: MR[e,md,i]=MR[e,md,0]
                else:
                    rr=(h/2*(R+1/R)/2 if md==0 else h/2)*(1+1e-12)
                    try: r,a,b,g=_series(acb_series([acb(arb(c,rr),arb(0,rr) if md==0 else arb(0)),1]),False);MR[e,md,i]=[up(1/(r*r)),up(r)]+[up(v) for v in a]+[up(v) for v in b]+[up(v) for v in g]
                    except ValueError: MR[e,md,i]=1e30;MA[e,:,md,i]=1e30;continue                     # neighbourhood too large: not used
                if MR[e,md,i,0]>=1e29: MA[e,:,md,i]=1e30;continue
                Rx=hx/2*((R+1/R)/2 if md else 1.);Rr=h/2*(1. if md else (R+1/R)/2);x=xc+Rx;_,_,a_0,a_1,_,_,_,b_0,b_1,_,_,_,g_0,g_1=MR[e,md,i,:14];CH=np.cosh(g_0*x)
                txr=a_1+(b_1*g_0+b_0*g_1+b_0*g_0*g_1*x)*CH;txx=b_0*g_0**2*CH;lo=txc*(1-1e-10)-txr*Rr-txx*Rx;thr=a_1*x+(b_1+b_0*g_1*x)*CH;tx=a_0+b_0*g_0*CH;im=thr*Rr if md==0 else tx*Rx
                MA[e,:,md,i,0]=CH;MA[e,:,md,i,1]=np.where(lo>0,1/np.where(lo>0,lo,1),1e30);MA[e,:,md,i,2]=np.cosh(im);MA[e,:,md,i,4]=x
    MA*=1+1e-9;return MR,MA
# ---- explicit terms of harmonic 0:  f(rho) sin(theta) + ka1 P1 + ka2 P2 - H(rho) E(x)   (see rg.c)
FL=lambda z:(lambda h:np.longdouble(h)+np.longdouble(float((z-arb(h)).mid())))(float(z.mid()));KMIN=1e-30;NXT=21
class Wk:
    """potential part of the explicit wake: P = Re sum_n exp(-nZ) q_n(Z - i pi/2) , Z = (rho+i theta)/2 ; terms (kind, n, j, coefficient) as in wake9 ; the coefficient of (im,0,1) is exactly -2 p0/pi.  z: wake file of the second kind (rm1, be1, nlow)"""
    def __init__(s,z):
        import sys,os;sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))+'/../a909')
        from wakeorb import wake
        ctx.prec=100;s.W=wake(z);p0=arb(float(z['q'][0]));s.nlow=int(z['nlow']);s.sw=[(float(z['rm1']),float(z['be1'])),(float(z['rm']),float(z['be']))];s.H=[(k,n,j,(-2*p0/arb.pi() if (n,j)==(0,1) else arb(float(c)))) for k,n,j,c in s.W.H];q=[[acb(0)]*7 for _ in range(9)]
        for k,n,j,c in s.H: q[n][j]=q[n][j]+(acb(c) if k=='re' else acb(0,-c))
        s.q=[q]
        for _ in range(3): q=[[(i+1)*a[i+1]-n*a[i] for i in range(6)]+[acb(0)] for n,a in enumerate(q)];s.q.append(q)
        s.PQ=np.array([[[[FL(a[i].real),FL(a[i].imag)] for i in range(6)] for a in q] for q in s.q],np.longdouble)
    def kappas(s,e,real): A=arb if real else acb;return [((e-A(arb(rm).log()))*(-A(be))).erfc()/2 for rm,be in s.sw]
    def H0(s,e,real):
        """P1(rho,0), P2(rho,0)"""
        A=arb if real else acb;x=e/2;h=[0*e,0*e]
        for k,n,j,c in s.H:                                                    # Re or Im of exp(-n rho/2) (rho/2 - i pi/2)^j
            re,im=x*0+1,x*0
            for _ in range(j): re,im=re*x+im*A(arb.pi()/2),im*x-re*A(arb.pi()/2)
            i=int(n>s.nlow);h[i]=h[i]+(re if k=='re' else im)*A(c)*((-x*n).exp() if n else 1)
        return h
    def tab(s,e,real):
        F=[1,1,2,6,24];ka=s.kappas(e,real);h=s.H0(e,real);H=h[0]*ka[0]+h[1]*ka[1];r=e[0].exp();i3=1/(r*r*r);i5=i3/(r*r);return [r-3*i3+2*i5,r+9*i3-10*i5,24*i3-48*i5,-72*i3+240*i5,576*i3-2304*i5]+[k[i]*F[i] for k in ka for i in range(5)]+[H[i] for i in range(5)]+[(-e[0]/2).exp()]
def _cut(v):
    """a switch below KMIN is replaced by zero (a jump of this size is removed in the definition of the flow)"""
    for a in (5,10):
        if v[a]<KMIN: v[a:a+5]=0
    if v[5]==0 and v[10]==0: v[15:20]=0
    return v
def xtables(kn,s,wk):
    ctx.prec=100;ctx.cap=5;m=len(s);NE=len(kn)-1;XT=np.zeros((NE,m,NXT),np.longdouble);RH=np.zeros((NE,m),np.longdouble)
    for e in range(NE):
        u0,u1=arb(float(kn[e])),arb(float(kn[e+1]))
        for q in range(m): rho=u0+(u1-u0)*(1+arb(float(s[q])))/2;XT[e,q]=_cut(np.array([FL(a) for a in wk.tab(arb_series([rho,1]),True)],np.longdouble));RH[e,q]=FL(rho/2)
    return XT,RH
def xmajorants(kn,nxi,rhos,wk,MR,MA):
    """MX, MP of rg.c"""
    ctx.prec=60;ctx.cap=5;NE=len(kn)-1;nr=len(rhos);MX=np.zeros((NE,2,nr,NXT));MP=np.zeros((NE,nxi,2,nr,2,3));up=lambda z:float(abs(z).upper())*(1+1e-12);aq=np.array([[[float(abs(a[i]).upper()) for i in range(6)] for a in q] for q in wk.q])
    for e in range(NE):
        h=float(kn[e+1]-kn[e]);c=.5*(float(kn[e])+float(kn[e+1]))
        for md in range(2):
            for i,R in enumerate(rhos):
                rr=(h/2*(R+1/R)/2 if md==0 else h/2)*(1+1e-12)
                if md==1 and i: MX[e,md,i]=MX[e,md,0]
                else: MX[e,md,i]=_cut(np.array([up(v) for v in wk.tab(acb_series([acb(arb(c,rr),arb(0,rr) if md==0 else arb(0)),1]),False)]))
                if MX[e,md,i,5]==0 and MX[e,md,i,10]==0: continue
                im=np.arccosh(np.minimum(np.maximum(MA[e,:,md,i,2],1),1e12))*(1+1e-6)+1e-7;E=np.exp(-(c-rr)/2+im/2);La=(abs(c)+rr+im)/2+1.5708
                for d in range(3):
                    for pt,ns in enumerate((range(0,wk.nlow+1),range(wk.nlow+1,9))): MP[e,:,md,i,pt,d]=sum(E**n*sum(aq[d,n,j]*La**j for j in range(6)) for n in ns)*(1+1e-9)
    return MX,MP
if __name__=='__main__':
    import os;os.environ['RCMAP']='-1';from osg2 import map_fwd
    s,_=np.polynomial.legendre.leggauss(16);kn=np.log(np.array([1.,1.0526,30.,30.4,300.,300.8,5000,5150]));t=time.time();RT,EA,EL,SA,CA=tables(kn,s,52);print('tables %.2fs per cell'%((time.time()-t)/7))
    rho=(kn[:-1,None]+np.diff(kn)[:,None]*(1+s)/2);x=((np.arange(52)[:,None]+(1+s)/2)/52).ravel()
    for e in range(7):
        r,th,tx,txx,tr,trx,trr=map_fwd(rho[e],x);a,b,g=RT[e,:,2:7],RT[e,:,7:12],RT[e,:,12:17];E=(EA[e][:,:,None]*EL[e][:,None,:]).reshape(16,-1);S,H=.5*(E-1/E),.5*(E+1/E);T=a[:,:1]*x+b[:,:1]*S;Tr=a[:,1:2]*x+b[:,1:2]*S+b[:,:1]*g[:,1:2]*x*H
        print('r=%.1f  Theta %.1e  Theta_x %.1e  Theta_rho %.1e  sin %.1e'%(np.exp(kn[e]),abs(T-th).max(),abs(a[:,:1]+b[:,:1]*g[:,:1]*H-tx).max(),abs(Tr-tr).max(),abs(np.sin(th.reshape(16,52,16)[:,:,0]-0)-np.sin(th.reshape(16,52,16)[:,:,0])).max()))
    rk=np.load(sys.argv[1]) if len(sys.argv)>1 else np.array([1.,1.0526])
    for v in (1,3,10,30,100,300,700,2000,3990,4300,5400):
        i=max(min(np.searchsorted(rk,v),len(rk)-2),0);k=np.log(rk[i:i+2]);t=time.time();MR,MA=majorants(k,52,[6.,10.]);print('r=%.1f (%.3fs) 1/Theta_x: at the axis %s, largest %s ; true %.3g ; sup cosh %s ; sup cos theta %s'%(rk[i],time.time()-t,MA[0,0,:,:,1].ravel().round(3),MA[0,:,:,:,1].max(0).ravel().round(3),1/map_fwd(k[:1],np.zeros(1))[2][0,0],MA[0,-1,:,:,0].ravel().round(1),MA[0,:,:,:,2].max(0).ravel().round(3)))
