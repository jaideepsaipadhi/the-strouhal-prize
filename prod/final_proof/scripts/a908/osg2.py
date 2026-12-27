"""908: outer spline-Galerkin solver, any degree, storage per harmonic.  Exterior r > R0, half plane 0<th<pi (orbit symmetry: psi_k odd in th for even k, even for odd k).
 psi_k(r,th) = sum c_ij B_i(rho) C_j(xi), rho=ln r, quintic (C^4) splines; th = (c(rho)/b(rho)) sinh(b(rho) xi), c = c0/sqrt(r): resolution follows the wake.
 Weak form (test chi=0 at r=R0):  int [ i k Om u.v + N_k.v + nu w w_chi ] - nu R0 int w_given chi_r dth = int f.v ,  u=perp grad psi, N = W z^ x u + w z^ x U.
 Data on r=R0: psi (essential) and vorticity (natural).  k=0 at the far end: d psi/d rho|_xi = 0 and p = 0;  k>=1: psi=psi_rho=0 at its own end."""
import numpy as np,ctypes,time,os
import scipy.linalg as sl
from scipy.linalg.lapack import cgbtrf,cgbtrs,zgbtrf,zgbtrs,sgbtrf,sgbtrs,dgbtrf,dgbtrs
from scipy.interpolate import BSpline
nu=.04;PD=int(os.environ.get('PD','7'));NQ=int(os.environ.get('NQ','6'))
RCM=float(os.environ.get('RCMAP','0'))                                            # 912: angular map  c = c0/sqrt(r) (1 + r/RCM)^(-1/2) : beyond r = RCM the spacing at the axis of the wake stays constant (0 = old map, spacing ~ sqrt(r))
def cmap(rho,c0,rc=None):
    """c(rho) and its first two derivatives"""
    rc=RCM if rc is None else rc;r=np.exp(rho);c=c0/np.sqrt(r)
    if not rc: return c,-c/2,c/4
    x=r/rc;c=c/np.sqrt(1+x);l1=-.5-.5*x/(1+x);l2=-.5*x/(1+x)**2;return c,c*l1,c*(l1*l1+l2)
MC1,MCA,MCD=2.2,100.,.02                                                          # 913, RCMAP < 0: angular map  Theta = C(rho) [ (1-d) x + d sinh(g x)/g ] ,  C^-2 = 1/MC1^2 + r^2/(4(r+MCA)) , d = MCD , g(rho) from Theta(rho,1) = pi :  nearly uniform for |y| < sqrt(r+MCA), geometric outside
def cmap2(rho):
    r=np.exp(rho);a=MCA;w=1/MC1**2+r*r/(4*(r+a));w1=r*r*(r+2*a)/(4*(r+a)**2);w2=r*r*(r*r+3*a*r+4*a*a)/(4*(r+a)**3);c=w**-.5;return c,-.5*w**-1.5*w1,.75*w**-2.5*w1**2-.5*w**-1.5*w2
def gsol(K):
    """g > 0 with sinh(g)/g = K"""
    b=np.log(2*K*np.log(2*K*np.maximum(np.log(2*K),1)))
    for _ in range(80):
        db=(np.sinh(b)/b-K)/((b*np.cosh(b)-np.sinh(b))/b**2);b=b-db
        if abs(db).max()<1e-14: break
    return b
def map_fwd(rho,xi,rc=None,c0=2.8):
    """r, Theta, Theta_x, Theta_xx, Theta_rho, Theta_rho x, Theta_rho rho  at (rho_l, xi) ;  xi: (ns,) or (lines, ns)"""
    rc=RCM if rc is None else rc;rho=np.asarray(rho,float);z=xi if np.ndim(xi)==2 else np.asarray(xi)[None];r=np.exp(rho)[:,None]
    if rc<0:
        c,c1,c2=[v[:,None] for v in cmap2(rho)];d=MCD;K=(np.pi/c-(1-d))/d;g=gsol(K);G1=-np.pi*c1/c**2;G2=np.pi*(2*c1**2/c**3-c2/c**2);sh,ch=np.sinh(g),np.cosh(g);p1=(g*ch-sh)/g**2;p2=sh/g-2*(g*ch-sh)/g**3;g1=G1/(d*p1);g2=(G2/d-p2*g1**2)/p1
        S,H=np.sinh(g*z),np.cosh(g*z);q=S/g;N=g*z*H-S;qg=N/g**2;qgg=z*z*S/g-2*N/g**3;L=(1-d)*z+d*q;Lx=(1-d)+d*H
        return r,c*L,c*Lx,c*d*g*S,c1*L+c*d*qg*g1,c1*Lx+c*d*z*S*g1,c2*L+2*c1*d*qg*g1+c*d*(qgg*g1**2+qg*g2)
    c,c1,c2=[v[:,None] for v in cmap(rho,c0,rc)];tg=np.pi/c;b=gsol(tg);sh,ch=np.sinh(b),np.cosh(b);g=sh/b;g1=(b*ch-sh)/b**2;g2=sh/b-2*ch/b**2+2*sh/b**3;tg1=-c1/c*tg;tg2=(2*(c1/c)**2-c2/c)*tg;b1=tg1/g1;b2=(tg2-g2*b1**2)/g1
    S,H=np.sinh(b*z),np.cosh(b*z);A=c/b;A1=c1/b-c*b1/b**2;A2=c2/b-2*c1*b1/b**2-c*b2/b**2+2*c*b1**2/b**3;return r,A*S,c*H,c*b*S,A1*S+A*b1*z*H,c1*H+c*b1*z*S,A2*S+2*A1*b1*z*H+A*(b2*z*H+b1**2*z*z*S)
def map_inv(rho,th,rc=None,c0=2.8):
    """x with Theta(rho_l, x) = th[l,:]"""
    rc=RCM if rc is None else rc;rho=np.asarray(rho,float)
    if rc<0:
        c=cmap2(rho)[0][:,None];d=MCD;g=gsol((np.pi/c-(1-d))/d);y=th/c;x=np.minimum(np.minimum(y/(1-d),np.arcsinh(g*y/d)/g),1.)
        for _ in range(60):
            dx=((1-d)*x+d*np.sinh(g*x)/g-y)/((1-d)+d*np.cosh(g*x));x=x-dx
            if abs(dx).max()<1e-15: break
        return np.clip(x,0,1)
    c=cmap(rho,c0,rc)[0][:,None];b=gsol(np.pi/c);return np.clip(np.arcsinh(th*b/c)/b,0,1)
_lib=ctypes.CDLL('/tmp/w908/conv2.so')
gx,gw=np.polynomial.legendre.leggauss(NQ)
def spl_fast(kn):
    t=np.r_[[kn[0]]*PD,kn,[kn[-1]]*PD];n=len(t)-PD-1;ne=len(kn)-1;h=np.diff(kn);x=(kn[:-1,None]+h[:,None]*(gx+1)/2);w=h[:,None]*gw/2
    from scipy.interpolate import BSpline as BS
    B=np.zeros((4,ne,NQ,PD+1))
    for a in range(PD+1):                                          # basis functions i = a mod (PD+1) have disjoint supports: evaluate six combs
        c=np.zeros(n);c[a::PD+1]=1.;s=BS(t,c,PD)
        for d in range(4):
            v=(s.derivative(d) if d else s)(x)
            for e in range(ne): B[d,e,:,(a-e)%(PD+1)]=v[e]
    return t,n,x,w,B
class Outer:
    def __init__(s,rk,nend,nxi=40,c0=2.8,Om=.383160401,log=print):
        """rk: radial knots (r); nend[k]: number of radial intervals used by harmonic k (nend[0]=all)"""
        s.K=len(nend)-1;s.Om=Om;s.rk=np.asarray(rk,float);s.nend=list(nend);s.log=log;s.R0=s.rk[0];kn=np.log(s.rk);s.t,s.NR,x,w,s.B=spl_fast(kn);s.ne=len(kn)-1
        s.tx,s.NX,xi,wx,s.C=spl_fast(np.linspace(0,1,nxi+1));s.nx=s.NX-2;s.nxi=nxi
        rho=x.ravel();s.rho=rho;_sp=[spl_fast(kn[:n+1]) for n in s.nend];s.tk=[a[0] for a in _sp];s.NRk=[a[1] for a in _sp];s.Bk=[a[4] for a in _sp];s.xi=xi.ravel();s.wr=w.ravel();s.wx=wx.ravel();s.nq=len(rho);s.ns=len(s.xi)
        # dense xi tables (NX, ns)
        s.Cx=np.zeros((4,s.NX,s.ns))
        for d in range(4):
            for e in range(nxi): s.Cx[d,e:e+PD+1,e*NQ:(e+1)*NQ]=s.C[d,e].T
        s.c0=c0;s.map(rho,s.xi)
        s.je=np.r_[-1,np.arange(s.nx),-1];s.jo=np.r_[0,np.arange(s.nx),s.nx-1]          # xi-index maps: even k (psi=0 at both ends), odd k (psi_xi=0)
        s.nr=[s.NR]+[s.NRk[k] for k in range(1,s.K+1)]   # k=0: free outflow (natural) + penalty psi_rho=psi_rhorho=0 outside the wake (th sqrt r > 6) on the last circle; k>=1: free end + exact potential-flow DtN
        s.iq=np.array([s.ne*NQ]+[s.nend[k]*NQ for k in range(1,s.K+1)],dtype=np.int64);s.dim=[n*s.nx for n in s.nr];s.off=np.r_[0,np.cumsum(s.dim)];s.N=s.off[-1]
        s.Bend=[np.array([BSpline(s.t,np.eye(s.NR)[i],PD).derivative(d)(kn[0]) if d else BSpline(s.t,np.eye(s.NR)[i],PD)(kn[0]) for i in range(PD+1)]) for d in range(4)]
        s.Bfar=[np.array([(BSpline(s.t,np.eye(s.NR)[s.NR-PD-1+i],PD).derivative(d) if d else BSpline(s.t,np.eye(s.NR)[s.NR-PD-1+i],PD))(kn[-1]) for i in range(PD+1)]) for d in range(2)]
    # ---- mapping
    def geo(s,rho,xi):
        if RCM<0: return map_fwd(rho,xi)
        r=np.exp(rho)[:,None];c,c1,c2=[v[:,None] for v in cmap(np.asarray(rho,float),s.c0)];tg=np.pi/c;b=np.log(2*tg*np.log(2*tg*np.maximum(np.log(2*tg),1)))
        for _ in range(60):
            f=np.sinh(b)/b-tg;g1=(b*np.cosh(b)-np.sinh(b))/b**2;db=f/g1;b=b-db
            if abs(db).max()<1e-14: break
        sh,ch=np.sinh(b),np.cosh(b);g=sh/b;g1=(b*ch-sh)/b**2;g2=sh/b-2*ch/b**2+2*sh/b**3;tg1=-c1/c*tg;tg2=(2*(c1/c)**2-c2/c)*tg;b1=tg1/g1;b2=(tg2-g2*b1**2)/g1
        z=xi[None];S,H=np.sinh(b*z),np.cosh(b*z);A=c/b;A1=c1/b-c*b1/b**2;A2=c2/b-2*c1*b1/b**2-c*b2/b**2+2*c*b1**2/b**3
        th=A*S;tx=c*H;txx=c*b*S;tr=A1*S+A*b1*z*H;trx=c1*H+c*b1*z*S;trr=A2*S+2*A1*b1*z*H+A*(b2*z*H+b1**2*z*z*S);return r,th,tx,txx,tr,trx,trr
    def map(s,rho,xi):
        r,th,tx,txx,tr,trx,trr=s.geo(rho,xi);t=1/tx;s.r,s.th=r,th;s.a1=t/r;s.a2=tr*t/r;s.a0=-1/r*np.ones_like(th)                 # u_r = a1 P_xi ; u_t = a0 P_rho + a2 P_xi
        q=-1/r**2;s.w1=q*np.ones_like(th);s.w2=q*(-2*tr*t);s.w3=q*(1+tr**2)*t**2;s.w4=q*(-(1+tr**2)*t**3*txx+(2*tr*t*trx-trr)*t)     # w = w1 P_rr + w2 P_rx + w3 P_xx + w4 P_x
        s.dA=s.wr[:,None]*s.wx[None]*r**2*tx if len(rho)==s.nq else None
    def full(s,k,c):
        """reduced coefficients (nr_k, nx) -> (NR, NX)"""
        F=np.zeros((s.NRk[k],s.NX),complex);j=s.je if k%2==0 else s.jo;n=s.nr[k];ok=j>=0;F[:n,ok]=c[:,j[ok]]
        return F
    def fullT(s,k,F):
        j=s.je if k%2==0 else s.jo;n=s.nr[k];c=np.zeros((n,s.nx),complex);G=F.copy()
        for a in range(s.NX):
            if j[a]>=0: c[:,j[a]]+=G[:n,a]
        return c
    def ev(s,k,c,ders=None):
        """u_r, u_t, w at the quadrature points of harmonic k"""
        F=s.full(k,c);ne=s.nend[k] if k else s.ne;ix=np.arange(ne)[:,None]+np.arange(PD+1);L=F[ix]                                     # (ne,6,NX)
        D=[np.einsum('eqa,eaj->eqj',s.Bk[k][d][:ne],L,optimize=True).reshape(ne*NQ,s.NX) for d in range(3)];n=ne*NQ
        P=lambda a,b:D[a]@s.Cx[b];Px=P(0,1);Pr=P(1,0);u=s.a1[:n]*Px;v=s.a0[:n]*Pr+s.a2[:n]*Px;w=s.w1[:n]*P(2,0)+s.w2[:n]*P(1,1)+s.w3[:n]*P(0,2)+s.w4[:n]*Px;return u,v,w
    def adj(s,k,gu,gv,gw_):
        """sum over quadrature of gu*v_r + gv*v_t + gw*w_chi (weights already included), reduced"""
        ne=s.nend[k] if k else s.ne;n=ne*NQ;H01=s.a1[:n]*gu+s.a2[:n]*gv+s.w4[:n]*gw_;H10=s.a0[:n]*gv;H20=s.w1[:n]*gw_;H11=s.w2[:n]*gw_;H02=s.w3[:n]*gw_
        T0=H01@s.Cx[1].T+H02@s.Cx[2].T;T1=H10@s.Cx[0].T+H11@s.Cx[1].T;T2=H20@s.Cx[0].T;F=np.zeros((s.NRk[k],s.NX),complex)
        L=sum(np.einsum('eqa,eqj->eaj',s.Bk[k][d][:ne],T.reshape(ne,NQ,s.NX),optimize=True) for d,T in enumerate((T0,T1,T2)))
        for a in range(PD+1): F[a:a+ne]+=L[:,a]
        return s.fullT(k,F)
    def alloc(s): return [np.zeros((s.iq[k],s.ns),complex) for k in range(s.K+1)]
    def fields(s,c):
        U,V,W=[None]*(s.K+1),[None]*(s.K+1),[None]*(s.K+1);s._last=[s.get(c,k)[-1].copy() for k in range(s.K+1)];s._last0=s.get(c,0).copy()
        for k in range(s.K+1): U[k],V[k],W[k]=s.ev(k,s.get(c,k))
        return U,V,W
    def get(s,c,k): return c[s.off[k]:s.off[k+1]].reshape(s.nr[k],s.nx)
    def setbase(s,c,pert=None):
        """base flow: e1 + perp grad(sum c); stores fields"""
        s.base=c.copy();s.U,s.V,s.W=s.fields(c);s.U[0]+=np.cos(s.th);s.V[0]-=np.sin(s.th)
    def conv(s,u,v,o,self_=0):
        Nr,Nt=s.alloc(),s.alloc();T=ctypes.c_void_p*(s.K+1);p=lambda L:T(*[a.ctypes.data for a in L]);iq=np.asarray(s.iq,dtype=np.int64);_lib.conv(s.K,ctypes.c_long(s.ns),iq.ctypes.data_as(ctypes.c_void_p),p(s.U),p(s.V),p(s.W),p(u),p(v),p(o),self_,p(Nr),p(Nt));return Nr,Nt
    def rows(s,u,v,w,N,Om=None):
        """weak-form rows (no boundary data) for given fields and N"""
        Om=s.Om if Om is None else Om;o=np.zeros(s.N,complex)
        for k in range(s.K+1):
            n=s.iq[k];dA=s.dA[:n];g=s.adj(k,(1j*k*Om*u[k]+N[0][k])*dA,(1j*k*Om*v[k]+N[1][k])*dA,nu*w[k]*dA);
            if k: g[-1]+=1j*k*Om*(s.dtn(k)@s._last[k])
            else: g+=s.penrow(s._last0)
            o[s.off[k]:s.off[k+1]]=g.ravel()
        return o
    # ---- traces at r=R0
    def bset(s,nth=None):
        """xi-quadrature data on r=R0"""
        r,th,tx,*_=s.geo(np.array([np.log(s.R0)]),s.xi);return th[0],tx[0]
    def proj_xi(s,k,f):
        """L2(xi) projection of trace values f(xi_s) to the reduced xi basis"""
        j=s.je if k%2==0 else s.jo;Q=np.zeros((s.nx,s.ns))
        for a in range(s.NX):
            if j[a]>=0: Q[j[a]]+=s.Cx[0,a]
        M=(Q*s.wx)@Q.T;return np.linalg.solve(M,(Q*s.wx)@f)
    def natural(s,k,om):
        """nu R0 int w_given chi_r dth : contributes to the radial dof lines with B_i'(rho0) != 0 (i=1)"""
        th,tx=s.bset();j=s.je if k%2==0 else s.jo;Q=np.zeros((s.nx,s.ns))
        for a in range(s.NX):
            if j[a]>=0: Q[j[a]]+=s.Cx[0,a]
        t=nu*(Q*s.wx*tx)@om;o=np.zeros((s.nr[k],s.nx),complex);o[:PD+1]+=s.Bend[1][:,None]*t[None];o[0]=0;return o
    def traces(s,k,c,th):
        """psi, psi_r, psi_rr, psi_rrr at r=R0 at angles th in [0,pi] (exact derivatives of the spline through the mapping, by local polynomial fit in r at fixed th)"""
        F=s.full(k,c);x=np.cos(np.pi*(np.arange(9)+.5)/9);h=min(.6,(s.rk[3]-s.rk[0]));rr=s.R0+h*(1+x)/2;V=np.zeros((9,len(th)),complex)
        for i,r in enumerate(rr):
            rho=np.log(r);cc=s.c0/np.sqrt(r);tg=np.pi/cc;b=np.log(2*tg*np.log(2*tg*max(np.log(2*tg),1)))
            for _ in range(60): b=b-(np.sinh(b)/b-tg)/((b*np.cosh(b)-np.sinh(b))/b**2)
            xi=np.arcsinh(th*b/cc)/b;row=BSpline(s.tk[k],F,PD)(rho);V[i]=BSpline(s.tx,row,PD)(np.clip(xi,0,1))
        ch=np.polynomial.chebyshev;co=ch.chebfit(x,V,8);return np.array([ch.chebval(-1.,ch.chebder(co,d) if d else co)*(2/h)**d for d in range(4)])
    def inflow(s):
        if not hasattr(s,'_infl'):
            g=np.array([s.tx[i+1:i+PD+1].mean() for i in range(s.NX)]);th=s.geo(np.array([np.log(s.rk[-1])]),np.clip(g,0,1))[1][0];m=np.zeros(s.nx)
            for a in range(s.NX):
                if s.je[a]>=0: m[s.je[a]]=float(th[a]*np.sqrt(s.rk[-1])>6.)
            s._infl=m*s.PEN
        return s._infl
    PEN=1.
    def penrow(s,c):
        o=np.zeros_like(c);p=s.inflow();d1=p*(c[-1]-c[-3]);d2=p*(c[-2]-c[-3]);o[-1]+=d1;o[-2]+=d2;o[-3]-=d1+d2;return o
    def dtn(s,k):
        if not hasattr(s,'_dtn'): s._dtn={}
        if k not in s._dtn:
            R=s.rk[s.nend[k]];mx=int(min(4000,max(400,6*s.nxi*np.sqrt(R)/s.c0/2)));x,w=np.polynomial.legendre.leggauss(12);lr=np.array([np.log(R)]);_,tk,*_=s.geo(lr,np.linspace(0,1,s.nxi+1));br=np.unique(np.concatenate([tk[0],np.linspace(0,np.pi,max(50,mx//3))]).clip(0,np.pi).round(14));th=(br[:-1,None]+np.diff(br)[:,None]*(x+1)/2).ravel();wt=(np.diff(br)[:,None]*w/2).ravel()
            cc=s.c0/np.sqrt(R);tg=np.pi/cc;b_=np.log(2*tg*np.log(2*tg*max(np.log(2*tg),1)))
            for _ in range(80): b_=b_-(np.sinh(b_)/b_-tg)/((b_*np.cosh(b_)-np.sinh(b_))/b_**2)
            C=BSpline.design_matrix(np.clip(np.arcsinh(th*b_/cc)/b_,0,1),s.tx,PD).toarray();j=s.je if k%2==0 else s.jo;Q=np.zeros((s.nx,len(th)))
            for a in range(s.NX):
                if j[a]>=0: Q[j[a]]+=C[:,a]
            A=np.concatenate([(2/np.pi)*(Q*wt)@(np.sin if k%2==0 else np.cos)(np.outer(th,np.arange(m0,min(mx,m0+400)))) for m0 in range(1,mx,400)],1);m=np.arange(1,A.shape[1]+1);s._dtn[k]=(np.pi/2)*(A*m)@A.T
        return s._dtn[k]
    # ---- per-harmonic matrices with the mean flow
    def factor(s,Om=None,dtype=np.complex64):
        Om=s.Om if Om is None else Om;kl=PD*s.nx+PD;s.kl=kl;s.lu=[None]*(s.K+1);s.tl=dtype;t0=time.time();U,V,W=s.U[0].real,s.V[0].real,s.W[0].real;nxi=s.nxi;ns=s.ns
        par={}
        for pr in range(s.K+1):
            ks=[pr];NE=s.nend[pr];jm=s.je if pr%2==0 else s.jo;n=s.NRk[pr]*s.nx
            K_=np.zeros((2*kl+1,n));M_=np.zeros((2*kl+1,n));CH=12
            for e0 in range(0,NE,CH):
                e1=min(NE,e0+CH);m=e1-e0;sl_=slice(e0*NQ,e1*NQ);sh=lambda a:a[sl_].reshape(m,NQ,nxi,NQ).transpose(0,2,1,3)                             # (m,nxi,q,s)
                B=s.Bk[pr][:,e0:e1];Cc=s.C;T=lambda a,b:np.einsum('mqi,nsj->mnqsij',B[a],Cc[b],optimize=True)
                Tx=T(0,1);f=lambda g:sh(g)[...,None,None];ur=f(s.a1)*Tx;ut=f(s.a0)*T(1,0)+f(s.a2)*Tx;om=f(s.w1)*T(2,0)+f(s.w2)*T(1,1)+f(s.w3)*T(0,2)+f(s.w4)*Tx;q=(PD+1)**2;R=lambda a:a.reshape(m*nxi,NQ*NQ,q)
                ur,ut,om=R(ur),R(ut),R(om);dA=sh(s.dA).reshape(m*nxi,NQ*NQ,1);u0,v0,w0=[sh(a).reshape(m*nxi,NQ*NQ,1) for a in (U,V,W)]
                Tt=lambda a:a.transpose(0,2,1);Ke=Tt(ur)@(dA*(-w0*ut-v0*om))+Tt(ut)@(dA*(w0*ur+u0*om))+nu*(Tt(om)@(dA*om));Me=Tt(ur)@(dA*ur)+Tt(ut)@(dA*ut)
                E,J,i,j=np.meshgrid(np.arange(e0,e1),np.arange(nxi),np.arange(PD+1),np.arange(PD+1),indexing='ij');gi=(E+i);gj=jm[J+j];gi_=gi
                g=np.where(gj>=0,gi_*s.nx+gj,-1).reshape(m*nxi,q);ro=np.repeat(g[:,:,None],q,2);co=np.repeat(g[:,None,:],q,1);ok=(ro>=0)&(co>=0);c0=e0*s.nx;c1=min(n,(e1+PD+1)*s.nx);nc=c1-c0;ix=((kl+ro-co)*nc+co-c0)[ok]
                K_[:,c0:c1]+=np.bincount(ix,Ke[ok],(2*kl+1)*nc).reshape(2*kl+1,nc);M_[:,c0:c1]+=np.bincount(ix,Me[ok],(2*kl+1)*nc).reshape(2*kl+1,nc)
            for k in ks:
                n=s.dim[k];ab=np.zeros((3*kl+1,n),np.float64 if k==0 else dtype,order='F')      # k=0 always in double: its grid spans many decades
                A=(K_[:,:n]+1j*k*Om*M_[:,:n]).astype(dtype) if k else K_[:,:n].copy()
                if k==0:                                                                       # far-end pressure term (U.u) v_r
                    s.addfar(A,kl);p=s.inflow();nx=s.nx;L=s.nr[0]-1;q=np.arange(nx)
                    for a,b,v in ((L,L,p),(L-1,L-1,p),(L-2,L-2,2*p),(L,L-2,-p),(L-2,L,-p),(L-1,L-2,-p),(L-2,L-1,-p)): A[kl+(a-b)*nx,b*nx+q]+=v
                for j in range(s.nx): A[np.arange(max(0,kl-j),2*kl+1)[:0]]=0
                # first line: identity; rows i*nx+j with i=0
                cols=np.arange(n)
                for ro in range(s.nx):
                    lo,hi=max(0,ro-kl),min(n,ro+kl+1);cc=np.arange(lo,hi);A[kl+ro-cc,cc]=0;A[kl,ro]=1.
                if k:
                    Dk=1j*k*Om*s.dtn(k);L=(s.nr[k]-1)*s.nx
                    for a in range(s.nx): A[kl+a-np.arange(s.nx),L+np.arange(s.nx)]+=Dk[a]
                for d in range(1,kl+1): A[kl+d,max(0,n-d):]=0;A[kl-d,:d]=0
                ab[kl:]=A;del A
                lu,ip,info=(dgbtrf if k==0 else cgbtrf if dtype==np.complex64 else zgbtrf)(ab,kl,kl,overwrite_ab=1);assert info==0,(k,info);s.lu[k]=(lu,ip);del ab
            del K_,M_
        s.log('outer factors: dims %s, band %d, %.0f MB, %.0fs'%(s.dim,kl,sum(l[0].nbytes for l in s.lu)/1e6,time.time()-t0))
    def farvec(s):
        """k=0 far end: trial (U.u) and test chi_th at the last knot; returns operators on full coefficient arrays"""
        r,th,tx,txx,tr,trx,trr=s.geo(np.array([np.log(s.rk[-1])]),s.xi);t=1/tx[0];r=r[0,0];return r,th[0],t,tr[0]
    def farops(s):
        """u_r,u_t at the last knot as operators on the last two coefficient lines (reduced)"""
        r,th,t,tr=s.farvec();j=s.je;Q0=np.zeros((s.nx,s.ns));Q1=Q0.copy();kn=s.tk[0];e=np.eye(s.NRk[0])[-2:]
        for a in range(s.NX):
            if j[a]>=0: Q0[j[a]]+=s.Cx[0,a];Q1[j[a]]+=s.Cx[1,a]
        d=[float(BSpline(kn,x_,PD).derivative(1)(kn[-1])) for x_ in e];return Q0,Q1,(0*Q1,-Q0*d[0]/r),(Q1*t/r,-Q0*d[1]/r+Q1*tr*t/r)
    def addfar(s,A,kl):
        r,th,t,tr=s.farvec();u0=np.cos(th)+0*th;v0=-np.sin(th)
        if hasattr(s,'base'): u,v=s.farfields(s.get(s.base,0));u0=u0+u.real;v0=v0+v.real
        Q0,Q1,o1,o2=s.farops();L=s.nr[0]-1
        for q,(ur,ut) in ((L-1,o1),(L,o2)):
            M=(Q1*s.wx)@((u0*ur+v0*ut).T)
            for a in range(s.nx): A[kl+(L-q)*s.nx+a-np.arange(s.nx),q*s.nx+np.arange(s.nx)]+=M[a]
    def farfields(s,c):
        Q0,Q1,o1,o2=s.farops();return c[-2]@o1[0]+c[-1]@o2[0],c[-2]@o1[1]+c[-1]@o2[1]
    def farrow(s,c,lin=True):
        """row contribution of the far-end pressure term"""
        r,th,t,tr=s.farvec();u,v=s.farfields(c);j=s.je;Q1=np.zeros((s.nx,s.ns))
        for a in range(s.NX):
            if j[a]>=0: Q1[j[a]]+=s.Cx[1,a]
        o=np.zeros((s.nr[0],s.nx),complex)
        if lin: ub,vb=s.farfields(s.get(s.base,0));e=(np.cos(th)+ub)*u+(-np.sin(th)+vb)*v
        else: e=.5*((np.cos(th)+u)**2+(-np.sin(th)+v)**2-1)
        o[-1]=(Q1*s.wx)@e;return o
    def solve(s,b):
        o=np.empty(s.N,complex);c64=s.tl==np.complex64
        for k in range(s.K+1):
            v=b[s.off[k]:s.off[k+1]]
            if k==0: x,info=dgbtrs(s.lu[0][0],s.kl,s.kl,v.real.copy(),s.lu[0][1])
            else: x,info=(cgbtrs if c64 else zgbtrs)(s.lu[k][0],s.kl,s.kl,v.astype(s.tl),s.lu[k][1])
            o[s.off[k]:s.off[k+1]]=x
        return o
    def apply(s,c,Om=None):
        """linearised operator about the base: rows, with the first radial line of each harmonic = the coefficients themselves (essential data)"""
        u,v,w=s.fields(c);o=s.rows(u,v,w,s.conv(u,v,w),Om);o[:s.off[1]]+=s.farrow(s.get(c,0)).ravel()
        for k in range(s.K+1): o[s.off[k]:s.off[k]+s.nx]=c[s.off[k]:s.off[k]+s.nx]
        o[:s.off[1]]=o[:s.off[1]].real;return o
    def residual(s,c,psi0,om0,Om=None):
        """nonlinear residual for total flow e1 + perp grad(sum c); psi0[k] = reduced xi-coefficients of the trace, om0[k] = vorticity values at xi_s"""
        s.setbase(c);u,v,w=list(s.U),list(s.V),s.W;u[0]=u[0]-np.cos(s.th);v[0]=v[0]+np.sin(s.th);o=s.rows(u,v,w,s.conv(u,v,w,1),Om);o[:s.off[1]]+=s.farrow(s.get(c,0),False).ravel()
        for k in range(s.K+1): a=s.off[k];o[a:s.off[k+1]]-=s.natural(k,om0[k]).ravel();o[a:a+s.nx]=c[a:a+s.nx]-psi0[k]
        o[:s.off[1]]=o[:s.off[1]].real;return o
def gmres(op,b,tol,maxit,ip,log=None,x0=None):
    """real-linear GMRES in the inner product ip(a,b) (real)"""
    be=np.sqrt(ip(b,b));Q=[b/be];H=np.zeros((maxit+1,maxit));h_=[]
    for j in range(maxit):
        w=op(Q[j])
        for _ in range(2):
            for i in range(j+1): h=ip(Q[i],w);H[i,j]+=h;w=w-h*Q[i]
        H[j+1,j]=np.sqrt(ip(w,w));e=np.zeros(j+2);e[0]=be;y,*_=np.linalg.lstsq(H[:j+2,:j+1],e,rcond=None);r=np.linalg.norm(H[:j+2,:j+1]@y-e)/be;h_.append(r)
        if log and j%5==4: log('   gmres %d %.2e'%(j+1,r))
        if r<tol: break
        Q.append(w/H[j+1,j])
    return sum(a*q for a,q in zip(y,Q)),h_
