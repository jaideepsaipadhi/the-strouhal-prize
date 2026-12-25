"""908: outer spline-Galerkin solver.  Exterior r > R0, half plane 0<th<pi (orbit symmetry: psi_k odd in th for even k, even for odd k).
 psi_k(r,th) = sum c_ij B_i(rho) C_j(xi), rho=ln r, quintic (C^4) splines; th = (c(rho)/b(rho)) sinh(b(rho) xi), c = c0/sqrt(r): resolution follows the wake.
 Weak form (test chi=0 at r=R0):  int [ i k Om u.v + N_k.v + nu w w_chi ] - nu R0 int w_given chi_r dth = int f.v ,  u=perp grad psi, N = W z^ x u + w z^ x U.
 Data on r=R0: psi (essential) and vorticity (natural).  k=0 at the far end: d psi/d rho|_xi = 0 and p = 0;  k>=1: psi=psi_rho=0 at its own end."""
import numpy as np,ctypes,time,os
import scipy.linalg as sl
from scipy.linalg.lapack import cgbtrf,cgbtrs,zgbtrf,zgbtrs
from scipy.interpolate import BSpline
nu=.04;PD=5;NQ=6
_lib=ctypes.CDLL('/tmp/w908/conv.so')
gx,gw=np.polynomial.legendre.leggauss(NQ)
def spl(kn):
    """local quintic B-spline values: B[d][interval,q,6], quadrature nodes, weights (clamped knots)"""
    t=np.r_[[kn[0]]*PD,kn,[kn[-1]]*PD];n=len(t)-PD-1;ne=len(kn)-1;h=np.diff(kn);x=(kn[:-1,None]+h[:,None]*(gx+1)/2);w=h[:,None]*gw/2;B=np.zeros((4,ne,NQ,PD+1))
    for a in range(PD+1):
        for e in range(ne):
            i=e+a;b=BSpline.basis_element(t[i:i+PD+2],extrapolate=False) if t[i+PD+1]>t[i] else None
            if b is None: continue
            for d in range(4): B[d,e,:,a]=np.nan_to_num((b.derivative(d) if d else b)(x[e]))
    return t,n,x,w,B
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
        rho=x.ravel();s.rho=rho;s.xi=xi.ravel();s.wr=w.ravel();s.wx=wx.ravel();s.nq=len(rho);s.ns=len(s.xi)
        # dense xi tables (NX, ns)
        s.Cx=np.zeros((4,s.NX,s.ns))
        for d in range(4):
            for e in range(nxi): s.Cx[d,e:e+PD+1,e*NQ:(e+1)*NQ]=s.C[d,e].T
        s.c0=c0;s.map(rho,s.xi)
        s.je=np.r_[-1,np.arange(s.nx),-1];s.jo=np.r_[0,np.arange(s.nx),s.nx-1]          # xi-index maps: even k (psi=0 at both ends), odd k (psi_xi=0)
        s.nr=[s.NR-1]+[(s.nend[k]+PD-2 if s.nend[k]==s.ne else s.nend[k]) for k in range(1,s.K+1)]   # radial dofs: splines vanishing (C^4) at an interior end knot, or clamped with psi=psi_rho=0 at the last knot
        s.iq=np.array([s.ne*NQ]+[s.nend[k]*NQ for k in range(1,s.K+1)],dtype=np.int64);s.dim=[n*s.nx for n in s.nr];s.off=np.r_[0,np.cumsum(s.dim)];s.N=s.off[-1]
        s.Bend=[np.array([BSpline(s.t,np.eye(s.NR)[i],PD).derivative(d)(kn[0]) if d else BSpline(s.t,np.eye(s.NR)[i],PD)(kn[0]) for i in range(PD+1)]) for d in range(4)]
        s.Bfar=[np.array([(BSpline(s.t,np.eye(s.NR)[s.NR-PD-1+i],PD).derivative(d) if d else BSpline(s.t,np.eye(s.NR)[s.NR-PD-1+i],PD))(kn[-1]) for i in range(PD+1)]) for d in range(2)]
    # ---- mapping
    def geo(s,rho,xi):
        r=np.exp(rho)[:,None];c=s.c0/np.sqrt(r);tg=np.pi/c;b=np.log(2*tg*np.log(2*tg*np.maximum(np.log(2*tg),1)))
        for _ in range(60):
            f=np.sinh(b)/b-tg;g1=(b*np.cosh(b)-np.sinh(b))/b**2;db=f/g1;b=b-db
            if abs(db).max()<1e-14: break
        sh,ch=np.sinh(b),np.cosh(b);g=sh/b;g1=(b*ch-sh)/b**2;g2=sh/b-2*ch/b**2+2*sh/b**3;b1=g/(2*g1);b2=b1*(g1**2-g*g2)/(2*g1**2)
        c1,c2=-c/2,c/4;z=xi[None];S,H=np.sinh(b*z),np.cosh(b*z);A=c/b;A1=c1/b-c*b1/b**2;A2=c2/b-2*c1*b1/b**2-c*b2/b**2+2*c*b1**2/b**3
        th=A*S;tx=c*H;txx=c*b*S;tr=A1*S+A*b1*z*H;trx=c1*H+c*b1*z*S;trr=A2*S+2*A1*b1*z*H+A*(b2*z*H+b1**2*z*z*S);return r,th,tx,txx,tr,trx,trr
    def map(s,rho,xi):
        r,th,tx,txx,tr,trx,trr=s.geo(rho,xi);t=1/tx;s.r,s.th=r,th;s.a1=t/r;s.a2=tr*t/r;s.a0=-1/r*np.ones_like(th)                 # u_r = a1 P_xi ; u_t = a0 P_rho + a2 P_xi
        q=-1/r**2;s.w1=q*np.ones_like(th);s.w2=q*(-2*tr*t);s.w3=q*(1+tr**2)*t**2;s.w4=q*(-(1+tr**2)*t**3*txx+(2*tr*t*trx-trr)*t)     # w = w1 P_rr + w2 P_rx + w3 P_xx + w4 P_x
        s.dA=s.wr[:,None]*s.wx[None]*r**2*tx if len(rho)==s.nq else None
    def full(s,k,c):
        """reduced coefficients (nr_k, nx) -> (NR, NX)"""
        F=np.zeros((s.NR,s.NX),complex);j=s.je if k%2==0 else s.jo;n=s.nr[k];ok=j>=0;F[:n,ok]=c[:,j[ok]]
        if k==0: F[s.NR-1]=F[s.NR-2]
        return F
    def fullT(s,k,F):
        j=s.je if k%2==0 else s.jo;n=s.nr[k];c=np.zeros((n,s.nx),complex);G=F.copy()
        if k==0: G[s.NR-2]+=G[s.NR-1]
        for a in range(s.NX):
            if j[a]>=0: c[:,j[a]]+=G[:n,a]
        return c
    def ev(s,k,c,ders=None):
        """u_r, u_t, w at the quadrature points of harmonic k"""
        F=s.full(k,c);ne=s.nend[k] if k else s.ne;ix=np.arange(ne)[:,None]+np.arange(PD+1);L=F[ix]                                     # (ne,6,NX)
        D=[np.einsum('eqa,eaj->eqj',s.B[d][:ne],L,optimize=True).reshape(ne*NQ,s.NX) for d in range(3)];n=ne*NQ
        P=lambda a,b:D[a]@s.Cx[b];Px=P(0,1);Pr=P(1,0);u=s.a1[:n]*Px;v=s.a0[:n]*Pr+s.a2[:n]*Px;w=s.w1[:n]*P(2,0)+s.w2[:n]*P(1,1)+s.w3[:n]*P(0,2)+s.w4[:n]*Px;return u,v,w
    def adj(s,k,gu,gv,gw_):
        """sum over quadrature of gu*v_r + gv*v_t + gw*w_chi (weights already included), reduced"""
        ne=s.nend[k] if k else s.ne;n=ne*NQ;H01=s.a1[:n]*gu+s.a2[:n]*gv+s.w4[:n]*gw_;H10=s.a0[:n]*gv;H20=s.w1[:n]*gw_;H11=s.w2[:n]*gw_;H02=s.w3[:n]*gw_
        T0=H01@s.Cx[1].T+H02@s.Cx[2].T;T1=H10@s.Cx[0].T+H11@s.Cx[1].T;T2=H20@s.Cx[0].T;F=np.zeros((s.NR,s.NX),complex)
        L=sum(np.einsum('eqa,eqj->eaj',s.B[d][:ne],T.reshape(ne,NQ,s.NX),optimize=True) for d,T in enumerate((T0,T1,T2)))
        for a in range(PD+1): F[a:a+ne]+=L[:,a]
        return s.fullT(k,F)
    def alloc(s): return np.zeros((s.K+1,s.nq,s.ns),complex)
    def fields(s,c):
        U,V,W=s.alloc(),s.alloc(),s.alloc()
        for k in range(s.K+1): u,v,w=s.ev(k,s.get(c,k));n=s.iq[k];U[k,:n],V[k,:n],W[k,:n]=u,v,w
        return U,V,W
    def get(s,c,k): return c[s.off[k]:s.off[k+1]].reshape(s.nr[k],s.nx)
    def setbase(s,c,pert=None):
        """base flow: e1 + perp grad(sum c); stores fields"""
        s.base=c.copy();s.U,s.V,s.W=s.fields(c);s.U[0]+=np.cos(s.th);s.V[0]-=np.sin(s.th)
    def conv(s,u,v,o,self_=0):
        Nr,Nt=s.alloc(),s.alloc();p=lambda a:a.ctypes.data_as(ctypes.c_void_p);_lib.conv(s.K,ctypes.c_long(s.nq),ctypes.c_long(s.ns),p(s.iq),p(s.U),p(s.V),p(s.W),p(u),p(v),p(o),self_,p(Nr),p(Nt));return Nr,Nt
    def far(s,k0u,k0v):
        """far-end pressure term at k=0: int (U.u)_0 chi_th dth at the last knot (values at xi quadrature)"""
        pass
    def rows(s,u,v,w,N,Om=None):
        """weak-form rows (no boundary data) for given fields and N"""
        Om=s.Om if Om is None else Om;o=np.zeros(s.N,complex)
        for k in range(s.K+1):
            n=s.iq[k];dA=s.dA[:n];g=s.adj(k,(1j*k*Om*u[k,:n]+N[0][k,:n])*dA,(1j*k*Om*v[k,:n]+N[1][k,:n])*dA,nu*w[k,:n]*dA);o[s.off[k]:s.off[k+1]]=g.ravel()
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
            xi=np.arcsinh(th*b/cc)/b;row=np.array([BSpline(s.t,F[:,j],PD)(rho) for j in range(s.NX)]);V[i]=BSpline(s.tx,row,PD)(np.clip(xi,0,1))
        ch=np.polynomial.chebyshev;co=ch.chebfit(x,V,8);return np.array([ch.chebval(-1.,ch.chebder(co,d) if d else co)*(2/h)**d for d in range(4)])
    # ---- per-harmonic matrices with the mean flow
    def factor(s,Om=None,dtype=np.complex64):
        Om=s.Om if Om is None else Om;kl=PD*s.nx+PD;s.kl=kl;s.lu=[];t0=time.time();U,V,W=s.U[0].real,s.V[0].real,s.W[0].real;nxi=s.nxi;ns=s.ns
        par={}
        for pr in (0,1):
            if pr==1 and s.K==0: break
            ks=[k for k in range(s.K+1) if k%2==pr];NE=s.ne if pr==0 else max(s.nend[k] for k in ks);jm=s.je if pr==0 else s.jo;n=s.NR*s.nx
            K_=np.zeros((2*kl+1,n));M_=np.zeros((2*kl+1,n));CH=24
            for e0 in range(0,NE,CH):
                e1=min(NE,e0+CH);m=e1-e0;sl_=slice(e0*NQ,e1*NQ);sh=lambda a:a[sl_].reshape(m,NQ,nxi,NQ).transpose(0,2,1,3)                             # (m,nxi,q,s)
                B=s.B[:,e0:e1];Cc=s.C;T=lambda a,b:np.einsum('mqi,nsj->mnqsij',B[a],Cc[b],optimize=True)
                Tx=T(0,1);f=lambda g:sh(g)[...,None,None];ur=f(s.a1)*Tx;ut=f(s.a0)*T(1,0)+f(s.a2)*Tx;om=f(s.w1)*T(2,0)+f(s.w2)*T(1,1)+f(s.w3)*T(0,2)+f(s.w4)*Tx;q=(PD+1)**2;R=lambda a:a.reshape(m*nxi,NQ*NQ,q)
                ur,ut,om=R(ur),R(ut),R(om);dA=sh(s.dA).reshape(m*nxi,NQ*NQ,1);u0,v0,w0=[sh(a).reshape(m*nxi,NQ*NQ,1) for a in (U,V,W)]
                Tt=lambda a:a.transpose(0,2,1);Ke=Tt(ur)@(dA*(-w0*ut-v0*om))+Tt(ut)@(dA*(w0*ur+u0*om))+nu*(Tt(om)@(dA*om));Me=Tt(ur)@(dA*ur)+Tt(ut)@(dA*ut)
                E,J,i,j=np.meshgrid(np.arange(e0,e1),np.arange(nxi),np.arange(PD+1),np.arange(PD+1),indexing='ij');gi=(E+i);gj=jm[J+j];gi_=np.where((gi==s.NR-1)&(pr==0),s.NR-2,gi) if pr==0 else gi
                g=np.where(gj>=0,gi_*s.nx+gj,-1).reshape(m*nxi,q);ro=np.repeat(g[:,:,None],q,2);co=np.repeat(g[:,None,:],q,1);ok=(ro>=0)&(co>=0);ix=((kl+ro-co)*n+co)[ok]
                K_+=np.bincount(ix,Ke[ok],(2*kl+1)*n).reshape(2*kl+1,n);M_+=np.bincount(ix,Me[ok],(2*kl+1)*n).reshape(2*kl+1,n)
            par[pr]=(K_,M_)
        s.par=par;s.tl=dtype
        for k in range(s.K+1):
            K_,M_=par[k%2];n=s.dim[k];ab=np.zeros((3*kl+1,n),dtype,order='F');A=K_[:,:n]+1j*k*Om*M_[:,:n]
            if k==0:                                                                       # far-end pressure term (U.u) v_r
                s.addfar(A,kl)
            for j in range(s.nx): A[np.arange(max(0,kl-j),2*kl+1)[:0]]=0
            # first line: identity; rows i*nx+j with i=0
            cols=np.arange(n)
            for ro in range(s.nx):
                lo,hi=max(0,ro-kl),min(n,ro+kl+1);cc=np.arange(lo,hi);A[kl+ro-cc,cc]=0;A[kl,ro]=1.
            rowi=np.arange(2*kl+1)[:,None]-kl+cols[None];A[(rowi<0)|(rowi>=n)]=0;ab[kl:]=A
            lu,ip,info=(cgbtrf if dtype==np.complex64 else zgbtrf)(ab,kl,kl,overwrite_ab=1);assert info==0,(k,info);s.lu.append((lu,ip))
        s.log('outer factors: dims %s, band %d, %.0f MB, %.0fs'%(s.dim,kl,sum(l.nbytes for l,_ in s.lu)/1e6,time.time()-t0))
    def farvec(s):
        """k=0 far end: trial (U.u) and test chi_th at the last knot; returns operators on full coefficient arrays"""
        r,th,tx,txx,tr,trx,trr=s.geo(np.array([np.log(s.rk[-1])]),s.xi);t=1/tx[0];r=r[0,0];return r,th[0],t,tr[0]
    def addfar(s,A,kl):
        r,th,t,tr=s.farvec();u0=np.cos(th)+0*th;v0=-np.sin(th);
        if hasattr(s,'base'): u,v=s.farfields(s.get(s.base,0));u0=u0+u.real;v0=v0+v.real
        j=s.je;Q0=np.zeros((s.nx,s.ns));Q1=Q0.copy()
        for a in range(s.NX):
            if j[a]>=0: Q0[j[a]]+=s.Cx[0,a];Q1[j[a]]+=s.Cx[1,a]
        L=s.NR-2;                                                                          # merged last line: psi = Q0, psi_xi=Q1, psi_rho|_xi = B' comb = 0
        ur=Q1*t/r;ut=Q1*tr*t/r;M=(Q1*s.wx)@((u0*ur+v0*ut).T);                               # int (U.u) chi_th dth = int (U.u) chi_xi dxi
        for a in range(s.nx):
            for b in range(s.nx): A[kl+a-b,L*s.nx+b]+=M[a,b]
    def farfields(s,c):
        r,th,t,tr=s.farvec();F=s.full(0,c)[-1];Px=F@s.Cx[1];return Px*t/r,Px*tr*t/r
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
        o=np.empty(s.N,complex);f=cgbtrs if s.tl==np.complex64 else zgbtrs
        for k in range(s.K+1):
            x,info=f(s.lu[k][0],s.kl,s.kl,b[s.off[k]:s.off[k+1]].astype(s.tl),s.lu[k][1]);o[s.off[k]:s.off[k+1]]=x
        o[:s.off[1]]=o[:s.off[1]].real;return o
    def apply(s,c,Om=None):
        """linearised operator about the base: rows, with the first radial line of each harmonic = the coefficients themselves (essential data)"""
        u,v,w=s.fields(c);o=s.rows(u,v,w,s.conv(u,v,w),Om);o[:s.off[1]]+=s.farrow(s.get(c,0)).ravel()
        for k in range(s.K+1): o[s.off[k]:s.off[k]+s.nx]=c[s.off[k]:s.off[k]+s.nx]
        o[:s.off[1]]=o[:s.off[1]].real;return o
    def residual(s,c,psi0,om0,Om=None):
        """nonlinear residual for total flow e1 + perp grad(sum c); psi0[k] = reduced xi-coefficients of the trace, om0[k] = vorticity values at xi_s"""
        s.setbase(c);u,v,w=s.U.copy(),s.V.copy(),s.W;u[0]-=np.cos(s.th);v[0]+=np.sin(s.th);o=s.rows(u,v,w,s.conv(u,v,w,1),Om);o[:s.off[1]]+=s.farrow(s.get(c,0),False).ravel()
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
