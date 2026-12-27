"""909: the far steady wake as an explicit expansion.  Parabolic coordinates x+iy = (s+it)^2 (s = sqrt(r) cos(th/2), t = sqrt(r) sin(th/2)),
   Psi = 2 s t + P(s,t) + sum_{n<=N, j} s^-n ln^j(s) l_nj(t),     P harmonic (closed form), l_nj localised in the wake (like exp(-t^2/nu)).
 The l_nj solve linear ODEs in t.  Free constants: p0 (drag) and, for even n >= 2, c_n (wake) and d_n (potential multipoles).
 class Wake(N, p0, c={n:..}, d={n:..}) :  .fields(r, th) -> Psi - y and its polar derivatives up to third order;  .residual(s,t) of the vorticity equation (exact, not expanded)."""
import numpy as np
from math import comb,factorial
nu=.04;sq=nu**.5;Z=8.;NC=72
_x=np.cos(np.pi*np.arange(NC+1)/NC)[::-1];z=Z*(_x+1)/2                                       # scaled variable z = t/sqrt(nu) on [0,Z]
def _cheb():
    c=np.r_[2,np.ones(NC-1),2]*(-1.)**np.arange(NC+1);X=np.tile(_x,(NC+1,1)).T;D=np.outer(c,1/c)/(X-X.T+np.eye(NC+1));D-=np.diag(D.sum(1));return D*2/Z
D=_cheb();D2=D@D
_w=np.zeros(NC+1);_t=np.pi*np.arange(NC+1)/NC;v=np.ones(NC-1);_w[0]=_w[-1]=1/(NC**2-1.)
for k in range(1,NC//2): v-=2*np.cos(2*k*_t[1:-1])/(4*k*k-1)
v-=np.cos(NC*_t[1:-1])/(NC**2-1);_w[1:-1]=2*v/NC;wq=_w*Z/2
def herm(n):                                                                  # H_n(z)
    a,b=np.ones_like(z),2*z
    if n==0: return a
    for k in range(1,n): a,b=b,2*z*b-2*k*a
    return b
_I=np.linalg.inv(D[:-1,:-1])                                                  # integration from the far end:  f' = g, f(Z) = 0
def tail_int(g): f=np.zeros_like(g);f[:-1]=_I@g[:-1];return f
class Wake:
    def __init__(s,N,p0,c={},d={}):
        s.N=N;s.w={};s.l={};s.F={};s.H=[];s.mu=[]                              # w[n,j], l[n,j], F[n,j] = l + polynomial part ; H: harmonic terms (kind, n, j, coefficient)
        for n in range(N+1): s.order(n,p0 if n==0 else c.get(n,0.),d.get(n,0.))
    def g(s,A,n,j): return A.get((n,j),0.*z)
    def order(s,n,cn,dn):
        g=s.g;J=max([j for (_,j) in s.w]+[0])+1;R={}
        for j in range(2*J+2):                                                # right-hand side from lower orders
            r=0*z
            for (a,i),F in s.F.items():
                for (b,k),w in s.w.items():
                    if a+b!=n-1: continue
                    Fp,wp=D@F/sq,D@w/sq
                    if i+k==j: r+=-(b+2)*Fp*w+a*F*wp
                    if k and i+k-1==j: r+=k*Fp*w
                    if i and i+k-1==j: r+=-i*F*wp
            r-=nu*(n*(n+1)*g(s.w,n-2,j)-(2*n+1)*(j+1)*g(s.w,n-2,j+1)+(j+2)*(j+1)*g(s.w,n-2,j+2));R[j]=r
        q=max([j for j in R if abs(R[j]).max()>1e-13*max(1,abs(cn))]+[-1]);A=D2+2*np.diag(z)@D+2*(n+2)*np.eye(NC+1)
        def solve(rhs,ker=None):
            B=A.copy();b=rhs.copy();B[0]=0;B[0,0]=1;b[0]=0;B[-1]=0;B[-1,-1]=1;b[-1]=0
            if ker is None: return np.linalg.solve(B,b),0.
            h=wq*herm(n+1);M=np.block([[B,ker[:,None]],[h[None],np.zeros((1,1))]]);M[0,-1]=M[-2,-1]=0;y=np.linalg.solve(M,np.r_[b,0.]);return y[:-1],y[-1]
        if n%2:
            for j in range(q,-1,-1): s.w[n,j]=solve(R[j]+2*(j+1)*g(s.w,n,j+1))[0]
        else:
            ker=herm(n+1)*np.exp(-z*z);hh=wq*herm(n+1);nk=hh@ker;al=0.
            if q>=0: al=-(hh@R[q])/(2*(q+1)*nk);s.w[n,q+1]=al*ker
            for j in range(q,-1,-1):
                rh=R[j]+2*(j+1)*g(s.w,n,j+1);p,mu=solve(rh,ker);s.mu.append((n,j,mu));al=-(hh@(R[j-1]+2*j*p))/(2*j*nk) if j else 0.;s.w[n,j]=p+al*ker
            if n: s.w[n,0]=g(s.w,n,0)+cn*ker
            else: s.w[0,0]=-cn*(D2@_erf(z))/(4*nu)                              # l_0 = -p0 erfc(z), F_0 = p0 erf(z)
        # stream function: localised part by two integrations from infinity, boundary values cancelled by harmonic functions
        js=[j for (m,j) in list(s.w)+list(s.l) if m in (n,n-2)];b=np.zeros(max(js+[0])+1)
        for j in range(len(b)):
            rhs=-4*(g(s.w,n,j)+nu*z*z*g(s.w,n-2,j))-((n-2)*(n-1)*g(s.l,n-2,j)-(2*n-3)*(j+1)*g(s.l,n-2,j+1)+(j+2)*(j+1)*g(s.l,n-2,j+2));s.l[n,j]=nu*tail_int(tail_int(rhs));b[j]=-s.l[n,j][0]
        for j in range(len(b)-1,-1,-1):                                        # value  b_j s^-n ln^j s  on t=0, 0 on s=0
            if abs(b[j])<1e-15: continue
            if n%2: s.H.append(('re',n,j,b[j]));v=np.array([comb(j,k)*(-1j*np.pi/2)**(j-k) for k in range(j+1)]).real;b[:j+1]-=b[j]*v
            else: co=b[j]/(-(np.pi/2)*(j+1));s.H.append(('im',n,j+1,co));v=np.array([comb(j+1,k)*(-1j*np.pi/2)**(j+1-k) for k in range(j+2)]).imag;b[:j+1]-=co*v[:j+1]
        if n and n%2==0 and dn: s.H.append(('im',n,0,dn))
        for m in range(s.N+1):                                                 # polynomial expansion of the harmonic part, all orders (recomputed)
            for k in range(8):
                p=0*z
                for kind,n0,j0,co in s.H:
                    if m<n0 or k>j0: continue
                    a=_ser(n0,j0-k,m-n0)*comb(j0,k)*(1j)**(m-n0);p=p+co*(a.real if kind=='re' else a.imag)*(sq*z)**(m-n0)
                if abs(p).max()>0 or (m,k) in s.l: s.F[m,k]=p+g(s.l,m,k)
        for m in list(s.F):                                                    # orders above n are not known yet: keep only their harmonic part out of the way
            if m[0]>n: del s.F[m]
    def Lall(s,S,T,ders):
        """derivatives (ds,dt) in the list ders of the localised part at points (S,T): list of arrays"""
        S,T=np.broadcast_arrays(np.asarray(S,float),np.asarray(T,float));sh=S.shape;S,T=S.ravel(),T.ravel();out=np.zeros((len(ders),len(S)));ii=np.where(T/sq<Z)[0];keys=[k for k,l in s.l.items() if abs(l).max()>1e-300];dts=sorted({d[1] for d in ders});Co={}
        for dt in dts:
            Co[dt]=chder(np.array([s.l[k] for k in keys]).T,dt)/sq**dt
        def sdep(n,j,ds):
            P={j:1.};e=n
            for _ in range(ds):
                Q={}
                for k,a in P.items():
                    Q[k]=Q.get(k,0)-e*a
                    if k: Q[k-1]=Q.get(k-1,0)+k*a
                P=Q;e+=1
            return P,e
        for a in range(0,len(ii),60000):
            ix=ii[a:a+60000];Sx=S[ix];ln=np.log(Sx);Va=np.polynomial.chebyshev.chebvander(2*T[ix]/sq/Z-1,NC);Fv={dt:Va@Co[dt] for dt in dts}
            for q,(ds,dt) in enumerate(ders):
                for c,(n,j) in enumerate(keys): P,e=sdep(n,j,ds);out[q,ix]+=Fv[dt][:,c]*Sx**(-e*1.)*sum(v*ln**k for k,v in P.items())
        return [o.reshape(sh) for o in out]
    def L(s,S,T,ds,dt): return s.Lall(S,T,[(ds,dt)])[0]
    def P(s,S,T,ds,dt):
        ze=S+1j*T;Ln=np.log(ze)-.5j*np.pi;o=0.
        for kind,n,j,co in s.H:
            Pj={j:1.+0j};e=n
            for _ in range(ds+dt):
                Q={}
                for k,a in Pj.items():
                    Q[k]=Q.get(k,0)-e*a
                    if k: Q[k-1]=Q.get(k-1,0)+k*a
                Pj=Q;e+=1
            f=(1j)**dt*ze**(-e*1.)*sum(a*Ln**k for k,a in Pj.items());o=o+co*(f.real if kind=='re' else f.imag)
        return o
    def f(s,S,T,ds,dt): return s.P(S,T,ds,dt)+s.L(S,T,ds,dt)
    def residual(s,S,T):
        """(Psi_t W_s - Psi_s W_t) - nu (W_ss + W_tt)  and its largest single term"""
        r2=S*S+T*T;h=.25/r2;hs,ht=-.5*S/r2**2,-.5*T/r2**2;hss=-.5/r2**2+2*S*S/r2**3;htt=-.5/r2**2+2*T*T/r2**3;dl=[(a+c,b+e) for a,b in ((0,0),(1,0),(0,1),(2,0),(0,2)) for c,e in ((2,0),(0,2))];dv=dict(zip(dl,s.Lall(S,T,dl)));La=lambda a,b:dv[a+2,b]+dv[a,b+2];L0,Ls,Lt,Lss,Ltt=La(0,0),La(1,0),La(0,1),La(2,0),La(0,2)
        Ws,Wt=-(h*Ls+hs*L0),-(h*Lt+ht*L0);Wq=-(h*(Lss+Ltt)+2*(hs*Ls+ht*Lt)+(hss+htt)*L0);A=2*S+s.f(S,T,0,1);B=2*T+s.f(S,T,1,0);return A*Ws-B*Wt-nu*Wq,abs(A*Ws)
CUT=float(__import__('os').environ.get('WCUT','3e-16'))
def chder(M,dt):
    """Chebyshev coefficients of the dt-th derivative (with respect to z) of the functions with nodal values M[:,c].  Coefficients at the level of rounding are dropped first: differentiating them would dominate the fourth derivatives near z = Z"""
    a=_V@M;big=np.abs(a).max(0);tail=np.maximum.accumulate(np.abs(a)[::-1],0)[::-1];a=np.where(tail>CUT*30*big,a,0.)
    for _ in range(dt): a=np.concatenate([np.polynomial.chebyshev.chebder(a,axis=0)*(2/Z),np.zeros((1,a.shape[1]))])
    return a
def _erf(x):
    from scipy.special import erf
    return erf(x)
def _coef(f): return np.polynomial.chebyshev.chebfit(_x,f,NC) if False else _V@f
_V=np.linalg.inv(np.polynomial.chebyshev.chebvander(_x,NC))
def _ser(n0,p,q):
    """coefficient of u^q in (1+u)^-n0 (-i pi/2 + ln(1+u))^p"""
    M=q+1;a=np.zeros(M,complex);a[0]=1.
    for k in range(1,M): a[k]=a[k-1]*(-n0-k+1)/k
    l=np.zeros(M,complex);l[0]=-.5j*np.pi
    for k in range(1,M): l[k]=(-1.)**(k+1)/k
    for _ in range(p): a=np.convolve(a,l)[:M]
    return a[q]
if __name__=='__main__':
    import sys
    p0=.7
    for N in range(0,int(sys.argv[1])+1):
        W=Wake(N,p0);T=sq*np.linspace(.05,4,60);o=[]
        for r in (1e2,1e3,1e4,1e5,1e6): S=np.sqrt(r)*np.ones_like(T);a,b=W.residual(S,T);o.append(abs(a).max()/b.max())
        print('N=%d: relative residual of the vorticity equation at r=1e2..1e6: '%N+' '.join('%.1e'%v for v in o)+' ; decay per decade '+' '.join('%.2f'%np.log10(o[i]/o[i+1]) for i in range(4))+'  (expected %.1f)  solvability %s'%((N+1)/2,' '.join('%.0e'%abs(m[2]) for m in W.mu)),flush=True)
    print('log terms:',sorted(k for k in W.w if k[1]>0),' harmonic terms',[(h[0],h[1],h[2],float('%.4g'%h[3])) for h in W.H])
