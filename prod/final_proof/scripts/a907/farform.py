"""907: steady far-wake form with multiplier M = phi(x)/U1, frozen at station x (structures phi(y) e^{iax}, a >= 1/x).
 wake: deficit d = A x^-1/2 exp(-y^2/4 nu x), U = (1-d, nu d_y) (+ optional source flow s x/r^2), exactly div-free.
 Reports  mu = max over structures of 1 - Q/(nu int |lap psi|^2)  : coercive with margin eta where mu <= 1-eta.   Q0: plain multiplier (M=1)."""
import numpy as np,sympy as sp,scipy.linalg as sl,sys
nu=.04;A=2.02
X,Y=sp.symbols('x y',positive=True);n_=sp.Rational(1,25)
def build(plain):
    d=sp.Float(A)*X**sp.Rational(-1,2)*sp.exp(-Y**2/(4*n_*X));U=(1-d,n_*sp.diff(d,Y));M=sp.Integer(1) if plain else 1/U[0]
    W=sp.diff(U[1],X)-sp.diff(U[0],Y);lap=lambda f:sp.diff(f,X,2)+sp.diff(f,Y,2);D=lambda f,*s:sp.diff(f,*s)
    Yy=U[0]*D(M,X)+U[1]*D(M,Y);X1,X2=M*U[0],M*U[1]
    c11=-2*n_*D(M,X,2)-D(X1,X)-Yy/2;c22=-2*n_*D(M,Y,2)-D(X2,Y)-Yy/2;c12=-4*n_*D(M,X,Y)-D(X1,Y)-D(X2,X)          # psi_x^2, psi_y^2, psi_x psi_y
    c0=(n_*lap(lap(M))+lap(Yy)+D(M,X)*D(W,Y)-D(M,Y)*D(W,X))/2
    return [sp.lambdify((X,Y),e,'numpy') for e in (M,c11,c22,c12,c0)]
F={p:build(p) for p in (True,False)}
def ops(L,n,par):
    # half line 0<y<L, mapped sine-type FD on stretched grid; par=odd (mean-flow symmetry) or even
    b=4.;t=(np.arange(1,n+1)-(0 if par=='odd' else .5))/(n+1-(0 if par=='odd' else .5));y=L*np.sinh(b*t)/np.sinh(b);return y
def mat(x,a,par,plain,n=500,Lw=None):
    w=np.sqrt(4*nu*x);L=Lw*w;N=n
    # C1 cubic Hermite elements in y on (0,L), clamped at L; odd: psi(0)=0, even: psi'(0)=0
    e=np.linspace(0,1,N+1);b=np.arcsinh(L/(1.*w));yg=w*np.sinh(b*e);g,gw=np.polynomial.legendre.leggauss(4);V=np.zeros((2*N+2,2*N+2),complex);Q=V.copy()
    f=[np.asarray(q(x,1e-300+0*yg)) for q in F[plain]]
    for i in range(N):
        h=yg[i+1]-yg[i];s=(g+1)/2;y=yg[i]+h*s;W=gw*h/2
        H=np.array([1-3*s**2+2*s**3,h*(s-2*s**2+s**3),3*s**2-2*s**3,h*(s**3-s**2)]);H1=np.array([-6*s+6*s**2,h*(1-4*s+3*s**2),6*s-6*s**2,h*(3*s**2-2*s)])/h;H2=np.array([-6+12*s,h*(-4+6*s),6-12*s,h*(6*s-2)])/h**2
        M,c11,c22,c12,c0=[np.broadcast_to(q(x,y),y.shape) for q in F[plain]];Lp=H2-a*a*H;I=np.arange(2*i,2*i+4)
        V[np.ix_(I,I)]+=nu*(Lp*W)@Lp.T
        Q[np.ix_(I,I)]+=nu*(Lp*W*M)@Lp.T+(H*W*(c11*a*a+c0))@H.T+(H1*W*c22)@H1.T+.5*((1j*a*H*W*c12)@H1.T).conj()+.5*((1j*a*H*W*c12)@H1.T).T   # Re(i a phi conj(phi'))
    keep=[j for j in range(2*N+2) if j not in ((0 if par=='odd' else 1),2*N,2*N+1)];return V[np.ix_(keep,keep)],Q[np.ix_(keep,keep)]
def mumax(x,a,par,plain,**k):
    V,Q=mat(x,a,par,plain,**k);Q=(Q+Q.conj().T)/2;d=1/np.sqrt(np.diag(V).real);V=V*d[:,None]*d;Q=Q*d[:,None]*d
    L=np.linalg.cholesky(V);C=sl.solve_triangular(L,sl.solve_triangular(L,Q,lower=True).conj().T,lower=True);return 1-np.linalg.eigvalsh((C+C.conj().T)/2)[0]
if __name__=='__main__':
    print('largest energy ratio mu (needs < 1-eta), structures up to y ~ x, a from 1/x to 6/w')
    print('%7s %6s | %8s %8s | %8s %8s'%('x','w','plain odd','plain even','M odd','M even'))
    for x in (48,100,200,400,800,1600,3200,6400,25600,1e5):
        w=np.sqrt(4*nu*x);al=np.exp(np.linspace(np.log(1/x),np.log(6/w),14));r=[]
        for plain in (True,False):
            for par in ('odd','even'): r.append(max(mumax(x,a,par,plain,n=90,Lw=x/w) for a in al))
        print('%7.0f %6.2f | %8.3f %8.3f | %8.4f %8.4f'%((x,w)+tuple(r)),flush=True)
