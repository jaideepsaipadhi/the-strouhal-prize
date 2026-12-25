"""907: steady (k=0) far wake with the material multiplier, strength eps = e0*x.  Frozen station x, orbit symmetry class (psi odd in y), Gaussian wake d = 2.02 x^-1/2 e^{-y^2/4nu x}.
 Q(u) = nu|grad u|^2 + int u.Su + eps(|U d_x u|^2 - |u.grad U|^2) (Lemma M, operator L; viscous commutator bounded separately by 2 eps|S| nu|grad u|^2, listed).
 mu = largest value of 1 - Q/(nu|grad u|^2) over y-profiles and wavenumbers a in [0.3/x, 6/w].  Also the scale-invariant bound c: Q >= .5 nu|grad u|^2 + (c/x)|u|^2 ."""
from farform import *
def extra(x,a,n=90):
    w=np.sqrt(4*nu*x);L=x;b=np.arcsinh(L/w);yg=w*np.sinh(b*np.linspace(0,1,n+1));g,gw=np.polynomial.legendre.leggauss(4);T=np.zeros((2*n+2,2*n+2));E=T.copy()
    for i in range(n):
        h=yg[i+1]-yg[i];s=(g+1)/2;y=yg[i]+h*s;W=gw*h/2;H=np.array([1-3*s**2+2*s**3,h*(s-2*s**2+s**3),3*s**2-2*s**3,h*(s**3-s**2)]);H1=np.array([-6*s+6*s**2,h*(1-4*s+3*s**2),6*s-6*s**2,h*(3*s**2-2*s)])/h;I=np.ix_(range(2*i,2*i+4),range(2*i,2*i+4))
        d=A*x**-.5*np.exp(-y*y/w**2);U=1-d;Uy=2*y/w**2*d;E[I]+=(H1*W)@H1.T+a*a*(H*W)@H.T;T[I]+=a*a*((H1*W*U*U)@H1.T+a*a*(H*W*U*U)@H.T)-a*a*(H*W*Uy**2)@H.T
    keep=[j for j in range(2*n+2) if j not in (0,2*n,2*n+1)];k=np.ix_(keep,keep);return T[k],E[k]
def low(Q,V):
    d=1/np.sqrt(np.diag(V).real);return sl.eigvalsh((Q+Q.conj().T)/2*d[:,None]*d,V*d[:,None]*d,subset_by_index=[0,0])[0]
print('%8s | mu for e0=0, .01, .03, .06 (eps=e0 x) | 2 eps max|S| | c with e0=.03'%'x')
for x in (48,100,200,400,1000,4000,20000,1e5):
    w=np.sqrt(4*nu*x);al=np.exp(np.linspace(np.log(.3/x),np.log(6/w),16));m={e:-9 for e in (0,.01,.03,.06)};c=9e9
    for a in al:
        V,Q=mat(x,a,'odd',True,n=90,Lw=x/w);T,E=extra(x,a)
        for e in m: m[e]=max(m[e],1-low(Q+e*x*T,V))
        c=min(c,x*low(Q+.03*x*T-.5*V,E+0j))
    print('%8.0f | '%x+' '.join('%.3f'%v for v in m.values())+' |  '+' '.join('%.2f'%(2*e*x*A*.8578/2/(.4*x)) for e in (.01,.03,.06))+' | %.4f'%c,flush=True)
