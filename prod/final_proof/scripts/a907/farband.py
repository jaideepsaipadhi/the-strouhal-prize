"""907: harmonics k>=1 in the far wake.  L u = (ik Om + U.grad)u + u.grad U - nu lap u, frozen at station x, u = perp grad(phi(y)e^{iax}).
 With J = 1 + i g(k Om + D_x), g real bounded:  Re<Lu,Ju> = P + g(a) R,
   P = nu|grad u|^2 + a Im int U' phi conj(phi') - s_t|u|^2 ,   R = int (k Om + a U)(|phi'|^2+a^2|phi|^2) + (a/2) int U''|phi|^2 .
 s_t = worst-case strain of the oscillating street at x (enters as -s_t(1+|g|)|u|^2 ).
 For every a: least number of directions with P+gR < eta nu|grad u|^2 over |g|<=gmax.  Complex modes per unit length = int da/2pi n(a)."""
import sys;sys.path.insert(0,'.')
from wfield import *
import scipy.linalg as sl
fi=np.where(np.isfinite(X)&(X<=2000.1))[0]
def prof(x0):
    i=fi[np.argmin(abs(X[fi]-x0))];return X[i],Y[i],U1[i]
def fit(x0):                                              # Gaussian fit of the mean deficit: height d0 and width w (F=d0 w sqrt(pi))
    x,y,u=prof(x0);d=1-u;d0=d.max();o=np.argsort(y);F_=np.trapezoid(np.clip(d[o],0,None)*(abs(y[o])<5*np.sqrt(4*nu*x)),y[o]);return x,d0,F_/(d0*np.sqrt(np.pi))
STR=lambda x:np.interp(x,[39,48,64,83,114,156,215,300,400,2000],[.030,.0266,.0222,.0179,.0124,.0072,.0033,.0012,.0004,0.])   # ~ k=1 amplitude, scaled to max_t|S|-mean at x=39
def mats(d0,w,a,par,N=70,Lw=14):
    e=np.linspace(0,1,N+1);yg=w*np.sinh(np.arcsinh(Lw)*e);g,gw=np.polynomial.legendre.leggauss(4);n=2*N+2;Vg=np.zeros((n,n));K0=Vg.copy();E0=Vg.copy();R2=Vg.copy();C=Vg.copy()
    for i in range(N):
        h=yg[i+1]-yg[i];s=(g+1)/2;y=yg[i]+h*s;W=gw*h/2;I=np.arange(2*i,2*i+4);ix=np.ix_(I,I)
        H=np.array([1-3*s**2+2*s**3,h*(s-2*s**2+s**3),3*s**2-2*s**3,h*(s**3-s**2)]);H1=np.array([-6*s+6*s**2,h*(1-4*s+3*s**2),6*s-6*s**2,h*(3*s**2-2*s)])/h;H2=np.array([-6+12*s,h*(-4+6*s),6-12*s,h*(6*s-2)])/h**2
        d=d0*np.exp(-(y/w)**2);U_=1-d;Up=2*y/w**2*d;Upp=(2/w**2-4*y*y/w**4)*d;Lp=H2-a*a*H
        Vg[ix]+=(Lp*W)@Lp.T;E=(H1*W)@H1.T+a*a*(H*W)@H.T;E0[ix]+=E;R2[ix]+=a*((H1*W*U_)@H1.T+a*a*(H*W*U_)@H.T)+.5*a*(H*W*Upp)@H.T;C[ix]+=a*(H*W*Up)@H1.T     # C_ij = a int U' h_i h_j'
    keep=[j for j in range(n) if j not in ((0 if par=='odd' else 1),n-2,n-1)];k=np.ix_(keep,keep);S=(C[k]-C[k].T)/2j                     # Im(phi conj phi') hermitian
    return Vg[k],E0[k],R2[k],S
def nneg(d0,w,a,k,par,st,eta,gs):
    V,E,R2,S=mats(d0,w,a,par);D=1/np.sqrt(np.diag(V));Z=lambda A:A*D[:,None]*D;V,E,R2,S=map(Z,(V,E,R2,S));R=k*Om*E+R2;P=(1-eta)*nu*V+S-st*E;b=None
    for g in gs:
        n=(sl.eigh(P+g*R-st*abs(g)*E,V,eigvals_only=True,subset_by_index=[0,7])<0).sum()
        if b is None or n<b[0]: b=(n,g)
        if n==0: break
    return b
if __name__=='__main__':
    eta=float(sys.argv[1]) if len(sys.argv)>1 else .3;gm=float(sys.argv[2]) if len(sys.argv)>2 else .5;G0=[0.];Gs=[0.]+[s*q*gm for q in (.1,.2,.4,.7,1.) for s in (1,-1)]
    print('eta %.2f, |g|<=%.1f.  n1 = complex modes per unit x, plain J ; n2 = with the characteristic multiplier'%(eta,gm));tot={}
    xs=(48,64,83,114,156,215,295)
    for k in (1,2,3,4):
        par='even' if k%2 else 'odd';row=[]
        for x0 in xs:
            x,d0,w=fit(x0);st=STR(x);al=np.concatenate([-np.linspace(.02,3.2/w+.02,25)[::-1],np.linspace(.02,3.2/w+.02,25)]);al=np.unique(np.concatenate([al,-k*Om*np.linspace(.8,1.4,13)]))
            c1=np.array([nneg(d0,w,a,k,par,st,eta,G0)[0] for a in al]);c2=np.array([nneg(d0,w,a,k,par,st,eta,Gs)[0] if c else 0 for a,c in zip(al,c1)])
            row.append((x,w,np.trapezoid(c1,al)/2/np.pi,np.trapezoid(c2,al)/2/np.pi,(al[c2>0].min() if c2.any() else 0,al[c2>0].max() if c2.any() else 0)))
        q=np.array([r[:4] for r in row]);tot[k]=(np.trapezoid(q[:,2],q[:,0]),np.trapezoid(q[:,3],q[:,0]))
        print('k=%d (%s): '%(k,par)+' | '.join('x=%.0f w=%.1f n1 %.3f n2 %.4f a[%.2f,%.2f]'%(r[0],r[1],r[2],r[3],*r[4]) for r in row),flush=True)
        print('     modes for 48<x<295: plain %.1f, characteristic %.1f'%tot[k],flush=True)
