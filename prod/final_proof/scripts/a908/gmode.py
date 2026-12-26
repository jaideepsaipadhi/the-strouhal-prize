"""908: (909: smooth cut-off of the functionals, env FCUT=r0,r1) Fourier-in-theta vorticity of the global modes (gform.py) at arbitrary radii, and at angular nodes xi of the common map."""
import numpy as np,os
from scipy.interpolate import BSpline,make_interp_spline
NG=30                                                                             # angular Gauss nodes per cell: 7 aliased the Fourier coefficients with |m|>64
def geo(rho,xi,c0=2.8):
    r=np.exp(rho)[:,None];c=c0/np.sqrt(r);tg=np.pi/c;b=np.log(2*tg*np.log(2*tg*np.maximum(np.log(2*tg),1)))
    for _ in range(80): b=b-(np.sinh(b)/b-tg)/((b*np.cosh(b)-np.sinh(b))/b**2)
    sh,ch=np.sinh(b),np.cosh(b);g=sh/b;g1=(b*ch-sh)/b**2;g2=sh/b-2*ch/b**2+2*sh/b**3;b1=g/(2*g1);b2=b1*(g1**2-g*g2)/(2*g1**2);c1,c2=-c/2,c/4;z=xi[None];S,H=np.sinh(b*z),np.cosh(b*z);A=c/b;A1=c1/b-c*b1/b**2;A2=c2/b-2*c1*b1/b**2-c*b2/b**2+2*c*b1**2/b**3
    return r,A*S,c*H,c*b*S,A1*S+A*b1*z*H,c1*H+c*b1*z*S,A2*S+2*A1*b1*z*H+A*(b2*z*H+b1**2*z*z*S)
def Modes(tag='glob'):
    z=np.load('/tmp/w908/gmodes_%s.npz'%tag,allow_pickle=True)
    return Union([(str(t),int(i)) for t,i in z['parts']]) if 'parts' in z.files else Modes1(tag)
class Union:
    """functionals taken from several mode files (possibly on different grids); beta_i = .3 - lam_i"""
    def __init__(s,parts):
        s.M={t:Modes1(t) for t,_ in parts};s.p=parts;s.n=len(parts);s.lam=np.array([s.M[t].lam[i] for t,i in parts]);s.KH=max(m.KH for m in s.M.values());s.rmax=max(m.rk[-1] for m in s.M.values())
    def om(s,i,k,r,xi=None,G=None): t,j=s.p[i];return s.M[t].om(j,k,r,xi=xi,G=G)
    def fourier(s,i,k,r,M): t,j=s.p[i];return s.M[t].fourier(j,k,r,M)
class Modes1:
    def __init__(s,tag='glob'):
        z=np.load('/tmp/w908/gmodes_%s.npz'%tag);s.c=z['c'];s.lam=z['lam'];s.rk=z['rk'];s.nxi=int(z['nxi']);s.p=p=int(z['PD']);s.KH=int(z['KH']);s.n=len(s.lam);kn=np.log(s.rk);s.t=np.r_[[kn[0]]*p,kn,[kn[-1]]*p];s.tx=np.r_[[0.]*p,np.linspace(0,1,s.nxi+1),[1.]*p];s.nx=len(s.tx)-p-3
        g,w=np.polynomial.legendre.leggauss(NG);e=np.linspace(0,1,s.nxi+1);s.xi=(e[:-1,None]+np.diff(e)[:,None]*(g+1)/2).ravel();s.wx=(np.diff(e)[:,None]*w/2).ravel()
    def om(s,i,k,r,xi=None,G=None):
        """complex one-sided amplitude of the vorticity of mode i, harmonic k, at radii r and angular nodes xi (default: own Gauss nodes)"""
        xi=s.xi if xi is None else xi;G=geo(np.log(r),xi) if G is None else G;_,th,tx,txx,tr,trx,trr=G;o=np.zeros((len(r),len(xi)),complex)
        if k>s.KH: return o
        ins=r<s.rk[-1];c=s.c[i][:,:,0].astype(complex) if k==0 else (s.c[i][:,:,2*k-1]-1j*s.c[i][:,:,2*k])/2**.5;nx=s.nx;j=np.r_[-1,np.arange(nx),-1] if k%2==0 else np.r_[0,np.arange(nx),nx-1];F=np.zeros((c.shape[0],nx+2),complex);ok=j>=0;F[:,ok]=c[:,j[ok]];S=BSpline(s.t,F,s.p);rho=np.log(r[ins]);D={}
        for d1 in range(3):
            Sx=BSpline(s.tx,(S.derivative(d1) if d1 else S)(rho).T,s.p)
            for d2 in range(3-d1): D[d1,d2]=(Sx.derivative(d2) if d2 else Sx)(xi).T
        t=1/tx[ins];tr,txx,trx,trr=tr[ins],txx[ins],trx[ins],trr[ins];o[ins]=-(D[2,0]-2*tr*t*D[1,1]+(1+tr**2)*t**2*D[0,2]+(-(1+tr**2)*t**3*txx+(2*tr*t*trx-trr)*t)*D[0,1])/r[ins][:,None]**2
        if os.environ.get('FCUT'): a,b=[float(v) for v in os.environ['FCUT'].split(',')];x=np.clip((r-a)/(b-a),0,1);o*=(1-x**3*(10-15*x+6*x*x))[:,None]
        return o
    def fourier(s,i,k,r,M):
        """om_m(r), d om_m/dr, m=-M..M (r increasing)"""
        G=geo(np.log(r),s.xi);w=s.om(i,k,r,G=G)*s.wx*G[2];m=np.arange(1,M+1);o=np.zeros((2*M+1,len(r)),complex);th=G[1]
        for a in range(len(r)):
            if k%2==0: v=(-1j/np.pi)*(np.sin(np.outer(m,th[a]))@w[a]);o[M+1:,a]=v;o[:M,a]=-v[::-1]
            else: v=(1/np.pi)*(np.cos(np.outer(m,th[a]))@w[a]);o[M+1:,a]=v;o[:M,a]=v[::-1];o[M,a]=w[a].sum()/np.pi
        q,I=np.unique(r,return_index=True);d=make_interp_spline(q,o[:,I].T,k=5).derivative()(r).T;return o,d
