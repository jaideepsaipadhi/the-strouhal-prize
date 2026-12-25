"""908: residual of the glued flow (g6 orbit for r<48, outer splines for r>48) on test fields that do NOT vanish at r=48: the interface part of |F(ubar)|_{Z'}.
 rho(chi) for chi = L_d(r) e^{im th}, cubic Hermite lifts on [47,48] and [48,49], weak form on both sides, no boundary terms; dual norm of the resulting trace functional in the radial H-metric (eta nu |grad|^2 + C0).
 usage: ring.py ORBIT OUTERTAG       env g6"""
import sys;sys.path.insert(0,'../a894')
from common import *
from scipy.interpolate import BSpline
import scipy.linalg as sl
nu=.04;ETA,C0=.3,.002;zz=np.load(sys.argv[1]);cb=zz['c'];K=(cb.shape[0]-1)//2;Om=float(zz['Om']);C=gc._core_for(SPEC%1);M=C.M;KO=8;c=cb[K-KO:K+KO+1];m=np.arange(-M,M+1);gx,gw=np.polynomial.legendre.leggauss(12);log=lambda *a:print(*a,flush=True)
def inner(r):
    ri=1/r;mm=m[None,:,None];p=[np.einsum('kmj,qj->kmq',c,np.asarray(C.basis.eval(r,d)),optimize=True) for d in range(3)];o=[1j*mm*p[0]*ri,-p[1],-(p[2]+p[1]*ri-mm**2*p[0]*ri**2)]
    for a,q in zip(o,C.base_fields(r)): a[KO]+=q[1]
    return o
b=np.load('/tmp/w908/base_%s.npz'%sys.argv[2]);p_=int(b['tpd']);kn=np.log(b['rk']);n0=int(b['nxi']);c0=float(b['c0'])
def outer(r,N=2048):
    tx=np.r_[[0.]*p_,np.linspace(0,1,n0+1),[1.]*p_];NX=len(tx)-p_-1;nx=NX-2;je=np.r_[-1,np.arange(nx),-1];jo=np.r_[0,np.arange(nx),nx-1];th=np.pi*(np.arange(N)+.5)/N;E=np.exp(-1j*np.outer(m,th));out=[np.zeros((2*KO+1,2*M+1,len(r)),complex) for _ in range(3)];off=0
    for k in range(len(b['nend'])):
        nk=int(b['nend'][k]);tt=np.r_[[kn[0]]*p_,kn[:nk+1],[kn[nk]]*p_];NRk=len(tt)-p_-1;q=b['c'][off:off+NRk*nx].reshape(NRk,nx);off+=NRk*nx
        if k>KO: break
        F=np.zeros((NRk,NX),complex);j=je if k%2==0 else jo;ok=j>=0;F[:,ok]=q[:,j[ok]];S=BSpline(tt,F,p_)
        # polar derivatives at fixed theta through the angular map, by exact chain rule (geo of osg2)
        for iq,R in enumerate(r):
            rho=np.log(R);cc=c0/np.sqrt(R);tg=np.pi/cc;bb=np.log(2*tg*np.log(2*tg*max(np.log(2*tg),1)))
            for _ in range(80): bb=bb-(np.sinh(bb)/bb-tg)/((bb*np.cosh(bb)-np.sinh(bb))/bb**2)
            xi=np.clip(np.arcsinh(th*bb/cc)/bb,0,1);sh,ch=np.sinh(bb),np.cosh(bb);g=sh/bb;g1=(bb*ch-sh)/bb**2;g2=sh/bb-2*ch/bb**2+2*sh/bb**3;b1=g/(2*g1);b2=b1*(g1**2-g*g2)/(2*g1**2);c1,c2=-cc/2,cc/4;s_,h_=np.sinh(bb*xi),np.cosh(bb*xi);A=cc/bb;A1=c1/bb-cc*b1/bb**2;A2=c2/bb-2*c1*b1/bb**2-cc*b2/bb**2+2*cc*b1**2/bb**3
            t_x=cc*h_;txx=cc*bb*s_;tr=A1*s_+A*b1*xi*h_;trx=c1*h_+cc*b1*xi*s_;trr=A2*s_+2*A1*b1*xi*h_+A*(b2*xi*h_+b1**2*xi*xi*s_);t=1/t_x
            D={(d1,d2):(lambda s:(s.derivative(d2) if d2 else s)(xi))(BSpline(tx,(S.derivative(d1) if d1 else S)(rho),p_)) for d1 in range(3) for d2 in range(3-d1)}
            pt=t*D[0,1];pr=D[1,0]-tr*pt;om=-(D[2,0]-2*tr*t*D[1,1]+(1+tr**2)*t**2*D[0,2]+(-(1+tr**2)*t**3*txx+(2*tr*t*trx-trr)*t)*D[0,1])/R**2;f=[pt/R,-pr/R,om]
            sg=(-1,1,-1) if k%2==0 else (1,-1,1)                     # parity in theta: k even: u_r even?  psi odd -> u_r=psi_th even, u_t odd, om odd ; k odd: psi even
            sg=(1,-1,-1) if k%2==0 else (-1,1,1)
            for a in range(3): v=(E@f[a]+sg[a]*(np.conj(E)@f[a]))/(2*N);out[a][KO+k,:,iq]=v
    for a in range(3):
        for k in range(1,KO+1): out[a][KO-k]=np.conj(out[a][KO+k][::-1])
    ip,im_=M+1,M-1;out[0][KO,ip]+=.5;out[0][KO,im_]+=.5;out[1][KO,ip]-=1/2j;out[1][KO,im_]+=1/2j;return out                       # e1 = (cos, -sin)
def rows(f,r,w,L):
    ur,ut,z=f;p1,p2=gf.product(z,ut,KO,M,real=True),gf.product(z,ur,KO,M,real=True);kv=1j*np.arange(-KO,KO+1)[:,None,None];Fr,Ft=Om*kv*ur-p1,Om*kv*ut+p2;mm=m[None,:,None];W=2*np.pi*r*w;o=[]
    for l0,l1,l2 in L: o.append(((Fr*np.conj(1j*mm)*l0/r-Ft*l1-nu*z*(l2+l1/r-mm**2*l0/r**2))*W).sum(2))
    return np.array(o)
def herm(x,side):                                                 # value-1 and slope-1 cubic lifts at 48, x in [0,1] distance from 48
    s=-1. if side=='in' else 1.;return [(1-3*x**2+2*x**3,s*(-6*x+6*x**2),-6+12*x),(s*(x-2*x**2+x**3),1-4*x+3*x**2,s*(-4+6*x))]
x=(gx+1)/2;w=gw/2;Ri=rows(inner(48-x),48-x,w,herm(x,'in'));fo=outer(48+x);Ro=rows(fo,48+x,w,herm(x,'out'));rho=Ri+Ro                                      # (2, 2KO+1, 2M+1)
fi=inner(np.array([48.]));f0=outer(np.array([48.+1e-9]));log('jumps at r=48 (rms over m) by k: u_r '+' '.join('%.0e'%np.linalg.norm(fi[0][KO+k]-f0[0][KO+k]) for k in range(KO+1))+' | u_t '+' '.join('%.0e'%np.linalg.norm(fi[1][KO+k]-f0[1][KO+k]) for k in range(KO+1)))
# dual norm of a trace functional
P=5;br=np.r_[1+47*(np.linspace(0,1,40))**1.,48+np.r_[.25,.5,1,1.5,2.2,3,4,5.5,7.5,10,14,20,28,40,60,90,140,220]];br=np.unique(np.r_[br,48-np.r_[.15,.35,.7]]);t=np.sort(np.r_[[1.]*P,br,[48.]*(P-2),[br[-1]]*P]);n=len(t)-P-1;q=(br[:-1,None]+np.diff(br)[:,None]*(gx+1)/2).ravel();wq=(np.diff(br)[:,None]*gw/2).ravel();B=BSpline(t,np.eye(n),P);Bd=[(B.derivative(d) if d else B)(q).T[2:-2] for d in range(3)];e0,e1=B(48.)[2:-2],B.derivative(1)(48.)[2:-2];ir=1/q;Wq=2*np.pi*q*wq;tot=np.zeros(KO+1);bm=np.zeros(M+1)
for mm in range(M+1):
    X=(mm*(Bd[1]*ir-Bd[0]*ir**2),Bd[2],(mm*mm*Bd[0]*ir-Bd[1])*ir,mm*(Bd[1]-Bd[0]*ir)*ir);GH=sum((v*Wq)@v.T for v in X);GL=sum((v*Wq)@v.T for v in (mm*Bd[0]*ir,Bd[1]))
    for cc,ks in ((0.,[0]),(C0,range(1,KO+1))):
        f=sl.cho_factor(ETA*nu*GH+cc*GL+1e-15*np.trace(GH)*np.eye(len(GH)));Z=sl.cho_solve(f,np.array([e0,e1]).T);G2=np.array([e0,e1])@Z
        for k in ks:
            for s in ((mm,-mm) if mm else (0,)): v=rho[:,KO+k,M+s];e=(np.conj(v)@G2@v).real*(2 if k else 1);tot[k]+=e;bm[mm]+=e
log('interface part of |F(ubar)|_Z\' = %.2e ; by harmonic '%tot.sum()**.5+' '.join('%d:%.1e'%(k,v**.5) for k,v in enumerate(tot)));log('by |m|: '+' '.join('%d-%d:%.1e'%(a,b_,bm[a:b_].sum()**.5) for a,b_ in ((0,4),(4,16),(16,48),(48,100),(100,273))))
