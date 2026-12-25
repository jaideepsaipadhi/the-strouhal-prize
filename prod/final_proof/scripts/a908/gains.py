"""908: size of the explicit part X c = sum c_i beta_i^(1/2) x_i of the right inverse on the whole exterior, |c|=1: L2 (k!=0), weighted L2 (k=0), L4(space-time), grad L2; and |dOm|.
 interior on g1 (all harmonics), exterior from the outer splines (|k|<=3).  usage: gains.py [disc]"""
import sys;sys.path.insert(0,'../a894');sys.path.insert(0,'.')
from common import *
from gext import load
from scipy.interpolate import BSpline
import scipy.fft as sf
DISC=len(sys.argv)>1;MZ=np.load('/tmp/w907/c2d_full.npz');n=21;be=np.sqrt(float(MZ['eta'])-MZ['lam'][:n]);OD='/tmp/w907/all_full' if DISC else '/tmp/w907/all_glob'
C=gc._core_for(SPEC0%1);M=C.M;nodes=np.asarray(C.basis.nodes);g,gw=np.polynomial.legendre.leggauss(8);rq=np.concatenate([(a+b)/2+(b-a)/2*g for a,b in zip(nodes[:-1],nodes[1:])]);wq=np.concatenate([(b-a)/2*gw for a,b in zip(nodes[:-1],nodes[1:])]);NT,NH=20,384;mv=np.arange(-M,M+1);E=[np.asarray(C.basis.eval(rq,d)).T for d in range(2)]
W1=(rq*wq*2*np.pi/NH/NT)[None,None,:]*np.ones((NT,NH,1));f=[];dO=[]
for i in range(n):
    z=np.load(OD+'/x_%02d.npz'%i);c=z['c'];K=(c.shape[0]-1)//2;dO.append(float(z['dOm']));KK=9;c=c[K-KK:K+KK+1];ur=1j*mv[None,:,None]*np.einsum('kmj,jq->kmq',c,E[0],optimize=True)/rq;ut=-np.einsum('kmj,jq->kmq',c,E[1],optimize=True);o=[]
    for a in (ur,ut):
        A=np.zeros((NT,NH,len(rq)),complex);B=np.zeros((2*KK+1,NH,len(rq)),complex);np.add.at(B,(slice(None),mv%NH),a);A[np.arange(-KK,KK+1)%NT]=B;o.append((sf.ifftn(A,axes=(0,1),workers=2)*NT*NH).real.astype(np.float32))
    f.append(be[i]*np.array(o))
f=np.array(f).reshape(n,2,-1);w=W1.reshape(-1).astype(np.float64);rr=np.broadcast_to(rq,(NT,NH,len(rq))).reshape(-1)
if not DISC:
    G,_=load('a');X=np.load('/tmp/w908/Xout.npz')['X'];rho=np.concatenate([np.linspace(np.log(48),np.log(300),420),np.linspace(np.log(300),np.log(1500),260)[1:],np.linspace(np.log(1500),np.log(1e5)-1e-9,80)[1:]]);xi=(np.arange(90)+.5)/90;r,th,tx,_,tr,_,_=G.geo(rho,xi);wr=np.gradient(rho);wa=2*wr[:,None]/90*r**2*tx/NT                      # factor 2: both half planes
    Br=[BSpline(G.t,np.eye(G.NR),5).derivative(d)(rho) if d else BSpline(G.t,np.eye(G.NR),5)(rho) for d in range(2)];Bx=[BSpline(G.tx,np.eye(G.NX),5).derivative(d)(xi) if d else BSpline(G.tx,np.eye(G.NX),5)(xi) for d in range(2)];tau=2*np.pi*np.arange(NT)/NT;fo=[]
    for i in range(n):
        u=np.zeros((2,NT)+th.shape,np.float32)
        for k in range(G.K+1):
            F=G.full(k,G.get(X[i],k));Px=Br[0]@F@Bx[1].T;Pr=Br[1]@F@Bx[0].T;a,b=Px/tx/r,-Pr/r+tr/tx/r*Px;e=np.exp(1j*k*tau)[:,None,None]*(2 if k else 1);u[0]+=(e*a).real;u[1]+=(e*b).real
        fo.append(be[i]*u)
    fo=np.array(fo).reshape(n,2,-1);f=np.concatenate([f,fo],2);w=np.concatenate([w,np.broadcast_to(wa,(NT,)+wa.shape).reshape(-1)]);rr=np.concatenate([rr,np.broadcast_to(r,(NT,)+wa.shape).reshape(-1)])
dO=np.array(dO)*be;print('space-time points %.1fM ; |dOm part| = %.2f'%(len(w)/1e6,np.linalg.norm(dO)))
CH=200000;NP=len(w);w=w.astype(np.float32)
def Gm(R):
    A=np.zeros((n,n))
    for s in range(0,NP,CH): q=f[:,:,s:s+CH]*np.sqrt(w[s:s+CH]*(rr[s:s+CH]<R));q=q.reshape(n,-1);A+=q@q.T
    return np.linalg.eigvalsh(A)[-1]**.5
print('L2 gain (r<48) %.1f'%Gm(48),'' if DISC else ' ; r<200 %.1f ; r<1000 %.1f'%(Gm(200),Gm(1000)))
def l4(t):
    v=0.;gr=np.zeros(n);t=t.astype(np.float32)
    for s in range(0,NP,CH): F=f[:,:,s:s+CH];u=np.tensordot(t,F,1);q=(u**2).sum(0);v+=float((w[s:s+CH]*q*q).sum(dtype=np.float64));gr+=F.reshape(n,-1)@(u*(w[s:s+CH]*q)).ravel()
    return v**.25,gr
best=0;rng=np.random.default_rng(0)
for s in range(6):
    t=rng.normal(size=n) if s else np.eye(n)[0];t/=np.linalg.norm(t);o=0
    for it in range(60):
        v,gr=l4(t);t=gr/np.linalg.norm(gr)
        if abs(v-o)<1e-4*v: break
        o=v
    if v>best: best,tb=v,t
print('L4 gain of the explicit part: %.1f'%best,' maximiser',tb.round(2))
u=np.tensordot(tb.astype(np.float32),f,1);q=w*(u**2).sum(0)**2;print('where its L4 norm sits: '+' '.join('%g-%g:%.3f'%(a,b,q[(rr>=a)&(rr<b)].sum()/q.sum()) for a,b in ((1,3),(3,10),(10,20),(20,30),(30,48),(48,80),(80,150),(150,400),(400,1e6))));print('max |u| %.1f'%np.sqrt((u**2).sum(0).max()))
np.savez('/tmp/w908/gains%s.npz'%('_disc' if DISC else ''),tb=tb,best=best)
