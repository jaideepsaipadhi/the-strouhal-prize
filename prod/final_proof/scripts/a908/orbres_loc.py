"""908: residual functional of the orbit itself, r(z) = <F(ubar), z>, in the dual energy norm |z|^2 = eta nu |grad z|^2 + C0 sum_{k!=0}|z_k|^2 (no-slip test fields vanishing at r=48),
 on a radial test space FINER than the orbit's (degree-7 splines, every element split), with all harmonics |k|<=K2 and orders |m|<=M2.   env g6.   usage: orbres.py K2 M2 split"""
import sys;sys.path.insert(0,'../a894')
from common import *
import scipy.linalg as sl
from scipy.interpolate import BSpline
K2,M2,SP=map(int,sys.argv[1:4]);nu=.04;K=16;zz=np.load(__import__('os').environ.get('ORB',OUT+'/orbit_K16.npz'));cb=padK(zz['c'],K);Om=float(zz['Om']);C=gc._core_for(SPEC%K);M=C.M;nd=np.asarray(C.basis.nodes,float);log=lambda *a:print(*a,flush=True);P=7;ETA,C0=.3,float(__import__('os').environ.get('C0','.002'))
br=np.concatenate([a+(b-a)*np.arange(SP)/SP for a,b in zip(nd[:-1],nd[1:])]+[[nd[-1]]]);t=np.r_[[br[0]]*(P+1),br[1:-1],[br[-1]]*(P+1)];n=len(t)-P-1;gx,gw=np.polynomial.legendre.leggauss(10);rq=(br[:-1,None]+np.diff(br)[:,None]*(gx+1)/2).ravel();wq=(np.diff(br)[:,None]*gw/2).ravel()
from scipy.interpolate import make_interp_spline
_b=BSpline(t,np.eye(n),P);Bs=[(_b.derivative(d) if d else _b)(rq).T for d in range(3)]
Bs=[b[2:-2] for b in Bs];n0=n-4;ir=1/rq;W=2*np.pi*rq*wq;log('elements %d, test splines %d, quadrature %d ; test harmonics <=%d, orders <=%d'%(len(nd)-1,n0,len(rq),K2,M2))
kv=1j*np.arange(0,K2+1)[:,None,None];mv=np.arange(-M2,M2+1)[None,:,None];pad=lambda a:np.pad(a,((K2-K,K2-K),(M2-M,M2-M),(0,0)))
R0=np.zeros((K2+1,2*M2+1,n0),complex);L2=np.zeros((K2+1,2*M2+1));t0=time.time();CH=20
for s in range(0,len(rq),CH):
    r=rq[s:s+CH];w=W[s:s+CH];ri=1/r;ps=[np.einsum('kmj,qj->kmq',cb,np.asarray(C.basis.eval(r,d)),optimize=True) for d in range(4)];ur,ut,z,z1=[a+b for a,b in zip(C._derive(ps,r),C.base_fields(r))];pr=lambda a,b:gf.product(a,b,K2,M2,real=True);p1,p2=pr(z,ut)[K2:],pr(z,ur)[K2:];ur,ut,z,z1=[pad(a) for a in (ur,ut,z,z1)]
    Fr=-p1+Om*kv*ur[K2:]+nu*1j*mv*z[K2:]*ri;Ft=p2+Om*kv*ut[K2:]-nu*z1[K2:]
    Lk=globals().setdefault('LOC',{});R0+=np.einsum('kmq,jq->kmj',Fr*np.conj(1j*mv)*ri*w,Bs[0][:,s:s+CH],optimize=True)-np.einsum('kmq,jq->kmj',Ft*w,Bs[1][:,s:s+CH],optimize=True)
log('rows %.0fs'%(time.time()-t0));E=np.zeros((K2+1,2*M2+1));EH=E.copy()
for m in range(M2+1):
    X=(m*(Bs[1]*ir-Bs[0]*ir**2),Bs[2],(m*m*Bs[0]*ir-Bs[1])*ir,m*(Bs[1]-Bs[0]*ir)*ir);GH=sum((v*W)@v.T for v in X);GL=sum((v*W)@v.T for v in (m*Bs[0]*ir,Bs[1]))
    if m==0: GH=GH+1e-14*np.trace(GH)*np.eye(n0)
    for c0,ks in ((0.,[0]),(C0,range(1,K2+1))):
        f=sl.cho_factor(ETA*nu*GH+c0*GL+1e-15*np.trace(GH)*nu*np.eye(n0));fh=sl.cho_factor(nu*GH+1e-15*np.trace(GH)*nu*np.eye(n0))
        for k in ks:
            for sg in ((m,-m) if m else (0,)):
                v=R0[k,M2+sg];q=2. if k else 1.;E[k,M2+sg]=q*(v.conj()@sl.cho_solve(f,v)).real;EH[k,M2+sg]=q*(v.conj()@sl.cho_solve(fh,v)).real
ed=[1,1.1,1.25,1.5,2,3,5,8,12,18,25,35,45,47,48.001];dens=np.zeros((K2+1,len(ed)-1))
for m in range(0,41):
    X=(m*(Bs[1]*ir-Bs[0]*ir**2),Bs[2],(m*m*Bs[0]*ir-Bs[1])*ir,m*(Bs[1]-Bs[0]*ir)*ir);LL=(m*Bs[0]*ir,Bs[1]);GH=sum((v*W)@v.T for v in X);GL=sum((v*W)@v.T for v in LL)
    if m==0: GH=GH+1e-14*np.trace(GH)*np.eye(n0)
    for k in range(0,6):
        c0=C0 if k else 0.;f=sl.cho_factor(ETA*nu*GH+c0*GL+1e-15*np.trace(GH)*nu*np.eye(n0))
        for sg in ((m,-m) if m else (0,)):
            x=sl.cho_solve(f,R0[k,M2+sg]);e=ETA*nu*sum(abs(x@v)**2 for v in X)+c0*sum(abs(x@v)**2 for v in LL);e=e*W*(2 if k else 1);dens[k]+=[e[(rq>=a)&(rq<b)].sum() for a,b in zip(ed,ed[1:])]
print('energy of the error (dual) by radius, |m|<=40, k=0..5; edges',ed)
for k in range(6): print('k',k,' '.join('%.1e'%v**.5 for v in dens[k]))
log('|F(ubar)| in the dual norm: %.3e   (pure nu|grad|^2 norm: %.3e)'%(E.sum()**.5,EH.sum()**.5));log('by harmonic: '+' '.join('%d:%.1e'%(k,E[k].sum()**.5) for k in range(K2+1)))
am=abs(np.arange(-M2,M2+1));log('by |m|: '+' '.join('%d-%d:%.1e'%(a,b,E[:,(am>=a)&(am<b)].sum()**.5) for a,b in ((0,8),(8,16),(16,32),(32,64),(64,128),(128,200),(200,240),(240,273),(273,320),(320,1000))))
np.savez('/tmp/w908/orbres_%d_%d_%d.npz'%(K2,M2,SP),E=E,EH=EH);log('ALLDONE')
