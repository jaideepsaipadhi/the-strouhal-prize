"""907: energy modes on the disc 1<r<48 (no-slip at both circles), per harmonic k, in the parity class of the orbit, on the solver's own grid g1.
 maximise  int(-phi.S_mean phi + st|phi|^2)  against  V_k = nu|grad phi|^2 + kap_k|phi|^2,  st = max_t |S(t)-S_mean|.   usage: emodes.py K NEV MX ks"""
import sys;sys.path.insert(0,'../a894')
from common import *
import scipy.linalg as sl
from scipy.sparse.linalg import LinearOperator,eigsh
KO_,NEV,MX=int(sys.argv[1]),int(sys.argv[2]),int(sys.argv[3]);ks=[int(a) for a in sys.argv[4].split(',')]
z=np.load(OUT+'/orbit_K%d.npz'%KO_);Kc=(z['c'].shape[0]-1)//2;c=z['c'] if z['c'].ndim==3 else None
if c is None or c.shape[0]!=2*KO_+1: c=padK(z['c'],KO_)
K=KO_;C=gc._core_for(SPEC%1);M=C.M;nu,Om=.04,float(z['Om']);n=C.n;rq,wq=np.asarray(C.rq),np.asarray(C.wq);ir=1/rq;NH=512;m0=np.arange(-M,M+1)[:,None];E=[np.asarray(C.basis.eval(rq,d)).T for d in range(3)]
def g(H,m): Z=np.zeros((1024,H.shape[1]),complex);Z[m%1024]=H;return (np.fft.ifft(Z,axis=0)*1024)[::2]
def strain(t):
    P=[sum(np.exp(1j*k*t)*(c[K+k]@e) for k in range(-K,K+1)) for e in E]
    for q,b in enumerate((rq-2+1/rq,1-1/rq**2,2/rq**3)): P[q][M+1]+=b/2j;P[q][M-1]-=b/2j
    p0,p1,p2=P;err=1j*m0*(p1*ir-p0*ir**2);ert=.5*(-p2+p1*ir-m0**2*p0*ir**2);return g(err,m0[:,0]).real,g(ert,m0[:,0]).real
T=[strain(2*np.pi*j/24) for j in range(24)];Sr,St=[sum(a[i] for a in T)/24 for i in (0,1)];st=np.max([np.hypot(a[0]-Sr,a[1]-St) for a in T],0);W=2*np.pi*rq*wq;sq=np.sqrt(W/NH)
bc_=np.array([np.asarray(C.basis.eval(np.array([r0]),d))[0] for r0 in (1.,float(C.basis.nodes[-1])) for d in (0,1)]);N0=sl.null_space(bc_,rcond=1e-12)
out={}
for k in ks:
    odd=(k%2==0);kap=.3*nu*(k*Om)**2/1.05**2;ms=np.arange(1 if odd else 0,MX+1);F=[]
    for m in ms:
        ur=m*E[0]*ir;ut=E[1];dr=m*(E[1]*ir-E[0]*ir**2);dt=E[2];X=[N0.T@v for v in (dr,dt,(m*ur-ut)*ir,(m*ut-ur)*ir)];G=nu*sum((v*W)@v.T for v in X)+kap*sum((v*W)@v.T for v in (N0.T@ur,N0.T@ut))
        w,V=np.linalg.eigh(G);keep=w>1e-11*w.max();F.append((N0@V[:,keep]/np.sqrt(w[keep])).T)
    Ur=[m*(f@E[0])*ir for m,f in zip(ms,F)];Ut=[f@E[1] for f in F];of=np.r_[0,np.cumsum([f.shape[0] for f in F])];ph=-1j if odd else 1.          # psi = sum f_m sin or cos ; coefficient of e^{im th}: ph f/2
    nf=[1. if m==0 else 2**-.5 for m in ms]                                                                                             # so that sum over +-m of |c|^2 = |f|^2
    def fld(x):
        a=np.zeros((NH//2+1,len(rq)),complex);b=a.copy()
        for i,m in enumerate(ms): v=x[of[i]:of[i+1]]*nf[i];a[m]=1j*ph*(v@Ur[i]);b[m]=-ph*(v@Ut[i])
        return np.fft.irfft(a,NH,axis=0)*NH*sq,np.fft.irfft(b,NH,axis=0)*NH*sq
    def adj(p,q):
        A,B=np.fft.rfft(p*sq,axis=0),np.fft.rfft(q*sq,axis=0);o=np.zeros(of[-1])
        for i,m in enumerate(ms): o[of[i]:of[i+1]]=((np.conj(1j*ph)*A[m])@Ur[i].T-(np.conj(ph+0j)*B[m])@Ut[i].T).real*(1 if m==0 else 2)*nf[i]
        return o
    def mv(x): p,q=fld(x.ravel());return adj(-(Sr*p+St*q)+st*p,-(St*p-Sr*q)+st*q)
    r=np.random.default_rng(0).normal(size=of[-1]);p,q=fld(r);r2=np.random.default_rng(1).normal(size=of[-1]);assert abs(r2@mv(r)-r@mv(r2))<1e-8*abs(r@mv(r)),'form not symmetric'
    t0=time.time();mu,Y=eigsh(LinearOperator((of[-1],)*2,matvec=mv,dtype=float),k=NEV,which='LA',tol=1e-4);mu,Y=mu[::-1],Y[:,::-1];co=np.zeros((NEV,2*M+1,n),complex);loc=[]
    for j in range(NEV):
        for i,m in enumerate(ms):
            v=Y[of[i]:of[i+1],j]*nf[i]@F[i];co[j,M+m]+=ph*v
            if m: co[j,M-m]+=np.conj(ph)*v
        p,q=fld(Y[:,j]);d=p*p+q*q;th=2*np.pi*np.arange(NH)/NH;xx=rq*np.cos(th)[:,None];yy=rq*np.sin(th)[:,None];s=d.sum();loc.append(((d*xx).sum()/s,np.sqrt((d*yy**2).sum()/s),(d*rq).sum()/s))
    out['mu%d'%k]=mu;out['c%d'%k]=co;out['loc%d'%k]=np.array(loc)
    print('k=%d kap %.4f dim %d: mu '%(k,kap,of[-1])+' '.join('%.2f'%v for v in mu)+' ; count>0.7: %d (%.0fs)'%((mu>.7).sum(),time.time()-t0));print('     centre x: '+' '.join('%.0f'%l[0] for l in loc),flush=True)
np.savez('/tmp/w907/emodes_g1.npz',**out)
