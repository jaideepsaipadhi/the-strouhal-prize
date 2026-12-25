"""906: number of spatial energy modes.  h_t(u)=nu|grad u|^2 + int u.S(t)u, S=sym grad(ub), u div-free, u=0 at the wall, free at r=48 (this overcounts).
 mu = eigenvalues of (-S(t)) against nu*|grad u|^2.  On the complement of {mu > 1-eta}: h_t >= eta*nu*|grad u|^2.
 The coefficient is tapered to the uniform flow between RT and 48."""
import sys;sys.path.insert(0,'../a894')
from common import *
import scipy.linalg as sl
from scipy.sparse.linalg import LinearOperator,eigsh
MX=int(sys.argv[1]);RT=float(sys.argv[2]);NEV=int(sys.argv[3]);K=16;z=np.load(OUT+'/orbit_K16.npz');c=padK(z['c'],K);C=gc._core_for(SPEC%1);M=C.M;nu=.04;n=C.n
rq,wq=np.asarray(C.rq),np.asarray(C.wq);ir=1/rq;NH=1024;m0=np.arange(-M,M+1)[:,None];E=[np.asarray(C.basis.eval(rq,d)).T for d in range(3)]
def g(H,m): Z=np.zeros((NH,H.shape[1]),complex);Z[m%NH]=H;return np.fft.ifft(Z,axis=0)*NH
s_=np.clip((rq-RT)/(48-RT),1e-9,1-1e-9);chi=1/(1+np.exp(np.clip(1/(1-s_)-1/s_,-700,700)));h=1e-4
def chif(r): s=np.clip((r-RT)/(48-RT),1e-9,1-1e-9);return 1/(1+np.exp(np.clip(1/(1-s)-1/s,-700,700)))
c1=(chif(rq+h)-chif(rq-h))/(2*h);c2=(chif(rq+h)-2*chif(rq)+chif(rq-h))/h**2
def strain(t):                                                            # psi = r sin(th) + chi*(psi_b - r sin th)
    P=[sum(np.exp(1j*k*t)*(c[K+k]@e) for k in range(-K,K+1)) for e in E]
    for q,b in enumerate((rq-2+1/rq,1-1/rq**2,2/rq**3)): P[q][M+1]+=b/2j;P[q][M-1]-=b/2j      # gal stores psi - (r-2+1/r) sin th
    U=np.zeros((2*M+1,len(rq)),complex);U[M+1]=rq/2j;U[M-1]=-rq/2j;U1=np.zeros_like(U);U1[M+1]=1/2j;U1[M-1]=-1/2j
    d0,d1,d2=P[0]-U,P[1]-U1,P[2];p0=U+chi*d0;p1=U1+c1*d0+chi*d1;p2=c2*d0+2*c1*d1+chi*d2
    err=1j*m0*(p1*ir-p0*ir**2);ert=.5*(-p2+p1*ir-m0**2*p0*ir**2)
    return g(err,m0[:,0]).real,g(ert,m0[:,0]).real
# Dirichlet Gram per |m| and its Cholesky factor, wall dofs (psi, psi_r at r=1) removed through the constraint nullspace
W=2*np.pi*rq*wq;B=[e for e in E];w1=np.array([np.asarray(C.basis.eval(np.array([1.]),d))[0] for d in (0,1)]);N0=sl.null_space(w1);nn=N0.shape[1];F=[];ms=np.arange(0,MX+1)
for m in ms:
    ur=m*B[0]*ir;ut=B[1];dr=m*(B[1]*ir-B[0]*ir**2);dt=B[2];a=(m*ur-ut)*ir;b=(m*ut-ur)*ir;X=[N0.T@v for v in (dr,dt,a,b)]
    G=sum((v*W)@v.T for v in X)
    if m==0: w,V=np.linalg.eigh(G);keep=w>1e-10*w.max();F.append((N0@V[:,keep]/np.sqrt(w[keep])).T);continue
    L=np.linalg.cholesky(G);F.append(sl.solve_triangular(L,N0.T,lower=True))
Ur=[1j*m*(f@B[0])*ir for m,f in zip(ms,F)];Ut=[-(f@B[1]) for f in F];dim=[f.shape[0] for f in F];of=np.cumsum([0]+[dim[0]]+[2*d for d in dim[1:]]);sq=np.sqrt(W/NH)
def fld(x):
    a=np.zeros((NH//2+1,len(rq)),complex);b=a.copy()
    for m in ms: v=x[of[m]:of[m+1]];y=v if m==0 else (v[:dim[m]]+1j*v[dim[m]:])/np.sqrt(2);a[m]=y@Ur[m];b[m]=y@Ut[m]
    return np.fft.irfft(a,NH,axis=0)*NH*sq,np.fft.irfft(b,NH,axis=0)*NH*sq
def adj(p,q):
    A,Bq=np.fft.rfft(p*sq,axis=0),np.fft.rfft(q*sq,axis=0);o=np.zeros(of[-1])
    for m in ms:
        y=A[m]@Ur[m].conj().T+Bq[m]@Ut[m].conj().T
        if m==0:o[of[0]:of[1]]=y.real
        else:o[of[m]:of[m+1]]=np.concatenate([y.real,y.imag])*np.sqrt(2)
    return o
def spec(sig):
    rr,rt=sig
    def mv(x): p,q=fld(x.ravel());return adj(-(rr*p+rt*q)/nu,-(rt*p-rr*q)/nu)
    return eigsh(LinearOperator((of[-1],)*2,matvec=mv,dtype=float),k=NEV,which='LA',tol=1e-2,return_eigenvectors=False)[::-1]
if __name__=='__main__':
    print('dim %d, M %d, taper from %g'%(of[-1],MX,RT),flush=True);T=[strain(2*np.pi*j/16) for j in range(16)];Sm=[sum(t[i] for t in T)/16 for i in (0,1)]
    for nm,S in [(('mean flow',Sm),('t=0',T[0]),('t=T/8',T[2]))[int(a)] for a in sys.argv[4]]:
        t0=time.time();mu=spec(S);print('%-10s mu max %.2f ; count mu>1: %d, >0.9: %d, >0.7: %d, >0.5: %d ; smallest found %.3f  (%.0fs)'%(nm,mu[0],(mu>1).sum(),(mu>.9).sum(),(mu>.7).sum(),(mu>.5).sum(),mu[-1],time.time()-t0),flush=True)
