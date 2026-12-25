"""907 sect. 8(a): the part of (A) outside the computed space.  sbar(r) = max over theta and t of |S| (operator norm of the strain of the orbit, g1, 32 times, 1024 angles).
 For a single (k,m):   b(k,m) = min over radial functions f of [ (1-th) nu|grad y|^2 + kap_k|y|^2 - int sbar|y|^2 ] / (nu|grad y|^2),   kap_k = th nu (k Om)^2/M^2 (M = 1.189 = sup|u|, supu.py) for |k|>K0, 0 for |k|<=K0.
 (i) |k|<=K0, |m|>MX: b with th=th0 (small, pays only for the street's coupling);  (ii) |k|>K0, all m."""
import sys;sys.path.insert(0,'../a894')
from common import *
import scipy.linalg as sl
zz=np.load(OUT+'/orbit_K13.npz');K=13;c=zz['c'];c=c if c.shape[0]==27 else padK(c,13);Om=float(zz['Om']);nu=.04;C=gc._core_for(SPEC%1);M=C.M;rq,wq=np.asarray(C.rq),np.asarray(C.wq);ir=1/rq;E=[np.asarray(C.basis.eval(rq,d)).T for d in range(3)];mv=np.arange(-M,M+1);im=1j*mv[:,None];sb=np.zeros(len(rq));um=sb.copy()
def g(H): Z=np.zeros((1024,H.shape[1]),complex);Z[mv%1024]=H;return (np.fft.ifft(Z,axis=0)*1024).real
for j in range(32):
    P=[sum(np.exp(2j*np.pi*k*j/32)*(c[K+k]@e) for k in range(-K,K+1)) for e in E]
    for q,b in enumerate((rq-2+1/rq,1-1/rq**2,2/rq**3)): P[q][M+1]+=b/2j;P[q][M-1]-=b/2j
    err=g(im*(P[1]*ir-P[0]*ir**2));ert=g(.5*(-P[2]+P[1]*ir+im**2*P[0]*ir**2));sb=np.maximum(sb,np.hypot(err,ert).max(0));um=np.maximum(um,np.hypot(g(im*P[0]*ir),g(P[1])).max(0))
print('sbar(r): '+' '.join('%g:%.3f'%(r,sb[np.argmin(abs(rq-r))]) for r in (1.001,1.1,1.25,1.5,2,2.5,3,5,8,12,20,30,40,47)),' sup|U| %.4f'%um.max())
bc_=np.array([np.asarray(C.basis.eval(np.array([r0]),d))[0] for r0 in (1.,float(C.basis.nodes[-1])) for d in (0,1)]);N0=sl.null_space(bc_,rcond=1e-12);W=2*np.pi*rq*wq
def forms(m):
    ur=m*E[0]*ir;ut=E[1];X=[N0.T@v for v in (m*(E[1]*ir-E[0]*ir**2),E[2],(m*ur-ut)*ir,(m*ut-ur)*ir)];V=nu*sum((v*W)@v.T for v in X);u=[N0.T@ur,N0.T@ut];return V,sum((v*W)@v.T for v in u),sum((v*W*sb)@v.T for v in u)
def b(m,th,kap,F): V,L,S=F;d=1/np.sqrt(np.diag(V));z=lambda A:A*d[:,None]*d;return sl.eigh(z((1-th)*V+kap*L-S),z(V),eigvals_only=True,subset_by_index=[0,0])[0]
for th0 in (0.,.1): print('(i)  low harmonics, th0=%.1f: b(m) at |m| = '%th0+' '.join('%d:%.2f'%(m,b(m,th0,0.,forms(m))) for m in (40,48,56,64,80,96,128)),flush=True)
FF={m:forms(m) for m in (0,1,2,3,4,6,8,11,15,20,28,40)}
for th in (.4,.6):
    print('(ii) th=%.1f: min over m of b(k,m): '%th+' '.join('k=%d:%.2f(m=%d)'%((k,)+min((b(m,th,th*nu*(k*Om)**2/1.189**2,F),m) for m,F in FF.items())) for k in (11,13,15,17,20,25)),flush=True)
