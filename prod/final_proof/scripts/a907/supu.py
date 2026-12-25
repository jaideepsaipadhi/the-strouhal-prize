"""907: sup of |ubar| over space and time (g6 orbit, K=16), and by radius; and max over the wake region x>5 separately."""
import sys;sys.path.insert(0,'../a894')
from common import *
K=16;zz=np.load(OUT+'/orbit_K16.npz');c=padK(zz['c'],K);C=gc._core_for(SPEC%1);M=C.M;rq=np.asarray(C.rq);ir=1/rq;E=[np.asarray(C.basis.eval(rq,d)).T for d in range(2)];mv=np.arange(-M,M+1);im=1j*mv[:,None];N=2048;th=2*np.pi*np.arange(N)/N
best=(0,);out=(0,);R=np.zeros(len(rq))
for j in range(48):
    P=[sum(np.exp(2j*np.pi*k*j/48)*(c[K+k]@e) for k in range(-K,K+1)) for e in E]
    for q,b in enumerate((rq-2+1/rq,1-1/rq**2)): P[q][M+1]+=b/2j;P[q][M-1]-=b/2j
    def g(H): Z=np.zeros((N,H.shape[1]),complex);Z[mv%N]=H;return (np.fft.ifft(Z,axis=0)*N).real
    s=np.hypot(g(im*P[0]*ir),g(P[1]));R=np.maximum(R,s.max(0));i=np.unravel_index(s.argmax(),s.shape)
    if s[i]>best[0]: best=(s[i],rq[i[1]],np.degrees(th[i[0]]),j)
print('sup|u| = %.4f at r=%.2f, angle %.0f deg from downstream, time index %d/48'%best);print('by radius: '+' '.join('%g:%.3f'%(r,R[np.argmin(abs(rq-r))]) for r in (1.2,1.5,2,2.5,3,4,6,10,15,20,30,40,47)))
