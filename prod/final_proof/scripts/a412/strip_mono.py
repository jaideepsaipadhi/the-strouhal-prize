exec(open('/tmp/strip_op.py').read())
import time, scipy.linalg as sl
bnd=np.zeros((nx,ny),bool); bnd[0,:]=True; bnd[:,0]=True; bnd[:,-1]=True; bnd=bnd.ravel()
def f(W,t): R=rhs(W,t); R[bnd]=0; return R
NT=int(__import__('os').environ.get('NT','160')); h=2*np.pi/Om/NT
W=np.eye(N,dtype=complex); W[bnd]=0; t=0; t0=time.time()
for n in range(NT):
  k1=f(W,t); k2=f(W+h/2*k1,t+h/2); k3=f(W+h/2*k2,t+h/2); k4=f(W+h*k3,t+h); W=W+h/6*(k1+2*k2+2*k3+k4); t+=h
ev=sl.eigvals(W); e=ev[np.argsort(-abs(ev))][:8]
print('strip-alone Floquet (top):',np.round(e,4),' |mu|',np.round(abs(e),4),'%.0fs'%(time.time()-t0))
