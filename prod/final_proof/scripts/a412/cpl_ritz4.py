import numpy as np
X=[np.load('/tmp/cpl_X0.npy')]+[np.load('/tmp/cpl_P%d.npy'%i) for i in range(1,4)]
nb=X[0].shape[1]
for kk in (2,3):
  V=np.hstack(X[:kk]); W=np.hstack(X[1:kk+1])
  Q,R=np.linalg.qr(V); H=Q.conj().T@W@np.linalg.pinv(R)
  ev=np.linalg.eigvals(H); e=ev[np.argsort(-abs(ev))][:6]
  res=np.linalg.norm(W-V@np.linalg.lstsq(V,W,rcond=None)[0])/np.linalg.norm(W)
  print('Krylov blocks %d: top mu'%kk, ' '.join('%.3f%+.3fi(|%.3f|)'%(z.real,z.imag,abs(z)) for z in e),' rel.res %.1e'%res)
print('growth per period of block norm:',[round(np.linalg.norm(X[i+1])/np.linalg.norm(X[i]),3) for i in range(3)])
V=np.hstack(X[:3]); W=np.hstack(X[1:4]); Q,R=np.linalg.qr(V); H=Q.conj().T@W@np.linalg.pinv(R)
ev,U=np.linalg.eig(H); o=np.argsort(-abs(ev))
Nd=6923; Ns=825
for i in o[:3]:
  v=Q@U[:,i]; d=np.linalg.norm(v[:Nd]); s=np.linalg.norm(v[Nd:Nd+Ns]); print('mu %.3f%+.3fi  disc-part %.2f strip-part %.2f'%(ev[i].real,ev[i].imag,d/np.linalg.norm(v[:Nd+Ns]),s/np.linalg.norm(v[:Nd+Ns])))
  w=np.abs(v[Nd:Nd+Ns]).reshape(33,25); ix,iy=np.unravel_index(w.argmax(),w.shape); print('   strip peak at x=%d y=%.1f'%(16+ix,-6+0.5*iy))
