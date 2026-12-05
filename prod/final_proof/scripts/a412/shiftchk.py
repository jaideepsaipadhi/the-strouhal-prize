# 758: is the time-shift of the coupled base an (approximate) mu=1 eigenvector of E?  x0=(Ydot, Bdot on strip, records=0)
import numpy as np, nkmf as K_
F=K_.F; F.DC.tables(F.NT,F.NT); S=F.S if hasattr(F,'S') else None
Yd=np.load('/tmp/ydot0.npy')
Om=S.Om; wd=np.zeros(S.X.shape)
for k in range(1,len(S.wb)): wd+=2*np.real(1j*k*Om*S.wb[k])
z0=wd.ravel().copy()
c=dict(z0=z0,emg=np.zeros(2*F.NST),GK=np.zeros(F.NT),F=np.zeros((F.NST,len(F.M.r))),Qtab=np.zeros((F.NT,F.NM),complex))
x=K_.Rp(F.pack(Yd,c)); o=2*F.nY
def blk(v): return 'Y %.3e z0 %.3e rec %.3e'%(np.linalg.norm(v[:o]),np.linalg.norm(v[o:o+F.N]),np.linalg.norm(v[o+F.N:]))
print('x0',blk(x),flush=True)
xs=[x]
for k in range(3):
  xs.append(K_.Rp(F.Emv(xs[-1]))); print('x%d'%(k+1),blk(xs[-1]),flush=True)
for k in range(1,3):
  d=xs[k+1]-xs[k]; print('|x%d-x%d|/|x%d|: total %.3f  Y-block %.3f  z0 %.3f'%(k+1,k,k,np.linalg.norm(d)/np.linalg.norm(xs[k]),np.linalg.norm(d[:o])/np.linalg.norm(xs[k][:o]),np.linalg.norm(d[o:o+F.N])/np.linalg.norm(xs[k][o:o+F.N])),flush=True)
np.save('/tmp/shift_xs.npy',np.array(xs))
