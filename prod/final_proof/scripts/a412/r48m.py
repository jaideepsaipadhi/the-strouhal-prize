import os,sys,json,numpy as np
d=np.load('/tmp/R48M176_seed.npz',allow_pickle=True); meta=json.loads(str(d['meta']))
for k_,v in meta['env'].items(): os.environ[k_]=v
os.environ['GAL_BC_G']='/tmp/g48_M176.npz'; sys.path.insert(0,'.'); import gal_jac as gj, gal_core as gcm
C,c,Om=gj._ctx(d['x'],meta['size_spec']); K,M=C.K,C.M; n=C.n
R0=np.asarray(C.residual(c,Om)); print('full M=176 residual %.2e (|c| %.2e)'%(np.linalg.norm(R0),np.linalg.norm(c)))
for Mt in [int(a) for a in sys.argv[1:]]:
  ct=c.copy(); mv=np.arange(-M,M+1); ct[:,np.abs(mv)>Mt,:]=0
  R=np.asarray(C.residual(ct,Om)); print('truncate |m|<=%d: residual %.2e  (k=0 %.2e, k=1 %.2e)'%(Mt,np.linalg.norm(R),np.linalg.norm(R[K]),np.linalg.norm(R[K+1])))
import gal_core as gcm
x=d['x']; Rt=np.asarray(gcm.residual(x,meta['size_spec'])); print('top-level residual(x) %.2e'%np.linalg.norm(Rt))
# which radial rows carry Core.residual's 0.23?
Rj=np.linalg.norm(R0,axis=(0,1)); top=np.argsort(-Rj)[:5]; print('largest rows j',top,np.round(Rj[top],3),'n',n)
