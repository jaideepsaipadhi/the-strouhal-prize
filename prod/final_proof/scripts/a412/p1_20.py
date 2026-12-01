import os,sys,json,numpy as np
d=np.load('/tmp/R48M176_seed.npz',allow_pickle=True); meta=json.loads(str(d['meta']))
for k_,v in meta['env'].items(): os.environ[k_]=v
os.environ['GAL_BC_G']='/tmp/g48_M176.npz'; sys.path.insert(0,'.'); import gal_jac as gj
C,c,Om=gj._ctx(d['x'],meta['size_spec']); K,M=C.K,C.M; Mn=80
r=np.linspace(1,20,600); b=C.basis
ps=[np.tensordot(c[:,M-Mn:M+Mn+1,:],b.eval(r,dd),axes=([2],[1])) for dd in (0,1,2)]
np.savez('/tmp/psi20.npz',r=r,p0=ps[0],p1=ps[1],p2=ps[2],Om=Om,K=K)
print('ok',c.shape,Om, 'enriched',getattr(C,'enriched',None))
