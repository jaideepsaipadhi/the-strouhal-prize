import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
rng=np.random.default_rng(1); g=sl['GK']
for tag in ('Y','GK','in'):
  if tag=='in': x=np.load('/tmp/marn_io.npy')[0].copy(); x[g]*=float(os.environ['SGK'])/2.6e-4
  else:
    x=np.zeros(K_.n)
    if tag=='Y': x[:2*F.nY]=rng.standard_normal(2*F.nY)
    else: x[g]=rng.standard_normal(g.stop-g.start)
  x=K_.Q(x) if hasattr(K_,'Q') else x; x/=np.linalg.norm(x)
  y=M(x); print(tag,'->',bk(y),flush=True)
