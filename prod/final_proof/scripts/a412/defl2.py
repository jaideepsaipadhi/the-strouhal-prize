# 612: power run on complement of the 18-vector block Krylov space (G-orthonormal V), same start as 609
import numpy as np, runpy, sys, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
  sys.argv=['arn_psi.py','0']; a=runpy.run_path('arn_psi.py')
ip,ph=g['ip'],g['ph']; V=list(np.load('/tmp/blk_VW.npy',allow_pickle=True).item()['V'])
Q=[ph/np.sqrt(ip(ph,ph))]
for v in V:
  for q in Q: v=v-ip(q,v)*q
  n=np.sqrt(ip(v,v)); 
  if n>1e-8: Q.append(v/n)
def Pp(y):
  for _ in range(2):
    for q in Q: y=y-ip(q,y)*q
  return y
print('deflation dim',len(Q),flush=True)
rng=np.random.default_rng(5); nb,NM=ph.shape
y=(rng.standard_normal((nb,NM))+1j*rng.standard_normal((nb,NM)))*np.exp(-np.arange(NM)/12.)[None,:]
y=Pp(y); n0=np.sqrt(ip(y,y))
Ys=[y]
for k in range(1,6):
  y=Pp(a["apply"](y)); Ys.append(y); np.save("/tmp/defl2_Y.npy",np.array(Ys)); print('k=%d ratio %.4f'%(k,np.sqrt(ip(y,y))/n0),flush=True)
