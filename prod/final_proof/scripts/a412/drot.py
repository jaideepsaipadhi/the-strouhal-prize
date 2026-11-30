import numpy as np, runpy, sys, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
ip,ph,mv=g['ip'],g['ph'],g['mv']; d=np.load('/tmp/phdef_tc.npy')
nd=np.sqrt(ip(d,d)/ip(ph,ph))
best=None
for dl in np.linspace(-0.04,0.04,161):
  for a in np.linspace(-0.05,0.05,21):
    r=d-((np.exp(-1j*mv*dl)[None,:]-1)*ph+a*ph); v=np.sqrt(ip(r,r)/ip(ph,ph))
    if best is None or v<best[0]: best=(v,dl,a)
print('defect %.4f ; after best rotation dl=%.4f rad + scale a=%.3f : %.4f'%(nd,best[1],best[2],best[0]))
# rotation alone at best dl
dl=best[1]; r=d-(np.exp(-1j*mv*dl)[None,:]-1)*ph; print('rotation only: %.4f'%np.sqrt(ip(r,r)/ip(ph,ph)))
