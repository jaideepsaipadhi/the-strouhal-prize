import numpy as np, runpy, sys, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
B0,B1,rq,wq,mv,ip=g['B0'],g['B1'],g['rq'],g['wq'],g['mv'],g['ip']; cm=np.where(mv==0,1,2)
Y=np.load('/tmp/psipow_Y.npy'); n0=np.sqrt(ip(Y[0],Y[0]))
for k,y in enumerate(Y):
  e=((abs(1j*mv*(B0@y)/rq[:,None])**2+abs(B1@y)**2)*wq[:,None]*cm).sum(1)
  sh=[e[(rq>=a)&(rq<b)].sum()/e.sum() for a,b in ((1,5),(5,15),(15,30),(30,48.1))]
  print('k=%d |y|=%.3f  r-centroid %.1f  shares[1-5,5-15,15-30,30-48] %s'%(k,np.sqrt(ip(y,y))/n0,(e*rq).sum()/e.sum(),np.round(sh,2)))
