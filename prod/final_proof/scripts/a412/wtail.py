import numpy as np, runpy, sys, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
  w=runpy.run_path('wsig.py') if False else None
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
B0,B1,rq,wq,mv=g['B0'],g['B1'],g['rq'],g['wq'],g['mv']
NT=256; th=2*np.pi*np.arange(NT)/NT; E=np.exp(1j*np.outer(mv,th)); X=np.outer(rq,np.cos(th))
def syn(c): c=c.copy(); c[:,1:]*=2; return (c@E).real
Y=np.load('/tmp/defl2_Y.npy')
for eta in (0,0.01,0.02):
  wt=np.exp(-2*eta*X)*wq[:,None]
  n=[np.sqrt(np.sum(wt*(syn(1j*mv*(B0@y)/rq[:,None])**2+syn(-(B1@y))**2))) for y in Y]
  print('eta %.2f ratios'%eta,' '.join('%.4f'%(x/n[0]) for x in n[1:]),' per-period',' '.join('%.3f'%(n[i+1]/n[i]) for i in range(1,len(n)-1)))
