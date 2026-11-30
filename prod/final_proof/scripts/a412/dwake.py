import numpy as np, runpy, sys, io, contextlib
ARG=sys.argv[1] if len(sys.argv)>1 else '/tmp/phdef_tc.npy'
with contextlib.redirect_stdout(io.StringIO()):
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
B0,B1,rq,wq,mv,ph=g['B0'],g['B1'],g['rq'],g['wq'],g['mv'],g['ph']
d=np.load(ARG)
NT=512; th=2*np.pi*np.arange(NT)/NT; E=np.exp(1j*np.outer(mv,th)); t=np.where(th>np.pi,th-2*np.pi,th)
def syn(c): c=c.copy(); c[:,1:]*=2; return (c@E).real
def en(y): return (syn(1j*mv*(B0@y)/rq[:,None])**2+syn(-(B1@y))**2)*wq[:,None]
e=en(d); ep=en(ph); W=abs(t)<np.radians(30)
for a,b in ((5,15),(15,25),(25,35),(35,42),(42,46),(46,48.1)):
  s=(rq>=a)&(rq<b); print('wake r %4.0f-%4.0f  share of total defect %.3f   local rel %.3f'%(a,b,e[s][:,W].sum()/e.sum(),np.sqrt(e[s][:,W].sum()/ep[s][:,W].sum())))
