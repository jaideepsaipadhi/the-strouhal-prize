# 601 reflection test: localized blob at r~40, theta~0 (downstream), one Psi application
import numpy as np, runpy, sys, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
  sys.argv=['arn_psi.py','0']; a=runpy.run_path('arn_psi.py')
B0,B1,rq,wq,mv,ip,ph=g['B0'],g['B1'],g['rq'],g['wq'],g['mv'],g['ip'],g['ph']; cm=np.where(mv==0,1,2)
nb,NM=B0.shape[1],len(mv)
supp=[(rq[abs(B0[:,j])>1e-10*abs(B0).max()]) for j in range(nb)]
sel=np.array([len(s)>0 and s.min()>=35 and s.max()<=45 for s in supp])
print('dofs in 35..45:',sel.sum())
y=np.zeros((nb,NM),complex); rng=np.random.default_rng(0)
prof=rng.standard_normal(nb)*sel
for m in range(NM): y[:,m]=prof*np.exp(-m**2/(2*4.0**2))
def rep(y,t):
  e=((abs(1j*mv*(B0@y)/rq[:,None])**2+abs(B1@y)**2)*wq[:,None]*cm).sum(1)
  print(t,'|y|=%.4g'%np.sqrt(ip(y,y)),' shares[1-15,15-30,30-35,35-45,45-48]',np.round([e[(rq>=a_)&(rq<b_)].sum()/e.sum() for a_,b_ in ((1,15),(15,30),(30,35),(35,45),(45,48.1))],3),flush=True)
rep(y,'k=0'); n0=np.sqrt(ip(y,y))
y1=a['apply'](y); rep(y1,'k=1'); print('ratio %.3f'%(np.sqrt(ip(y1,y1))/n0)); np.save('/tmp/refl_y1.npy',y1)
