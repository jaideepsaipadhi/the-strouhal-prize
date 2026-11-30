import numpy as np, runpy, sys, io, contextlib
with contextlib.redirect_stdout(io.StringIO()):
  sys.argv=['gsig.py','/tmp/arn_psi3.npz']; g=runpy.run_path('gsig.py')
B0,B1,rq,wq,mv,ph=g['B0'],g['B1'],g['rq'],g['wq'],g['mv'],g['ph']; cm=np.where(mv==0,1,2)
d=np.load('/tmp/phdef_d.npy')
def en(y): return (abs(1j*mv*(B0@y)/rq[:,None])**2+abs(B1@y)**2)*wq[:,None]*cm
e=en(d); ep=en(ph); bins=((1,2),(2,5),(5,15),(15,30),(30,44),(44,48.1))
print('defect share by r:',[round(e[(rq>=a)&(rq<b)].sum()/e.sum(),3) for a,b in bins])
print('local rel defect by r:',[round(np.sqrt(e[(rq>=a)&(rq<b)].sum()/ep[(rq>=a)&(rq<b)].sum()),3) for a,b in bins])
em=e.sum(0); print('defect m-share m0,1,2,3-8,9-32,>32:',np.round([em[0],em[1],em[2],em[3:9].sum(),em[9:33].sum(),em[33:].sum()]/em.sum(),3))
NT=256; th=2*np.pi*np.arange(NT)/NT; E=np.exp(1j*np.outer(mv,th)); X=np.outer(rq,np.cos(th))
def syn(c): c=c.copy(); c[:,1:]*=2; return (c@E).real
def wn(y,eta): wt=np.exp(-2*eta*X)*wq[:,None]; return np.sqrt(np.sum(wt*(syn(1j*mv*(B0@y)/rq[:,None])**2+syn(-(B1@y))**2)))
for eta in (0,0.01,0.02,0.03): print('eta %.2f weighted defect %.4f'%(eta,wn(d,eta)/wn(ph,eta)))
# angular location of the outer defect
sel=(rq>=30); ur=syn(1j*mv*(B0@d)/rq[:,None]); ut=syn(-(B1@d)); ee=(ur**2+ut**2)*wq[:,None]
t=np.degrees(np.where(th>np.pi,th-2*np.pi,th)); 
print('outer defect angular share |th|<30, 30-90, >90:',[round(ee[sel][:,m].sum()/ee[sel].sum(),3) for m in (abs(t)<30,(abs(t)>=30)&(abs(t)<90),abs(t)>=90)])
