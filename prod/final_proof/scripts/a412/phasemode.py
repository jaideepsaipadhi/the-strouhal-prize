# 571: phase mode d/dt xbar(0) of the R60_4 orbit, projected (velocity-LSQ) onto the arnv60 perturbation basis
import os,sys,numpy as np
os.chdir('/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412')
sys.argv=['i',os.environ['ORBF'],os.environ['SZ'],'none']
g={'__file__':os.path.abspath('integ5.py'),'__name__':'x'};exec(open('integ5.py').read().split("if __name__")[0],g)
c_,mv,KG,core,Om,rq,ri,Bd,wr,ms=[g[k] for k in ('c_','mv','KG','core','Om','rq','ri','Bd','wr','ms')]
print('c_ shape',c_.shape,'mv range',mv.min(),mv.max(),'lift',g['g']['_LIFTF'] is not None,flush=True)
ks=np.arange(c_.shape[0])-KG
P=[np.tensordot(c_,core.basis.eval(rq,dd),axes=([2],[1])) for dd in range(2)]   # (k, m, r)
T0=float(os.environ.get('T0','0')); dP=[((1j*ks*Om)*np.exp(1j*ks*Om*T0))[:,None,None]*p for p in P]; ps0=dP[0].sum(0); ps1=dP[1].sum(0)  # psi_dot at t=0, (m, r)
nb=Bd[0].shape[1]; NM=len(ms); y=np.zeros((nb,NM),complex); res=[]
for m in ms:
  j=np.where(mv==m)[0]
  if len(j)==0: continue
  j=j[0]; w=np.sqrt(wr)
  Aa=np.r_[(m*Bd[0]*ri[:,None])*w[:,None], Bd[1]*w[:,None]]; bb=np.r_[m*ps0[j]*ri*w, ps1[j]*w]
  co,*_=np.linalg.lstsq(Aa,bb,rcond=None); y[:,m]=co; res.append((m,np.linalg.norm(Aa@co-bb)/max(np.linalg.norm(bb),1e-300),np.linalg.norm(bb)))
r=np.array(res); tot=np.sqrt((r[:,2]**2*np.where(r[:,0]>0,2,1)).sum()); fe=np.sqrt(((r[:,1]*r[:,2])**2*np.where(r[:,0]>0,2,1)).sum())/tot
print('projection residual (velocity, relative) %.2e ; worst m'%fe, r[np.argsort(-r[:,1]*r[:,2])[:4],:2],flush=True)
perm=np.load(os.environ['EXPF']+'.perm.npy'); y=y[perm]; np.save(os.environ['PHOUT'],y)
