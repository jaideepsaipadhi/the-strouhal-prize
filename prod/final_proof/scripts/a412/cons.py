# 753b: look for linear functionals conserved by E (to explain the two exact mu=1 strip modes)
import numpy as np,sys
sys.argv=['x']; import floqc as F
F.DC.tables(F.NT,F.NT); o=2*F.nY; n=337592; SH=F.SH; y_=np.asarray(F.S.y)
o2=o+F.N; off={}
for k,sh,cx in F.KEYS:
  m=int(np.prod(sh))*(2 if cx else 1); off[k]=(o2 if k!='z0' else o, None); 
o3=o; offs={}
for k,sh,cx in F.KEYS:
  m=int(np.prod(sh))*(2 if cx else 1); offs[k]=slice(o3,o3+m); o3+=m
def feats(v):
  Z=v[offs['z0']].reshape(SH); GK=v[offs['GK']]; e=v[offs['emg']]
  return np.array([Z[:,0].sum(),Z[:,-1].sum(),Z[:,1:-1].sum(),(Z*y_[None,:]).sum(),Z[:,1].sum(),Z[:,-2].sum(),GK[-1],GK[0],e.sum(),e[::2].sum(),
                   (Z[:,:2]).sum(),(Z[:,-2:]).sum()])
names='row0 rowN interior ymoment row1 rowN-1 GKlast GK0 emgsum emgeven rows01 rowsN'.split()
rng=np.random.default_rng(5); D=[]
for t in range(int(sys.argv[1]) if len(sys.argv)>1 else 10):
  x=rng.standard_normal(n); x[F.nY:F.nY+F.nb-1]=0; y=F.Emv(x); D.append(feats(y)-feats(x)); print(t,flush=True)
D=np.array(D); u,s,vt=np.linalg.svd(D/np.linalg.norm(D,axis=0)); print('sv',s); 
for k in range(1,3): print('null dir',dict(zip(names,np.round(vt[-k]/np.linalg.norm(D,axis=0),4))))
np.save('/tmp/consD.npy',D)
