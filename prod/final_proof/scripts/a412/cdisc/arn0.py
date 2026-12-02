# 710: Arnoldi on Psi0 (disc-only period map, zero tables), energy-agnostic coefficient inner product
import numpy as np, os, sys, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ldisc import LDisc
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM=h[0],h[2]+1
D=LDisc(f,dict(CVEC=cv,OSEEN='48')); k=int(sys.argv[1]); rng=np.random.default_rng(3)
apply=lambda x: D.run(x.reshape(nb,NM))[-1].ravel()
v=apply(rng.standard_normal(nb*NM)+1j*rng.standard_normal(nb*NM))   # one application to land in the attracting part
V=[v/np.linalg.norm(v)]; Hm=np.zeros((k+1,k),complex); t0=time.time()
for j in range(k):
  w=apply(V[j])
  for _ in range(2):
    for i in range(j+1): c=np.vdot(V[i],w); Hm[i,j]+=c; w=w-c*V[i]
  Hm[j+1,j]=np.linalg.norm(w); V.append(w/Hm[j+1,j])
  if (j+1)%10==0:
    ev=np.linalg.eigvals(Hm[:j+1,:j+1]); a=np.sort(abs(ev))[::-1]
    print('k=%d %.0fs  |mu| top: %s  #>0.5: %d #>0.3: %d'%(j+1,time.time()-t0,' '.join('%.3f'%x for x in a[:12]),(a>0.5).sum(),(a>0.3).sum()),flush=True)
np.save('/tmp/arn0_H.npy',Hm)
