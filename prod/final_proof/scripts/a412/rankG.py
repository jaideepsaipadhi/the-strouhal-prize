# 697: (a) numerical rank of G: boundary tables (Q_m(t), A0(t)) -> disc state y(T), zero initial data; (b) Psi0 Ritz values
import numpy as np, os, sys, time
sys.path.insert(0,'/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/cdisc'); from ldisc import LDisc
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM,NST=h[0],h[2]+1,h[7]
D=LDisc(f,dict(CVEC=cv,OSEEN='48')); rng=np.random.default_rng(5); NS=int(sys.argv[1]); Ys=[]; t0=time.time()
Z=np.zeros((nb,NM),complex)
for s in range(NS):
  Q=(rng.standard_normal((NST+1,NM))+1j*rng.standard_normal((NST+1,NM)))/np.sqrt(2); Q[:,0]=0; Q[0]=0
  G=np.r_[0,rng.standard_normal(NST)]+0j
  Ys.append(D.run(Z,Q,G)[-1].ravel())
  if s%8==7:
    sv=np.linalg.svd(np.array(Ys).T,compute_uv=False); print(s+1,'%.0fs'%(time.time()-t0),'sv/sv0:',' '.join('%.1e'%x for x in (sv/sv[0])[::max(1,len(sv)//12)]),flush=True)
np.save('/tmp/rankG_Y.npy',np.array(Ys))
