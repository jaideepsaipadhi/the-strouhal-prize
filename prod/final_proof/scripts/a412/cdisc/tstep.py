import numpy as np, os, sys, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ldisc import LDisc
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM,NST=h[0],h[2]+1,h[7]; rng=np.random.default_rng(0)
Q=1e-3*(rng.standard_normal((NST+1,NM))+1j*rng.standard_normal((NST+1,NM))); G=1e-3*(1+0.1*rng.standard_normal(NST+1))+0j
y0=np.fromfile(f,np.float64)[-2*nb*NM:]; Y0=(y0[:nb*NM]+1j*y0[nb*NM:]).reshape(nb,NM)
D=LDisc(f,dict(CVEC=cv,OSEEN='48')); D._step_api(); NS=20
ref=D.run(Y0,Q[:],G[:])
D.tables(NST+1,NST+1)
for j in range(NST+1): D.setq(j,Q[j]); D.setg(j,G[j])
D.begin(Y0); t=time.time()
for st in range(NS): D.step(st); y=D.get(); print(st,'%.2e'%(np.linalg.norm(y-ref[st])/np.linalg.norm(ref[st])),end='; ')
print('\n%.2fs/step'%((time.time()-t)/NS))
# progressive filling: only entries <= st+1 set when stepping st
D.tables(NST+1,NST+1); D.setq(0,Q[0]); D.setg(0,G[0]); D.begin(Y0)
for st in range(NS): D.setq(st+1,Q[st+1]); D.setg(st+1,G[st+1]); D.step(st)
print('progressive: %.2e'%(np.linalg.norm(D.get()-ref[NS-1])/np.linalg.norm(ref[NS-1])))
