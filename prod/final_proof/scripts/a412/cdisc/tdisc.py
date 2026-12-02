import numpy as np, os, subprocess, sys, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ldisc import LDisc
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; EXE='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ9c'
h=np.fromfile(f,np.int64,10); nb,NM,NST=h[0],h[2]+1,h[7]; rng=np.random.default_rng(0)
Q=1e-3*(rng.standard_normal((NST+1,NM))+1j*rng.standard_normal((NST+1,NM))); G=1e-3*(1+0.1*rng.standard_normal(NST+1))+0j
with open('/tmp/tq.bin','wb') as fh: np.array([NST+1],np.int64).tofile(fh); np.c_[Q.real.ravel(),Q.imag.ravel()].ravel().tofile(fh)
with open('/tmp/tg.bin','wb') as fh: np.array([NST+1],np.int64).tofile(fh); np.c_[G.real,G.imag].ravel().tofile(fh)
env=dict(CVEC=cv,OSEEN='48')
t=time.time(); subprocess.run([EXE,f,'/tmp/td_out.bin'],env=dict(os.environ,DUMPALL='/tmp/td_d.bin',ABC='/tmp/tq.bin',GBC='/tmp/tg.bin',**env),capture_output=True); t1=time.time()-t
A=np.fromfile('/tmp/td_d.bin').reshape(NST,2,nb,NM); ref=[a[0]+1j*a[1] for a in A]
y0=np.fromfile(f,np.float64)[-2*nb*NM:]; Y0=(y0[:nb*NM]+1j*y0[nb*NM:]).reshape(nb,NM)
D=LDisc(f,env); t=time.time(); out=D.run(Y0,Q,G); t2=time.time()-t
print('times exe %.1f lib %.1f'%(t1,t2)); print('rel diff',max(np.linalg.norm(a-b)/np.linalg.norm(b) for a,b in zip(out,ref)))
t=time.time(); out2=D.run(Y0,Q,G); print('rerun rel diff',max(np.linalg.norm(a-b)/np.linalg.norm(b) for a,b in zip(out2,ref)),'%.1f'%(time.time()-t))
