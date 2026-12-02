import numpy as np, os, sys, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ldisc import LDisc
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM,NST=h[0],h[2]+1,h[7]
tt=np.arange(NST+1)*0.1; mm=np.arange(NM)
Q=1e-2*np.exp(-0.2*mm)[None,:]*(np.cos(0.38*tt)[:,None]+1j*np.sin(0.2*tt)[:,None]); Q[:,0]=0; G=(1e-3*(1+0.1*np.sin(0.38*tt)))+0j
Y0=np.load('/tmp/tv.npy')
D=LDisc(f,dict(CVEC=cv,OSEEN='48')); D._step_api(); D._imex_api(); D._bdf_api(); D.tables(NST+1,NST+1)
for j in range(NST+1): D.setq(j,Q[j]); D.setg(j,G[j])
for mode in ('sdc','bdf2'):
  D.begin(Y0); t=time.time(); out=[]
  for st in range(NST): (D.step if mode=='sdc' else D.step_bdf2)(st); out.append(D.get())
  print(mode,'%.1fs'%(time.time()-t),'|y_T| %.6e'%np.linalg.norm(out[-1]),flush=True)
  if mode=='sdc': ref=out
  else: print('rel diff at steps 10,40,80,163:',[float('%.2e'%(np.linalg.norm(out[k]-ref[k])/np.linalg.norm(ref[k]))) for k in (10,40,80,163)])
