import numpy as np, os, sys, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ldisc import LDisc
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM,NST=h[0],h[2]+1,h[7]
tt=np.arange(NST+1)*0.1; mm=np.arange(NM)
Q=float(os.environ.get("QS","1"))*1e-2*np.exp(-0.2*mm)[None,:]*(np.cos(0.38*tt)[:,None]+1j*np.sin(0.2*tt)[:,None]); Q[:,0]=0; G=(1e-3*(1+0.1*np.sin(0.38*tt)))+0j
Y0=np.load(os.environ.get('Y0F','/tmp/tv.npy')); NS=int(sys.argv[1])
D=LDisc(f,dict(CVEC=cv,OSEEN='48')); D._step_api(); D._bdfk_api(); D.tables(NST+1,NST+1)
for j in range(NST+1): D.setq(j,Q[j]); D.setg(j,G[j])
D.begin(Y0); ref=[]
for st in range(NS): D.step(st); ref.append(D.get())
for k in map(int,sys.argv[2].split(',')):
  D.begin(Y0); t=time.time(); out=[]
  for st in range(NS): D.step_bdf2k(st,k); out.append(D.get())
  print('k=%d %.2fs/H'%(k,(time.time()-t)/NS),'rel diff:',[float('%.2e'%(np.linalg.norm(out[j]-ref[j])/np.linalg.norm(ref[j]))) for j in range(4,NS,5)],flush=True)
