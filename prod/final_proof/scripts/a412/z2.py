import numpy as np,os,subprocess,shutil,time
f='/tmp/arnv60.bin'; A=np.load('/tmp/arnv60.npz'); V=A['V']; Gk=np.load('/tmp/Gk60.npy')
h=np.fromfile(f,np.int64,10); nb,MM,M=h[0],h[2],h[5]; NM=MM+1; ny=nb*NM
exe='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ6c'
out={}
for j in (0,5):
  v=V[j]/np.sqrt(Gk[j,j])
  for eps in (1e-3,-1e-3):
    g='/tmp/z2run.bin'; shutil.copy(f,g); d=np.memmap(g,np.float64,'r+'); d[d.size-2*ny:]=eps*v; d.flush(); del d
    t=time.time(); r=subprocess.run([exe,g,'/tmp/z2W.bin'],capture_output=True,text=True,env=dict(os.environ,NONLIN='1'))
    w=np.fromfile('/tmp/z2W.bin').reshape(M,2,ny)[-1]; out[(j,eps)]=np.r_[w[0],w[1]]; print(j,eps,'%.0fs'%(time.time()-t),[l for l in r.stderr.splitlines() if '|u|' in l][-1],flush=True)
  np.save('/tmp/z2_%d.npy'%j,np.array([out[(j,1e-3)],out[(j,-1e-3)]]))
