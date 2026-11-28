import numpy as np,os,subprocess,shutil,time
f='/tmp/arnv60.bin'; A=np.load('/tmp/arnv60.npz'); V=A['V']; Gk=np.load('/tmp/Gk60.npy')
h=np.fromfile(f,np.int64,10); nb,MM,M=h[0],h[2],h[5]; NM=MM+1; ny=nb*NM; D='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/'
for j in (0,5):
  v=V[j]/np.sqrt(Gk[j,j]); g='/tmp/bcd.bin'; shutil.copy(f,g); d=np.memmap(g,np.float64,'r+'); d[d.size-2*ny:]=v; d.flush(); del d
  res={}
  for nm,exe,env in (('old',D+'integ6c',{}),('new',D+'integ9c',{'CVEC':'/tmp/cv60circ.bin'})):
    t=time.time(); r=subprocess.run([exe,g,'/tmp/bcdW.bin'],capture_output=True,text=True,env=dict(os.environ,**env))
    w=np.fromfile('/tmp/bcdW.bin').reshape(M,2,nb,NM)[-1]; res[nm]=w; print(j,nm,'%.0fs'%(time.time()-t),[l for l in r.stderr.splitlines() if '|u|' in l][-1].strip(),flush=True)
  dd=res['new']-res['old']; print('  rel coef diff %.3e   m0 share %.2f'%(np.linalg.norm(dd)/np.linalg.norm(res['old']),np.linalg.norm(dd[:,:,0])/np.linalg.norm(dd)),flush=True)
  np.save('/tmp/bcd_%d.npy'%j,np.array([res['old'],res['new']]))
