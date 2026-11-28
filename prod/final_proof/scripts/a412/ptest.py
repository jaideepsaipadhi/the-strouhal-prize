import numpy as np,os,subprocess,shutil
f='/tmp/arnv60.bin'; h=np.fromfile(f,np.int64,10); nb,MM,M=h[0],h[2],h[5]; NM=MM+1; ny=nb*NM
y=np.load('/tmp/phase60.npy'); g='/tmp/pt.bin'; shutil.copy(f,g); d=np.memmap(g,np.float64,'r+'); d[d.size-2*ny:]=np.r_[y.real.ravel(),y.imag.ravel()]; d.flush(); del d
D='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/'
procs={nm:subprocess.Popen([exe,g,'/tmp/pt_%s.bin'%nm],stderr=subprocess.PIPE,text=True,env=dict(os.environ,**env)) for nm,exe,env in (('old',D+'integ6c',{}),('circ',D+'integ9c',{'CVEC':'/tmp/cv60circ.bin'}))}
for nm,p in procs.items():
  err=p.communicate()[1]; w=np.fromfile('/tmp/pt_%s.bin'%nm).reshape(M,2,nb,NM)[-1]; Y=w[0]+1j*w[1]
  dd=Y-y; print(nm,[l for l in err.splitlines() if '|u|' in l][0].strip(),'->',[l for l in err.splitlines() if '|u|' in l][-1].strip())
  print('   |Phi v - v|/|v| (coef) %.3e ; m0 share %.2f'%(np.linalg.norm(dd)/np.linalg.norm(y),np.linalg.norm(dd[:,0])/np.linalg.norm(dd)),flush=True)
