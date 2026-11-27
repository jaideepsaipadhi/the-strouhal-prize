import numpy as np,os,subprocess,shutil,scipy.linalg as sl
f='/tmp/arnv60.bin'; A=np.load('/tmp/arnv60.npz'); V=A['V']; H=A['H']; Gk=np.load('/tmp/Gk60.npy'); k=H.shape[1]
h=np.fromfile(f,np.int64,10); nb,MM,M=h[0],h[2],h[5]; NM=MM+1; ny=nb*NM
R=np.linalg.cholesky(Gk).T; Hh=R@H@np.linalg.inv(R[:k,:k]); ev,W=np.linalg.eig(Hh[:k,:k]); o=np.argsort(-abs(ev))
dirs={'V0':V[0]/np.sqrt(Gk[0,0]),'V5':V[5]/np.sqrt(Gk[5,5])}
for name,j in (('neutral',o[0]),('pair656',o[2])):
  c=np.linalg.solve(R[:k,:k],W[:,j].real); x=V[:k].T@c; dirs[name]=x/np.sqrt(c@Gk[:k,:k]@c)
exe='/home/claude/the-strouhal-prize/prod/final_proof/scripts/a412/integ6c'
for n,v in dirs.items():
  g='/tmp/gam.bin'; shutil.copy(f,g); d=np.memmap(g,np.float64,'r+'); d[d.size-2*ny:]=v; d.flush(); del d
  r=subprocess.run([exe,g,'/tmp/gamW.bin'],capture_output=True,text=True)
  L=r.stderr.splitlines(); print(n,[l for l in L if 'GAMMA' in l][0].strip(),'|',[l for l in L if '|u|' in l][0].strip(),'|',[l for l in L if '|u|' in l][-1].strip(),flush=True)
