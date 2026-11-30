# 594: disc-only Arnoldi on the periodic-exterior map Psi (Schur complement, 592/593)
import numpy as np, os, subprocess, shutil, sys, time
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; NK=int(sys.argv[1]); h=np.fromfile(f,np.int64,10); nb,NM=h[0],h[2]+1; ny=nb*NM
ENV=dict(os.environ,RO='48',MM='64',NTG='256',KO='10',BCR='ext',H='0.1',M='3',K='3',RREF='1.5',PG='10',RWALL='1',GAL_R='48',GAL_BC_G='/tmp/g48_M176.npz',GAL_BC_M0='DTN',GAL_RE='50',CONV='1',M01D='1',GKCONS='1',DECOMP='1',DOV=os.environ.get('DOV','2'),X1=os.environ.get('X1','100'),PERX='1',NPER=os.environ.get('NPER','5'))
for k in ('ZPHASE','ZIN','ZOUT'): ENV.pop(k,None)
def apply(y):
  fe='/tmp/arnP.bin'; shutil.copy(f,fe); shutil.copy(f+'.perm.npy',fe+'.perm.npy')
  d=np.memmap(fe,np.float64,'r+'); d[d.size-2*ny:]=np.r_[y.real.ravel(),y.imag.ravel()]; d.flush(); del d
  subprocess.run(['python3','couple_abc.py',fe,'48',os.environ.get('NIT','7'),cv,'/tmp/arnP_out.bin'],env=ENV,capture_output=True,cwd='/home/claude/work')
  w=np.fromfile('/tmp/arnP_out.bin').reshape(-1,2,nb,NM)[-1]; return w[0]+1j*w[1]
pack=lambda y: np.r_[y.real.ravel(),y.imag.ravel()]; unpack=lambda v: (v[:ny]+1j*v[ny:]).reshape(nb,NM)
rng=np.random.default_rng(2); y0=np.load('/tmp/phallSF.npy')[0][:,:NM]
v=pack(y0+0.3*np.linalg.norm(y0)/np.sqrt(ny)*(rng.standard_normal((nb,NM))+1j*rng.standard_normal((nb,NM)))); v/=np.linalg.norm(v)
V=[v]; Hm=np.zeros((NK+1,NK)); t0=time.time(); k0=0
if os.environ.get('RESUME'):
  A=np.load(os.environ['RESUME']); V=list(A['V']); k0=A['H'].shape[1]; Hm[:k0+1,:k0]=A['H']
for k in range(k0,NK):
  w=pack(apply(unpack(V[k])))
  for p in range(2):
    for j in range(k+1): c=V[j]@w; Hm[j,k]+=c; w=w-c*V[j]
  Hm[k+1,k]=np.linalg.norm(w); V.append(w/Hm[k+1,k])
  sg=np.linalg.svd(np.eye(k+2)[:,:k+1]-Hm[:k+2,:k+1],compute_uv=False); print('  sigma(I-Psi):',np.round(sg[-4:],4),flush=True)
  ev,W=np.linalg.eig(Hm[:k+1,:k+1]); o=np.argsort(-abs(ev)); res=Hm[k+1,k]*abs(W[-1,:])
  print('k=%d %.0fs  mu:'%(k+1,time.time()-t0),' '.join('%.4f%+.4fi(r%.1e)'%(ev[j].real,ev[j].imag,res[j]) for j in o[:6]),flush=True)
  np.savez(os.environ.get('AOUT','/tmp/arn_psi.npz'),V=np.array(V),H=Hm[:k+2,:k+1])
