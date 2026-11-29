# 590: Arnoldi on the closed coupled period map (disc + strip + conveyor + 1D m=0).  state = (disc y, strip z, conveyor g)
import numpy as np, os, subprocess, shutil, sys, time
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; NK=int(sys.argv[1]); h=np.fromfile(f,np.int64,10); nb,NM=h[0],h[2]+1; ny=nb*NM
ENV=dict(os.environ,RO='48',MM='64',NTG='256',KO='10',BCR='ext',H='0.1',M='3',K='3',RREF='1.5',PG='10',RWALL='1',GAL_R='48',GAL_BC_G='/tmp/g48_M176.npz',GAL_BC_M0='DTN',GAL_RE='50',CONV='1',M01D='1',GKCONS='1',DECOMP='1',DOV='2',X1='100')
ENV.pop('ZPHASE',None)
NG=int(os.environ.get('NGC','6000')); EW=float(os.environ.get('EW','0.1'))   # exterior scaling (weight EW^2)
def apply(y,z,g,tag):
  fe='/tmp/arnU.bin'; shutil.copy(f,fe); shutil.copy(f+'.perm.npy',fe+'.perm.npy')
  d=np.memmap(fe,np.float64,'r+'); d[d.size-2*ny:]=np.r_[y.real.ravel(),y.imag.ravel()]; d.flush(); del d
  np.savez('/tmp/arn_zin.npz',z=z,g=g)
  r=subprocess.run(['python3','couple_abc.py',fe,'48',os.environ.get('NIT','3'),cv,'/tmp/arn_out.bin'],env=dict(ENV,ZIN='/tmp/arn_zin.npz',ZOUT='/tmp/arn_zout.npz',NG=str(NG)),capture_output=True,text=True,cwd='/home/claude/work')
  w=np.fromfile('/tmp/arn_out.bin').reshape(-1,2,nb,NM)[-1]; Z=np.load('/tmp/arn_zout.npz'); gg=np.zeros(NG); gz=Z['g'][:NG]; gg[:len(gz)]=gz
  return w[0]+1j*w[1], Z['z'], gg
# inner product: disc coefficient l2 + strip l2 + conveyor l2 (eigenvalues do not depend on it)
def pack(y,z,g): return np.r_[y.real.ravel(),y.imag.ravel(),EW*z.ravel(),EW*g]
def unpack(v):
  a=v[:ny]+1j*v[ny:2*ny]; zz=v[2*ny:2*ny+NZ].reshape(ZS)/EW; return a.reshape(nb,NM),zz,v[2*ny+NZ:]/EW
# strip shape from a dry instantiation
sys.path.insert(0,'/home/claude/work'); from stripbase import make
S=make(x0=36.,x1=100.,Y=12.,h=0.25); ZS=S.X.shape; NZ=S.X.size
rng=np.random.default_rng(1); y0=np.load('/tmp/phallSF.npy')[0][:,:NM]   # start vector: the phase mode's disc part (contains the phase mode) + noise
v=pack(y0+0.1*np.linalg.norm(y0)/np.sqrt(ny)*(rng.standard_normal((nb,NM))+1j*rng.standard_normal((nb,NM))),np.zeros(ZS),np.zeros(NG)); v/=np.linalg.norm(v)
V=[v]; Hm=np.zeros((NK+1,NK)); t0=time.time()
for k in range(NK):
  yk,zk,gk=unpack(V[k]); w=pack(*apply(yk,zk,gk,k))
  for j in range(k+1): Hm[j,k]=V[j]@w; w=w-Hm[j,k]*V[j]
  for j in range(k+1): c=V[j]@w; Hm[j,k]+=c; w=w-c*V[j]
  Hm[k+1,k]=np.linalg.norm(w); V.append(w/Hm[k+1,k])
  ev=np.linalg.eigvals(Hm[:k+1,:k+1]); ev=ev[np.argsort(-abs(ev))]
  print('k=%d  %.0fs  |mu|:'%(k+1,time.time()-t0),np.round(abs(ev[:8]),4),flush=True)
  np.savez(os.environ.get('AOUT','/tmp/arn_cpl.npz'),V=np.array(V),H=Hm[:k+2,:k+1])
