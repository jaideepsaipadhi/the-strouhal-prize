# 705: lower estimate of sup_r ||U~(r,0)||_E on a k-dim subspace (disc only, zero tables, production SDC)
import numpy as np, os, sys, ctypes as C, time
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__))); from ldisc import LDisc, P
f='/tmp/c48U.bin'; cv='/tmp/cv48Ud1.bin'; h=np.fromfile(f,np.int64,10); nb,NM,NST=h[0],h[2]+1,h[7]; ny=nb*NM
D=LDisc(f,dict(CVEC=cv,OSEEN='48')); L=D.L; L.disc_norms.argtypes=[P,P,P]
def NRM(x):
  r=np.ascontiguousarray(x.real.ravel()); i=np.ascontiguousarray(x.imag.ravel()); o=np.zeros(3); L.disc_norms(r.ctypes.data_as(P),i.ctypes.data_as(P),o.ctypes.data_as(P)); return o
k=int(sys.argv[1]); rng=np.random.default_rng(7); V=[]; S=[]; t0=time.time()
mw=np.exp(-np.arange(NM)/12.)[None,:]; rw=np.exp(-np.arange(nb)/60.)[:,None]
for j in range(k):
  x=(rng.standard_normal((nb,NM))+1j*rng.standard_normal((nb,NM)))*mw*rw
  if j==0: x=np.load('/tmp/tv_smooth.npy')
  st=D.run(x)   # NST states (disc_run applies fill/pivots to x)
  V.append(x.ravel()); S.append(np.array([s.ravel() for s in st]))
  print(j,'%.0fs'%(time.time()-t0),flush=True)
V=np.array(V).T; S=np.array(S)          # S: k x NST x ny
# energy Gram via polarisation using disc_norms (E = x^* M x): Gram G_ij = <x_i,x_j>_M
def gram(X):
  n=X.shape[1]; G=np.zeros((n,n),complex)
  e=[NRM(X[:,i])[0] for i in range(n)]
  for i in range(n):
    G[i,i]=e[i]
    for j in range(i+1,n):
      a=NRM(X[:,i]+X[:,j])[0]; b=NRM(X[:,i]-X[:,j])[0]; c=NRM(X[:,i]+1j*X[:,j])[0]; d=NRM(X[:,i]-1j*X[:,j])[0]
      G[i,j]=((a-b)+1j*(c-d))/4; G[j,i]=np.conj(G[i,j])
  return G
G0=gram(V); w0,Q0=np.linalg.eigh(G0); keep=w0>1e-12*w0.max(); B=Q0[:,keep]/np.sqrt(w0[keep])   # orthonormal coords
best=[]
for n in list(range(0,NST,8))+[NST-1]:
  Gn=gram(S[:,n,:].T); A=B.conj().T@Gn@B; best.append((n,np.sqrt(np.linalg.eigvalsh(A).max())))
  print('t=%.1f  max amplification on subspace %.3e'%((n+1)*0.1,best[-1][1]),flush=True)
np.save('/tmp/mtilde.npy',np.array(best))
