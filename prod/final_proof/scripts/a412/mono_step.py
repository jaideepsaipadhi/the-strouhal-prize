import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, time, os, sys
Om,K,N=np.load('/tmp/mono_meta.npy'); K=int(K.real); N=int(N.real); Om=float(Om.real)
M=sp.load_npz('/tmp/mono_M.npz').tocsc(); A={q:sp.load_npz('/tmp/mono_A%d.npz'%q).tocsc() for q in range(-K,K+1)}
NT=int(os.environ.get('NT','256')); T=2*np.pi/Om; h=T/NT
bcr=np.where(np.asarray(abs(M).sum(1)).ravel()==0)[0]
def At(t): return sum(A[q]*np.exp(1j*q*Om*t) for q in A)
f='/tmp/mono_state.npz'
if os.path.exists(f): z=np.load(f); P=z['P']; n0=int(z['n'])
else: P=np.eye(N,dtype=complex); n0=0
tlim=float(sys.argv[1]) if len(sys.argv)>1 else 500; t0=time.time(); A0=At(n0*h)
while n0<NT and time.time()-t0<tlim:
  A1=At((n0+1)*h)
  L=(M+0.5*h*A1).tolil(); L[bcr,:]=A1.tolil()[bcr,:]; L=L.tocsc()
  R=(M-0.5*h*A0)@P; R[bcr,:]=0
  P=spl.splu(L).solve(R); n0+=1; A0=A1
  if n0%4==0: print('step',n0,'%.0fs'%(time.time()-t0),flush=True)
np.savez(f,P=P,n=n0); print('done through',n0,'of',NT)
