import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, sys, os, time
d=sys.argv[1]; NT=int(sys.argv[2]); NP=int(sys.argv[3]); nb=int(sys.argv[4])
Om,K,N=np.load(d+'/mono_meta.npy'); K=int(K.real); N=int(N.real); Om=float(Om.real)
M=sp.load_npz(d+'/mono_M.npz').tocsr(); A={q:sp.load_npz(d+'/mono_A%d.npz'%q).tocsr() for q in range(-K,K+1)}
alg=np.asarray(abs(M).sum(1)).ravel()==0; h=2*np.pi/Om/NT
L=(M+0.5*h*A[0]).tolil(); L[np.where(alg)[0],:]=A[0].tolil()[np.where(alg)[0],:]; F=spl.splu(L.tocsc())
Ma=(M-0.5*h*A[0]).tocsr()
def E(t,X): return sum((A[q]@X)*np.exp(1j*q*Om*t) for q in A if q!=0)
rng=np.random.default_rng(3); X=np.zeros((N,nb),complex); X[~alg]=rng.standard_normal(((~alg).sum(),nb)); Xs=[X.copy()]
t=0; Eprev=None; t0=time.time()
for p in range(NP):
  for n in range(NT):
    En=E(t,X); Ee=En if Eprev is None else 1.5*En-0.5*Eprev
    R=Ma@X-h*Ee; R[alg]=0; X=F.solve(R); Eprev=En; t+=h
  Xs.append(X.copy()); print('period',p+1,'%.0fs'%(time.time()-t0),flush=True)
np.save('/tmp/imex_X.npy',np.array(Xs))
V=np.hstack(Xs[:-1]); W=np.hstack(Xs[1:]); Q,Rr=np.linalg.qr(V); H=Q.conj().T@W@np.linalg.pinv(Rr)
ev=np.linalg.eigvals(H); e=ev[np.argsort(-abs(ev))][:6]; print('top mu',np.round(e,3),'|mu|',np.round(abs(e),3))
