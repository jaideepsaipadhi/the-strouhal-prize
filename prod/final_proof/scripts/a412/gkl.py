# 801: Golub-Kahan-Lanczos on A=(I-M)^-1 restricted to range(Q) (exact spectral complement), top singular triples
import os, numpy as np, time
exec(open('best.py').read().split("ck=os.environ.get('CK','/tmp/best_x.npy')")[0])
_L=np.c_[np.real(np.stack([DiT(K_.WW[:,i]) for i in range(K_.WW.shape[1])],1)),np.imag(np.stack([DiT(K_.WW[:,i]) for i in range(K_.WW.shape[1])],1))]
_ex=np.zeros(K_.n,bool); _ex[K_.im0]=True; _ex[K_.bdz]=True; _L[_ex]=0
_Lq=np.linalg.qr(_L[:,np.linalg.svd(_L,compute_uv=False)>1e-10*np.linalg.norm(_L)])[0]
def Pp(u): u=u.copy(); u[_ex]=0; return u-_Lq@(_Lq.T@u)
Af=lambda v: Pp(neu(M,Pp(v),tol=4e-3)); At=lambda u: Pp(neu(MT,Pp(u),tol=4e-3))
ck='/tmp/gkl.npz'; NS=int(os.environ.get('NS','8'))
if os.path.exists(ck): d=np.load(ck); Vs=list(d['V']); Us=list(d['U']); al=list(d['al']); be=list(d['be']); print('resume',len(al),flush=True)
else:
  v=Pp(np.load('/tmp/bestr_x.npy')+0.3*np.random.default_rng(1).standard_normal(K_.n)); v/=np.linalg.norm(v); Vs=[v]; Us=[]; al=[]; be=[]
t0=time.time()
while len(al)<NS:
  v=Vs[-1]; u=Af(v)
  if Us: u-=be[-1]*Us[-1]
  for q in Us: u-=(q@u)*q
  a=np.linalg.norm(u); u/=a; Us.append(u); al.append(a)
  w=At(u)-a*v
  for q in Vs: w-=(q@w)*q
  b=np.linalg.norm(w); be.append(b); Vs.append(w/b)
  B=np.diag(al)+np.diag(be[:-1],1); s=np.linalg.svd(B,compute_uv=False)
  print('step %d (%.0fs) alpha %.3f beta %.3f  sv %s'%(len(al),time.time()-t0,a,b,np.array2string(s[:6],precision=2)),flush=True)
  np.savez(ck,V=np.array(Vs),U=np.array(Us),al=al,be=be)
