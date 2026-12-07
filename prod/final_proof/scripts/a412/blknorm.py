import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
rng=np.random.default_rng(2); B=[('Y',slice(0,2*F.nY))]+list(sl.items()); N=np.zeros((len(B),len(B)))
for j,(tj,qj) in enumerate(B):
  x=np.zeros(K_.n); x[qj]=rng.standard_normal(qj.stop-qj.start); x=Di(K_.Q(Dm(x))); x[:]=x; 
  x=np.where(np.arange(K_.n)>=0,x,0); xs=np.zeros(K_.n); xs[qj]=x[qj]; xs/=np.linalg.norm(xs)
  y=M(xs); N[:,j]=[np.linalg.norm(y[q]) for _,q in B]; print(tj,np.round(N[:,j],3),flush=True)
np.save('/tmp/blkN.npy',N); print([t for t,_ in B])
