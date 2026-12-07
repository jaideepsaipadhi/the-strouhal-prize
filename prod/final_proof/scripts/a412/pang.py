import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy'); muT=np.load('/tmp/floqcT_vals.npy'); W=np.load('/tmp/floqcT_vecs.npy')
o=np.argsort(-abs(mu)); print('top mu',np.round(mu[o[:12]],4))
def cs(sel):
  js=[np.argmin(abs(mu-t)) for t in sel]; ks=[np.argmin(abs(muT-mu[j])) for j in js]
  R=np.linalg.qr(np.stack([Dm(V[:,j]) for j in js],1))[0]; L=np.linalg.qr(np.stack([DiT(W[:,k]) for k in ks],1))[0]
  s=np.linalg.svd(L.conj().T@R,compute_uv=False); return np.round(mu[js],4),s
for sel in ([0.9574],[1.0],[1.0,0.9574],[1.0,0.9574,0.9643],[1.0,0.9574,0.9643,0.9417]):
  print(sel, cs(sel),flush=True)
j=np.argmin(abs(mu-0.9574)); k=np.argmin(abs(muT-mu[j])); v=np.real(Dm(V[:,j])); w=np.real(DiT(W[:,k]))
print('v blocks',bk(v/np.linalg.norm(v))); print('w blocks',bk(w/np.linalg.norm(w)))
for nm_,q in [('Y',slice(0,2*F.nY))]+list(sl.items()):
  print(nm_,'block cos %.3e'%(abs(v[q]@w[q])/np.linalg.norm(v)/np.linalg.norm(w)))
