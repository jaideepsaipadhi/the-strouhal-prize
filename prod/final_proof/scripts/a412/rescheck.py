import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy'); muT=np.load('/tmp/floqcT_vals.npy'); W=np.load('/tmp/floqcT_vecs.npy')
j=np.argmin(abs(mu-0.9574)); k=np.argmin(abs(muT-mu[j]))
v=np.real(Dm(V[:,j])); w=np.real(DiT(W[:,k])); v/=np.linalg.norm(v); w/=np.linalg.norm(w)
print('mu',mu[j],muT[k],'cos',abs(w@v),flush=True)
Mv=M(v); print('right res', np.linalg.norm(Mv-mu[j].real*v), 'rq', v@Mv,flush=True)
Mw=MT(w); print('left res', np.linalg.norm(Mw-mu[j].real*w), 'rq', w@Mw,flush=True)
np.save('/tmp/rc.npy',np.array([v,w,Mv,Mw]))
