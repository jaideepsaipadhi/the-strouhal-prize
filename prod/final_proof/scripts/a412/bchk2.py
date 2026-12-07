import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
x=np.load(os.environ.get('XC','/tmp/best_x.npy'))
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy'); muT=np.load('/tmp/floqcT_vals.npy'); W=np.load('/tmp/floqcT_vecs.npy')
tot=0
for tgt in (0.9574,0.9643,0.9417,0.9669+0.1j,0.8838+0.1j):
  j=np.argmin(abs(mu-tgt)); k=np.argmin(abs(muT-mu[j]))
  v=Dm(V[:,j]); w=DiT(W[:,k]); a=(w.conj()@x)/(w.conj()@v)
  g=abs(a)*np.linalg.norm(v)/abs(1-mu[j]); tot+=g
  print('mode %s: |a v|=%.3e  predicted |(I-M)^-1 x| share %.1f  1/cosg=%.0f'%(np.round(mu[j],4),abs(a)*np.linalg.norm(v),g,np.linalg.norm(v)*np.linalg.norm(w)/abs(w.conj()@v)),flush=True)
print('sum',tot)
