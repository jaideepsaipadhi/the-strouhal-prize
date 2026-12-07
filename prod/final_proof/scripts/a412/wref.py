# 795: refine right & left eigvecs of the 0.9574 mode of raw (Rp-restricted) E by Arnoldi, check residuals
import os, numpy as np, time; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
import nkmf as K
side=os.environ.get('SIDE','L'); op=(lambda x: K.Rp(F.EmvT(K.Rp(x)))) if side=='L' else (lambda x: K.Rp(F.Emv(K.Rp(x))))
V=np.load('/tmp/floqc_vecs.npy'); mu=np.load('/tmp/floqc_vals.npy'); muT=np.load('/tmp/floqcT_vals.npy'); W=np.load('/tmp/floqcT_vecs.npy')
j=np.argmin(abs(mu-0.9574)); k=np.argmin(abs(muT-mu[j])); x=np.real(W[:,k] if side=='L' else V[:,j]); x=K.Rp(x)
m=int(os.environ.get('MA','20')); n=len(x); Vk=np.zeros((m+1,n)); H=np.zeros((m+1,m)); Vk[0]=x/np.linalg.norm(x); t0=time.time()
for i in range(m):
  u=op(Vk[i])
  if i==0: print('initial residual %.3e'%np.linalg.norm(u-mu[j].real*Vk[0]),flush=True)
  for _ in range(2): h=Vk[:i+1]@u; u-=h@Vk[:i+1]; H[:i+1,i]+=h
  H[i+1,i]=np.linalg.norm(u); Vk[i+1]=u/H[i+1,i]
  if i%4==3 or i==m-1:
    ev,S=np.linalg.eig(H[:i+1,:i+1]); q=np.argmin(abs(ev-0.9574)); r=abs(H[i+1,i]*S[-1,q])
    print('m=%d ritz %s res %.2e (%.0fs)'%(i+1,np.round(ev[q],6),r,time.time()-t0),flush=True)
    np.save('/tmp/wref_%s.npy'%side,np.real(S[:,q]@Vk[:i+1]))
