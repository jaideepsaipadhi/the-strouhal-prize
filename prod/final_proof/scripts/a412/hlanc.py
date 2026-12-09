# 819: Lanczos for lambda_max(|H_i|) in D-norm on Y inputs
import os, numpy as np
exec(open('hvp.py').read())
_g={}; os.environ.setdefault('IT','0'); os.environ.setdefault('KK','1'); exec(open('nkwpow.py').read(),_g)
Dm_,Di_,DmT_,DiT_=_g['Dm'],_g['Di'],_g['DmT'],_g['DiT']; nY=2*F.nY; NT_=_g['K_'].n
def Kop(u,k):
  h=Di_(np.r_[u,np.zeros(NT_-nY)])[:nY]; Hh=hvp(np.r_[h,np.zeros(len(F.pack(np.zeros((nb,NM),complex),A.zero_carry()))-nY)] if False else np.r_[h,np.zeros(NT_-nY)],k)
  return DiT_(np.r_[Hh[:nY],np.zeros(NT_-nY)])[:nY]
for k,i in enumerate(IW):
  rng=np.random.default_rng(i); q=rng.standard_normal(nY); q/=np.linalg.norm(q); Q=[q]; al=[]; be=[]
  for j in range(int(os.environ.get('NL','14'))):
    w=Kop(Q[-1],k); a=Q[-1]@w; w-=a*Q[-1]
    if be: w-=be[-1]*Q[-2]
    for qq in Q: w-=(qq@w)*qq
    b=np.linalg.norm(w); al.append(a); be.append(b); Q.append(w/b)
    T=np.diag(al)+np.diag(be[:-1],1)+np.diag(be[:-1],-1); ev=np.linalg.eigvalsh(T)
    ew,S=np.linalg.eigh(T); jj=np.argmax(abs(ew)); np.save('/tmp/hstar_v%d.npy'%i,np.array(Q[:len(al)]).T@S[:,jj])
    print('v%d step %d  extreme Ritz %.4e %.4e  |H|~%.4e'%(i,j+1,ev[0],ev[-1],max(abs(ev[0]),abs(ev[-1]))),flush=True)
