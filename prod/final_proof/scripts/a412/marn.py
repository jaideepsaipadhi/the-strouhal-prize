# 795: Arnoldi on M = D QE D^-1 to find what drives the resolvent growth in 794
import os, numpy as np, time; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
x=np.load(os.environ.get('XSEED','/tmp/marn_io.npy'))[0]+np.load(os.environ.get('XSEED','/tmp/marn_io.npy'))[1]; m=int(os.environ.get('MA','40')); n=len(x)
Vk=np.zeros((m+1,n)); Hh=np.zeros((m+1,m)); Vk[0]=x/np.linalg.norm(x); t0=time.time()
for j in range(m):
  u=M(Vk[j])
  for _ in range(2):
    h=Vk[:j+1]@u; u-=h@Vk[:j+1]; Hh[:j+1,j]+=h
  Hh[j+1,j]=np.linalg.norm(u); Vk[j+1]=u/Hh[j+1,j]
  if j%5==4 or j==m-1:
    ev,S=np.linalg.eig(Hh[:j+1,:j+1]); o=np.argsort(-abs(ev))[:6]
    res=abs(Hh[j+1,j]*S[-1,o])
    G=np.linalg.inv(np.eye(j+1)-Hh[:j+1,:j+1]); 
    print('m=%d (%.0fs) top ritz'%(j+1,time.time()-t0),np.round(ev[o],4),'res',np.array2string(res,precision=2),' ||(I-H)^-1||=%.1f'%np.linalg.norm(G,2),flush=True)
    np.save(os.environ.get('OUTA','/tmp/marn.npy'),{'V':Vk[:j+2],'H':Hh[:j+2,:j+1]},allow_pickle=True)
