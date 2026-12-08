import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
G_=np.load('/tmp/gkl.npz'); V=G_['V']; al=G_['al']; be=G_['be']; k=len(al)
B=np.diag(al)+np.diag(be[:-1],1); U,s,Wt=np.linalg.svd(B)
R=Wt@V[:k]   # right singular vectors (Ritz)
for i in range(int(os.environ.get('NV','4'))):
  v=R[i]/np.linalg.norm(R[i]); np.save('/tmp/w_v%d.npy'%(i+1),DmT(v)); np.save('/tmp/v%draw.npy'%(i+1),Di(v)); print(i+1,'sigma %.1f'%s[i],bk(v))
