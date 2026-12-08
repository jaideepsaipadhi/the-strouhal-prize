import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
nY=2*F.nY; L=np.load('/tmp/psi_0.npy'); P3=np.load('/tmp/psi_1pc3.npy'); Q=np.load('/tmp/psi_1impl3.npy')
D=lambda a: Dm(np.r_[a,np.zeros(K_.n-nY)])[:nY]
for j,(i,k) in enumerate([(0,0),(2,1)]):
  l,b,q=D(L[i]),D(P3[k]),D(Q[j]); n=np.linalg.norm(l)
  print('v%d lag-impl3 %.3e  inlPC3-impl3 %.3e  lag-inlPC3 %.3e'%(i+1,np.linalg.norm(l-q)/n,np.linalg.norm(b-q)/n,np.linalg.norm(l-b)/n))
