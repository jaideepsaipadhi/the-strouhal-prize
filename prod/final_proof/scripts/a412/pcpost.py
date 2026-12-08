import os, numpy as np; os.environ['IT']='0'; os.environ['KK']='1'
exec(open('nkwpow.py').read())
nY=2*F.nY; L=np.load('/tmp/psi_0.npy'); I0=np.load('/tmp/psi_1.npy'); P3=np.load('/tmp/psi_1pc3.npy')
D=lambda a: Dm(np.r_[a,np.zeros(K_.n-nY)])[:nY]
for j,i in enumerate([0,2,4]):
  l,a,b=D(L[i]),D(I0[i]),D(P3[j]); n=np.linalg.norm(l)
  print('v%d |Psi| %.2f  lag-inl0 %.3e  lag-inlPC3 %.3e  inl0-inlPC3 %.3e'%(i+1,n,np.linalg.norm(l-a)/n,np.linalg.norm(l-b)/n,np.linalg.norm(a-b)/n))
