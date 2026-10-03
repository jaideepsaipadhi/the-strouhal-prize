import numpy as np
n=1601; eta=np.linspace(-14,14,n); h=eta[1]-eta[0]
w=np.where(np.abs(eta)<=6,np.exp(eta**2/4),np.exp(9)*(np.abs(eta)/6)**6.92)
G=np.exp(-eta**2/4); pD=eta*G/2; pDp=(1-eta**2/2)*G/2; c1=-pD-eta*pDp/2
T=np.tril(np.ones((n,n)))*h; T-=np.eye(n)*h/2; T[:,0]-=h/2; T[0,0]=0
Fm=T[-1][None,:]-T; Jm=T-T[n//2][None,:]; D=np.diag
Wh=np.sqrt(w)
def hs(A): B=Wh[:,None]*A/Wh[None,:]; return np.sqrt((B**2).sum()/h)   # kernel A/h ; HS = sqrt(sum |k|^2 h^2)=sqrt(sum A^2/h^2*h^2)
K=D(pDp)@Jm@Fm; Ncomp=-D(c1)@Fm+D(pDp*eta/2)@Fm
print("HS K",hs(K)," HS (N-G part)",hs(Ncomp)," HS pD'(eta/2)F",hs(D(pDp*eta/2)@Fm)," sup|pD'|",np.abs(pDp).max())
nK=hs(K); nN=1+hs(Ncomp); nM=1+nK; nKL=np.abs(pDp).max()+hs(D(pDp*eta/2)@Fm); e=0.16716
print("crude: ||M||<=",nM," eps||M||",e*nM)
