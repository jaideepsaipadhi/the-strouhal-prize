import numpy as np
n=1601; L_=14.0; eta=np.linspace(-L_,L_,n); h=eta[1]-eta[0]
w=np.where(np.abs(eta)<=6,np.exp(eta**2/4),np.exp(9)*(np.abs(eta)/6)**6.92)
G=np.exp(-eta**2/4); pD=eta*G/2; pDp=np.gradient(pD,h); c1=-pD-eta*pDp/2
# integration operators (trapezoid): F phi = int_eta^inf, J = int_0^eta
T=np.tril(np.ones((n,n)))*h; T-= np.eye(n)*h/2; T[:,0]-=h/2; T[0,0]=0  # cumulative from left
Fm=(T[-1][None,:]-T)          # int_eta^L
i0=n//2; Jm=T-T[i0][None,:]   # int_0^eta
Wh=np.diag(np.sqrt(w)); Wih=np.diag(1/np.sqrt(w))
# odd subspace projector
Pm=np.eye(n)[::-1]; Po=(np.eye(n)-Pm)/2
def nrm(A): return np.linalg.norm(Wh@A@Wih@Po,2)
D=np.diag
K=D(pDp)@Jm@Fm
N=D(G)-D(c1)@Fm+D(pDp*eta/2)@Fm
KL_equiv=D(pDp)@(-np.eye(n)+D(eta/2)@Fm)      # K L phi = pD'(-phi + eta f/2)
print("||G||",nrm(D(G))," ||K||",nrm(K)," ||G+K||",nrm(D(G)+K)," ||N||",nrm(N)," ||KL||",nrm(KL_equiv))
e0=0.16716
print("eps0*||G+K||",e0*nrm(D(G)+K))
