# rigorous-form per-mode upper bound U_n >= |b_n(z)| for all z in the closed disc (220 §1.3); float evaluation here, arb in cert
import numpy as np
from scipy.special import gammaln
nu=2/65; R0=200.0; c0=2**0.25*(2*np.pi)**0.25
def U(n,S):
    n=np.asarray(n,float); m=(n-1)/2; cs=np.sqrt(nu*(R0+S)); k=m*cs/(R0+S); rho=R0/(R0+S)
    lpre=np.log(c0/(2*np.pi))+(n/2)*np.log(2)-0.5*gammaln(n+1)
    t1=np.exp(lpre+gammaln(n/2)-np.log(2))*cs/(np.sqrt(nu)*R0)*np.sqrt(n/2)/(np.sqrt(n/2)+k)
    t2=np.exp(lpre+gammaln((n+1)/2)-np.log(2)+m*np.log(rho))/(np.sqrt(nu)*np.maximum(m,1e-300))
    return t1+t2
if __name__=='__main__':
    b=np.load('bn_241.npy'); n=np.arange(1,242,2)
    for S in [5,10,20,40]:
        u=U(n,S); print(S,'ratio U/b at n=3,41,121,241:',[round(x,3) for x in (u/b)[[1,20,60,120]]])
