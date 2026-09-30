# closed-form |b_n(R0,0)| via Fourier rep of the Cauchy kernel + Fourier transform of Hermite functions (220 §1)
# |b_n| = (2pi)^{-1} c0 ∫_0^∞ du w_n(u) I_n(u),  w_n = 2^{n/2} u^n e^{-u^2}/sqrt(n!),  c0 = 2^{1/4}(2pi)^{1/4}
# I_n(u) = ∫_0^∞ ds (sqrt(nu) x)^{-1} (R0/x)^{(n-1)/2} e^{-u s/sqrt(nu x)},  x = R0+s
import numpy as np, sys
from scipy.special import gammaln
nu=2/65; R0=200.0; c0=2**0.25*(2*np.pi)**0.25
s=np.concatenate([[0],np.geomspace(1e-7,1e6,3000)]); ws=np.zeros_like(s); d=np.diff(s); ws[:-1]+=d/2; ws[1:]+=d/2
x=R0+s
def bn(n):
    up=np.sqrt(n/2); u=np.linspace(max(1e-9,up-9),up+9,1201) if n>20 else np.linspace(1e-9,up+12,2401)
    wu=np.gradient(u)
    lw=(n/2)*np.log(2)+n*np.log(u)-u**2-0.5*gammaln(n+1)
    G=np.exp(-np.outer(u,s/np.sqrt(nu*x)))*((R0/x)**((n-1)/2)/(np.sqrt(nu)*x))[None,:]
    return c0/(2*np.pi)*np.sum(wu*np.exp(lw)*(G@ws))
if __name__=='__main__':
    N=int(sys.argv[1]); b=np.array([bn(n) for n in range(1,N+1,2)])
    print('b1',b[0],'b3',b[1]); cs=np.sqrt(np.cumsum(b**2))
    for k in [41,121,241,961,N]:
        if k<=N: print(k,cs[(k-1)//2],b[(k-1)//2])
    np.save('bn_%d.npy'%N,b)
