# k=1 residual operator M(x): phi -> x*sqrt(nu)*(u_k . grad Omega_bar), frozen-x (locally parallel) Biot-Savart for a mode e^{i a x} f(y).
# H = L^2(e^{eta^2/4} d eta).  Returns ||M||_H, ||Herm M||_H (energy rate), per unit x.  IND (numpy).
import numpy as np, sys
nu=2/65; R0=200.0; Om=0.4365431628; eps0=0.155052; k=1
lam=(1-np.sqrt(1+4j*nu*k*Om))/(2*nu); a=abs(lam.imag)
n=481; eta=np.linspace(-16,16,n); h=eta[1]-eta[0]; rho=np.exp(eta**2/4)
G=np.exp(-eta**2/4); G1=-eta/2*G; G2=(eta**2/4-0.5)*G
S=np.sqrt(rho*h)  # H-isometry: phi -> S*phi in l2
def ops(x):
    w=np.sqrt(nu*x); eps=eps0*np.sqrt(R0/x)
    D=np.abs(eta[:,None]-eta[None,:])*w; sg=np.sign(eta[:,None]-eta[None,:])
    E=np.exp(-a*D)
    # f(y)=phi/(x sqrt nu); dy'=w deta'
    Kv=-0.5j*E*w*h/(x*np.sqrt(nu))           # v = Kv @ phi
    Ku=-0.5*sg*E*w*h/(x*np.sqrt(nu))         # u = Ku @ phi
    dyO=eps*G2/(nu*x); dxO=-(eps/(x*w))*(G1+0.5*eta*G2)
    M=x*np.sqrt(nu)*(dyO[:,None]*Kv+dxO[:,None]*Ku)
    Ml=S[:,None]*M/S[None,:]
    nM=np.linalg.norm(Ml,2); Hm=0.5*(Ml+Ml.conj().T); rE=np.max(np.abs(np.linalg.eigvalsh(Hm)))
    # v-part only, and sheet heuristic
    return eps,nM,rE
if __name__=='__main__':
    for x in [200,210,250,300,370,500,1000,3000]:
        e,nM,rE=ops(x); print('x %6g eps %.4f ||M|| %.4e Herm %.4e  ||M||/(eps/x) %.1f  ||M||*sqrt(nu x)/eps %.3f'%(x,e,nM,rE,nM*x/e,nM*np.sqrt(nu*x)/e),flush=True)
