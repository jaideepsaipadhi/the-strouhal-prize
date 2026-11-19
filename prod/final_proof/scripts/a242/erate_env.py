# 242: frozen-x energy rate of the TRUE-deficit one-way k-harmonic generator in H = L^2(e^{eta^2/4}).
# omega_k = e^{lam_k x} phi/(x sqrt nu), eta = y/sqrt(nu x); Oseenlet deficit eps G, V = eps sqrt(nu/x) eta G/2.
# phi_x = A phi,  A = lam eps G/c + (1/x)[phi''/c + (eta/2)phi' + phi] - (V/(c sqrt(nu x))) phi' - M/c,  c = 1 - eps G - 2 nu lam.
# Reports mu(x) = max eig Herm_H(A) (per unit x) on the parity class of k, split: base (eps=0) and full; kappa_k = -Re lam_k.
# Net exponential rate = -kappa_k + mu - 1/(2x)*[odd k]  (the flux factor (x/R)^{1/2} is kept separately).  IND (numpy, FD).
import numpy as np, sys
import os; nu=float(os.environ.get("NU",2/65)); Om=float(sys.argv[1]); D=float(sys.argv[2]); R0=200.0
eps0=D/(2*np.sqrt(np.pi*nu*R0))
n=int(sys.argv[3]) if len(sys.argv)>3 else 401; L=14.0
import os; BETA=float(os.environ.get("BETA","0.25"))
eta=np.linspace(-L,L,n); h=eta[1]-eta[0]; rho=np.exp(BETA*eta**2); G=np.exp(-eta**2/4)
G1=-eta/2*G; G2=(eta**2/4-0.5)*G
I=np.eye(n)
D1=(np.diag(np.ones(n-1),1)-np.diag(np.ones(n-1),-1))/(2*h)
D2=(np.diag(np.ones(n-1),1)-2*I+np.diag(np.ones(n-1),-1))/h**2
S=np.sqrt(rho*h)
def gen(k,x,eps_on=1.0,M_on=1.0):
    lam=(1-np.sqrt(1+4j*nu*k*Om))/(2*nu); a=abs(lam.imag)
    eps=eps_on*eps0*np.sqrt(R0/x); w=np.sqrt(nu*x)
    c=1-eps*G-2*nu*lam; V=0.5*eps*np.sqrt(nu/x)*eta*G
    A=np.diag(lam*eps*G/c)+(1/x)*(np.diag(1/c)@D2+np.diag(eta/2)@D1+I)-np.diag(V/(c*w))@D1
    if M_on:
        Dd=np.abs(eta[:,None]-eta[None,:])*w; sg=np.sign(eta[:,None]-eta[None,:]); E=np.exp(-a*Dd)
        Kv=-0.5j*np.sign(k)*E*w*h/(x*np.sqrt(nu)); Ku=-0.5*sg*E*w*h/(x*np.sqrt(nu))
        dyO=eps*G2/(nu*x); dxO=-(eps/(x*w))*(G1+0.5*eta*G2)
        M=x*np.sqrt(nu)*(dyO[:,None]*Kv+dxO[:,None]*Ku)
        A=A-np.diag(1/c)@M
    return A,lam
def mu(A,par):
    Al=S[:,None]*A/S[None,:]
    P=np.zeros((n,(n+1)//2 if par==0 else (n-1)//2))
    m=n//2; j=0
    for i in range(m,n):
        if par==0: v=np.zeros(n); v[i]=1; v[n-1-i]=1
        else:
            if i==m: continue
            v=np.zeros(n); v[i]=1; v[n-1-i]=-1
        P[:,j]=v/np.linalg.norm(v); j+=1
    B=P.T@Al@P; H=0.5*(B+B.conj().T); return np.max(np.linalg.eigvalsh(H))
if __name__=='__main__':
    ks=[int(s) for s in sys.argv[4].split(',')] if len(sys.argv)>4 else [1,2,3]
    print(f"Om={Om} D={D} eps0={eps0:.6f} n={n}")
    for k in ks:
        par=0 if k%2 else 1
        for x in [float(v) for v in os.environ.get("XS","200,250,300,400,600,1000,2000").split(",")]:
            A0,lam=gen(k,x,0,0); A1,_=gen(k,x,1,0); A2,_=gen(k,x,1,1)
            m0,m1,m2=mu(A0,par),mu(A1,par),mu(A2,par)
            kap=-lam.real; fl=0.5/x if par==0 else 0.0
            print(f"k={k} x={x:6.0f} kap={kap:.4e} mu_base={m0:.4e} mu_def={m1:.4e} mu_full={m2:.4e} flux={fl:.4e}  net={-kap+m2-fl:+.4e} (x*mu_base={x*m0:.3f})",flush=True)
