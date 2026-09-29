"""Bound the shell-map norm directly: the similarity semigroup is the EXACT Mehler/heat kernel.
S_lambda v(eta) = sqrt(lambda/(4 pi (lambda-1))) int exp(-(sqrt(lambda) eta - xi)^2/(4(lambda-1))) v(xi) dxi
Neutral mode g = exp(-eta^2/4) (eigenvalue 1); left eigenvector = mass functional (heat preserves mass).
Compute ||S_lambda Q|| in L^2(beta) = L^2((1+eta^2)^beta d eta).  Usage: python3 mehler.py [beta] [L] [N]"""
import numpy as np, sys
beta=float(sys.argv[1]) if len(sys.argv)>1 else 2.0
L=float(sys.argv[2]) if len(sys.argv)>2 else 40.0
N=int(sys.argv[3]) if len(sys.argv)>3 else 1600
eta=np.linspace(-L,L,N); h=eta[1]-eta[0]
w=(1+eta**2)**beta                       # weight in the measure
g=np.exp(-eta**2/4); mass_g=g.sum()*h
print(f'beta={beta} L={L} N={N}')
print(f'{"lambda":>10} {"Delta_s":>8} {"||S Q||":>10} {"lam^-1/2":>10} {"M_equiv":>9} {"check ||S g - g||":>18}')
for lam in (1.5,2,4,10,100,1e3,1e4,1e6):
    s=np.sqrt(lam); d=4*(lam-1)
    K=np.sqrt(lam/(np.pi*d))*np.exp(-(s*eta[:,None]-eta[None,:])**2/d)*h   # (i,j) = K(eta_i, xi_j) * h
    Sg=K@g; err=np.sqrt(((Sg-g)**2*w).sum()*h)/np.sqrt((g**2*w).sum()*h)
    # Q v = v - (mass(v)/mass(g)) g   -> matrix
    Q=np.eye(N)-np.outer(g,np.ones(N)*h)/mass_g
    A=K@Q
    Wh=np.sqrt(w*h); B=(Wh[:,None]*A)/Wh[None,:]      # similarity transform to plain l^2
    nrm=np.linalg.svd(B,compute_uv=False)[0]
    ds=np.log(lam)
    print(f'{lam:10.3g} {ds:8.3f} {nrm:10.5f} {lam**-0.5:10.5f} {nrm*np.exp(ds/2):9.3f} {err:18.2e}')
