"""INDEPENDENT confirmation of I14 by a completely different method: no grid, no domain truncation.
S_lambda is DIAGONAL in the basis phi_n = d_eta^n g = He_n(eta/sqrt2) e^{-eta^2/4}, eigenvalue lambda^{-n/2}.
The weighted norm is the Gram form G_{mn} = int phi_m phi_n (1+eta^2)^beta d eta, computed EXACTLY by Gauss-Hermite
quadrature (the integrand is a polynomial times e^{-t^2}).  Then ||S Q||^2 = max eig of G1^{-1} D1 G1 D1 (n >= 1).
Usage: python3 mehler_herm.py [beta] [Nmax]"""
import numpy as np, sys
from numpy.polynomial.hermite_e import hermeval
beta=float(sys.argv[1]) if len(sys.argv)>1 else 2.0
NM=int(sys.argv[2]) if len(sys.argv)>2 else 60
Q=2*NM+40
t,wq=np.polynomial.hermite.hermgauss(Q)              # weight e^{-t^2}
He=np.array([hermeval(t,[0]*n+[1]) for n in range(NM+1)])   # He_n(t)
fac=np.sqrt(2.0)*(1+2*t**2)**beta                    # dx = sqrt2 dt ; (1+eta^2)^beta with eta = sqrt2 t
G=np.einsum('mk,nk,k->mn',He,He,wq*fac)
print(f'beta={beta}  Nmax={NM}  Gram cond = {np.linalg.cond(G[1:,1:]):.3e}')
print(f'{"lambda":>10} {"||S Q|| (Hermite)":>18} {"lam^-1/2":>10} {"ratio":>8}')
for lam in (1.5,2,4,10,100,1e3):
    d=np.array([lam**(-n/2) for n in range(NM+1)])
    G1=G[1:,1:]; D1=np.diag(d[1:])
    Aa=np.linalg.solve(G1, D1@G1@D1)
    ev=np.linalg.eigvals(Aa); nrm=np.sqrt(max(ev.real))
    print(f'{lam:10.3g} {nrm:18.6f} {lam**-0.5:10.5f} {nrm*np.sqrt(lam):8.4f}')
