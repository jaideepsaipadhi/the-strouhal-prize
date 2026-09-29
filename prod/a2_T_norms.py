import numpy as np
from numpy.polynomial.hermite_e import hermeval
L=14; M=4000; eta=np.linspace(-L,L,M); d=eta[1]-eta[0]
w=np.exp(eta**2/4); G=np.exp(-eta**2/4); Gp=-eta/2*G
def T(g): return G*g - Gp*np.cumsum(g)*d
# orthonormal eigenbasis phi_n = d^n G  in L2(w)
N=40
from math import factorial,sqrt,pi
phis=[]
for n in range(N):
    c=np.zeros(n+1); c[n]=1
    ph=(-1/np.sqrt(2))**n*hermeval(eta/np.sqrt(2),c)*G
    ph/=np.sqrt(np.sum(w*ph**2)*d); phis.append(ph)
P=np.array(phis)
Tm=np.array([[np.sum(w*P[m]*T(P[n]))*d for n in range(N)] for m in range(N)])
print('||T|| (Galerkin N=40) =',np.linalg.norm(Tm,2))
lam=np.array([max(n/2,0.5) for n in range(N)]); S=np.diag(np.sqrt(lam)); Si=np.diag(1/np.sqrt(lam))
print('C_T =',np.linalg.norm(S@Tm@Si,2))
for NN in (20,30):
    print(NN, np.linalg.norm(Tm[:NN,:NN],2), np.linalg.norm((S@Tm@Si)[:NN,:NN],2))
