# asm_vbc: tiny consistency check (seconds). Not a proof; Galerkin = lower bounds only.
import numpy as np
from numpy.polynomial.hermite_e import hermeval
L=14; M=4001; eta=np.linspace(-L,L,M); d=eta[1]-eta[0]; i0=M//2
w=np.exp(eta**2/4); G=np.exp(-eta**2/4); Gp=-eta/2*G
def cum(g):
    c=np.concatenate([[0],np.cumsum((g[1:]+g[:-1])/2)*d]); return c
def Tinf(g): return G*g-Gp*cum(g)
def Tsym(g): c=cum(g); return G*g-Gp*(c-c[i0])
N=40; P=[]
for n in range(N):
    c=np.zeros(n+1); c[n]=1; ph=hermeval(eta/np.sqrt(2),c)*G; ph/=np.sqrt(np.sum(w*ph**2)*d); P.append(ph)
P=np.array(P); ip=lambda a,b: np.sum(w*a*b)*d
A=np.array([[ip(P[m],Tinf(P[n])) for n in range(N)] for m in range(N)])
B=np.array([[ip(P[m],Tsym(P[n])) for n in range(N)] for m in range(N)])
ev=list(range(0,N,2)); lam=np.array([max(n/2,.5) for n in range(N)])
S=np.diag(np.sqrt(lam)); Si=np.diag(1/np.sqrt(lam))
print('flux identity  max|∫T_sym g-2∫Gg| over basis:',max(abs(np.sum(Tsym(p))*d-2*np.sum(G*p)*d) for p in P))
print('parity leak of T_sym on even modes:',np.abs(B[np.ix_(range(1,N,2),ev)]).max())
print('||T_inf||',np.linalg.norm(A,2),' ||T_sym|even||',np.linalg.norm(B[np.ix_(ev,ev)],2))
print('C_T inf',np.linalg.norm(S@A@Si,2),' C_T sym|even',np.linalg.norm((S@B@Si)[np.ix_(ev,ev)],2))
