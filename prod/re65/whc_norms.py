# whc: float [E] Hermite-L2(w) norms of the j-coupling operators P=phi1*K_kt, Q=jt*phi0*S_kt  (seconds)
import numpy as np
from numpy.polynomial.hermite_e import hermeval
N=24; eta=np.linspace(-22,22,4401); h=eta[1]-eta[0]; w=np.exp(eta**2/4)
def phi(n):  # phi_n = d^n e^{-eta^2/4} = (-1/2)^n He_n(eta/sqrt2)*2^{n/2}... build by recurrence numerically
    c=np.zeros(n+1);c[n]=1; t=eta/np.sqrt(2)
    return (-1)**n*2**(-n/2)*hermeval(t,c)*np.exp(-t**2/2)
B=[phi(n) for n in range(N)]; B=[b/np.sqrt(np.sum(b*b*w)*h) for b in B]; B=np.array(B)
d=np.abs(eta[:,None]-eta[None,:]); sg=np.sign(eta[:,None]-eta[None,:])
p0=phi(0);p1=phi(1)
def mat(op):
    return np.array([[np.sum(B[m]*op(B[n])*w)*h for n in range(N)] for m in range(N)])
nu,Om=0.04,0.38249
def mu(kt,jt):
    K=np.exp(-kt*d)*h; S=sg*np.exp(-kt*d)*h
    P=mat(lambda g:p1*(K@g)); Q=mat(lambda g:jt*p0*(S@g))
    return np.linalg.norm(P,2),np.linalg.norm(Q,2),np.linalg.norm(P+Q,2)
for R in (400,):
    jt=Om*np.sqrt(nu*R)
    for k in range(0,7):
        kt=k*Om*np.sqrt(nu*R); print(R,k,round(kt,3),[round(v,3) for v in mu(kt,jt)])
