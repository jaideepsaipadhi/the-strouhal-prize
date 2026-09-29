# wxi: tiny [E] float check of the similarity-variable wake model (Hermite Galerkin), seconds.
import numpy as np
from scipy.linalg import expm
from math import factorial,sqrt,pi
nu=0.04;Om=0.38249;F=1.4;a=F/sqrt(4*pi*nu);beta=a/(2*sqrt(nu))
eta=np.linspace(-22,22,2201);h=eta[1]-eta[0];w=np.exp(eta**2/4)
N=24
from numpy.polynomial.hermite_e import hermeval
t=eta/sqrt(2)
E=[];Pw=[]
for n in range(N):
    c=np.zeros(n+1);c[n]=1;He=hermeval(t,c)
    nrm=sqrt(2**(1-n)*sqrt(pi)*factorial(n))
    E.append(2**(-n/2)*He*np.exp(-t**2/2)/nrm); Pw.append(2**(-n/2)*He/nrm)
E=np.array(E);Pw=np.array(Pw)
phi0=np.exp(-eta**2/4); phi2=(eta**2/4-0.5)*phi0
D=np.diag([-n/2 for n in range(N)])
P0=(Pw*phi0)@E.T*h
dist=np.abs(eta[:,None]-eta[None,:])
def Bm(kt):
    KE=(np.exp(-kt*dist)@E.T)*h      # grid x N
    return (Pw*phi2)@KE*h
def run(k,Rx,drift=True,bv=True,X1=None):
    c=nu*(k*Om)**2; X1=X1 or Rx+8/c
    taus=np.linspace(np.log(Rx),np.log(X1),161); dt=taus[1]-taus[0]
    steps=[]
    for tm in (taus[:-1]+dt/2):
        x=np.exp(tm);M=D-c*x*np.eye(N)
        if drift: M=M-1j*k*Om*a*sqrt(x)*P0
        if bv: M=M-1j*beta*Bm(k*Om*sqrt(nu*x))
        steps.append(expm(M*dt))
    n=len(taus);best=0;maxS=0
    for j in range(1,n):
        S=np.eye(N,dtype=complex);acc=0
        for i in range(j-1,-1,-1):
            S=S@steps[i]; s=np.linalg.norm(S,2); acc+=s*dt; maxS=max(maxS,s)
        best=max(best,acc)
    return best,maxS
for Rx in (400,):
  for k in (1,):
    r0=run(k,Rx,False,False);r1=run(k,Rx,True,False);r2=run(k,Rx,False,True);r3=run(k,Rx,True,True)
    print(Rx,k,"int||S|| oseen %.3f drift %.3f bv %.3f both %.3f | maxS %.2f %.2f %.2f %.2f"%(r0[0],r1[0],r2[0],r3[0],r0[1],r1[1],r2[1],r3[1]))
