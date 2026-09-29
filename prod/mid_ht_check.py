# mid_ht_check.py: tiny check (<1 s) of h_tail bound vs exact FFT tail, and w(R,target).
import numpy as np, math
def params(R,rho=1.0):
    d=0.25/math.sqrt(R); a=1-d; A=1/math.sqrt(1-a*a); b=(1-math.sqrt(1-a*a))/a; q=b*max(rho,1.0)
    return a,A,b,q
def bound(R,w,rho=1.0):
    a,A,b,q=params(R,rho); return 6*A**3*q**(w//3+1)*(1+q)**2/(1-q)**3
def wR(R,tau,rho=1.0):
    a,A,b,q=params(R,rho); K=6*A**3*(1+q)**2/(1-q)**3
    m0=max(1,math.ceil(math.log(K/tau)/math.log(1/q))); return 3*(m0-1)
for R in (25,100):
    a,A,b,q=params(R); N=1<<16; ph=2*np.pi*np.arange(N)/N
    h=np.real(np.fft.fft(1/(1-a*np.cos(ph))**3))/N; tot=1/(1-a)**3
    k=np.minimum(np.arange(N),N-np.arange(N))
    for w in (30,60,100,150):
        ex=h[k>w].sum(); print(R,w,"exact_rel %.2e"%(ex/tot),"bound_rel %.2e"%(bound(R,w)/tot))
    print(R,"a=%.5f A=%.4f beta=%.5f"%(a,A,b), "w(rel1e-2)=",wR(R,1e-2*tot),"w(rel1e-10)=",wR(R,1e-10*tot),"w(abs1e-10)=",wR(R,1e-10))
# --- sharp exact tail (mid_ht_exact.py formula) ---
def exact_tail(R,w,rho=1.0):
    d=0.25/math.sqrt(R); a=1-d; A=1/math.sqrt(1-a*a); b=(1-math.sqrt(1-a*a))/a; q=b*rho; m=w+1
    C=2*(1+4*b*b+b**4)/(1-b*b)**2
    S0=q**m/(1-q); S1=q**m*(m/(1-q)+q/(1-q)**2); S2=q**m*(m*m/(1-q)+(2*m+1)*q/(1-q)**2+2*q*q/(1-q)**3)
    return A**3*(S2+3*A*S1+C*S0)
def w_sharp(R,tau,rho=1.0):
    w=0
    while exact_tail(R,w,rho)>tau: w+=1
    return w
for R in (25,100,400):
    tot=0.25**-3*R**1.5
    print("sharp",R,["%.2e"%(exact_tail(R,w)/tot) for w in (30,60,100,150)],
          "w_sharp rel1e-2:",w_sharp(R,1e-2*tot),"rel1e-10:",w_sharp(R,1e-10*tot),"abs1e-10:",w_sharp(R,1e-10),
          "| crude:",wR(R,1e-2*tot),wR(R,1e-10*tot),wR(R,1e-10), "check w=-1 ratio %.6f"%(exact_tail(R,-1)/tot))
