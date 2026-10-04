import numpy as np, scipy.linalg as sl, sys
ra,rb=28.9,34.7; L=np.log(rb/ra); R2=100.
CUT=int(sys.argv[2]) if len(sys.argv)>2 else 5
def chi1(r):
    t=np.clip(np.log(r/ra)/L,0,1); S=3*t**2-2*t**3 if CUT==3 else 6*t**5-15*t**4+10*t**3
    return 1-S
def run(m,n):
    # nodes on [20,rb], P1 for psi; inner harmonic handled via value at 20 (Robin)
    x=np.linspace(20,rb,n+1); N=n+1
    E=np.zeros((N,N)); 
    # Gauss quad per element
    g,w=np.polynomial.legendre.leggauss(6)
    # numerator basis: phi = chi1*psi on [20,rb], inner h on [1,20]; and harmonic span
    Mphi=np.zeros((N,N)); 
    hs=[] if m==0 else [lambda r:r**m, lambda r:r**-m]
    if m==0: hs=[lambda r:np.ones_like(r)]
    B=np.zeros((len(hs),N))
    for e in range(n):
        a,b=x[e],x[e+1]; r=(a+b)/2+(b-a)/2*g; wr=w*(b-a)/2*r
        p=[(b-r)/(b-a),(r-a)/(b-a)]; dp=[-1/(b-a),1/(b-a)]
        c=chi1(r)
        for i in range(2):
            for j in range(2):
                E[e+i,e+j]+=np.sum(wr*(dp[i]*dp[j]+m*m*p[i]*p[j]/r**2))
                Mphi[e+i,e+j]+=np.sum(wr*c*c*p[i]*p[j])
            for k,h in enumerate(hs): B[k,e+i]+=np.sum(wr*c*p[i]*h(r))
    if m==0:
        # psi(20)=0 (psi0 = 0 on [1,20]); beyond rb const: no energy
        keep=np.arange(1,N)
    else:
        th=m*np.log(20)
        E[0,0]+=m/np.tanh(th); E[-1,-1]+=m
        # inner phi = psi(20)*(r^m-r^-m)/(20^m-20^-m) on [1,20]
        from scipy.integrate import quad
        den=20.**m-20.**-m
        Mphi[0,0]+=quad(lambda r:((r**m-r**-m)/den)**2*r,1,20)[0]
        for k,h in enumerate(hs): B[k,0]+=quad(lambda r:(r**m-r**-m)/den*h(r)*r,1,20)[0]
        keep=np.arange(N)
    G=np.array([[__import__('scipy').integrate.quad(lambda r:hi(r)*hj(r)*r,1,R2)[0] for hj in hs] for hi in hs])
    Nf=Mphi-B.T@np.linalg.solve(G,B)
    Nf=Nf[np.ix_(keep,keep)]; Ef=E[np.ix_(keep,keep)]
    lam=sl.eigh(Nf,Ef,eigvals_only=True)[-1]
    lam0=sl.eigh(Mphi[np.ix_(keep,keep)],Ef,eigvals_only=True)[-1]
    return np.sqrt(lam),np.sqrt(lam0)
n=int(sys.argv[1])
for m in [0,1,2,3,4,5,8,12,20,40]:
    print(m,run(m,n))
