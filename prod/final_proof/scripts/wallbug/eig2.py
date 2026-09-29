from eig import *
def synbase(S, dl=0.15, U=1.0):
    X=np.repeat(S.xi,S.Np); T=S.theta.ravel()
    P0=U*2*np.sinh(X)*np.sin(T)*(1-np.exp(-X/dl)*(1+X/dl))
    Dxt,Dt=ops(S); W0=-np.exp(-2*X)*((Dxt@Dxt+Dt@Dt)@P0)
    return P0,W0
def run(N,warp,dl,U):
    S=mkS(N,warp=warp); A=linop(S,0,Om,nu,PW=synbase(S,dl,U))
    Aii,Aiw,C=reduce(S,A); M=Aii-Aiw@np.linalg.solve(C@Aiw,C@Aii)
    lam,V=np.linalg.eig(M); lam=lam[np.abs(lam)>1e-10]
    o=np.argsort(-lam.real)[:4]
    return S,lam,V,o
for dl,U in ((0.15,1.0),(0.15,0.0)):
  for warp in (1,0):
    for N in (24,32,40,48):
        S,lam,V,o=run(N,warp,dl,U)
        print("dl=%.2f U=%.1f warp=%d N=%d  top Re: %s"%(dl,U,warp,N," ".join("%+.4f(%.2f)"%(lam[j].real,lam[j].imag/Om) for j in o)),flush=True)
