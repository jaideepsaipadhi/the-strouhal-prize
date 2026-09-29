import numpy as np, sys
from lin import *
Om=0.44; nu=2/65.
S24=spec_core.Spec(24,25,3); xs=np.load('/tmp/sm/orbit65v5_seed_N24_K3.npy')
basemode=sys.argv[1]
for k in (2,4):
  for N in (24,32,40,48,56):
    S = mkS(N); n=S.Nx*S.Np
    Sb=spec_core.Spec(N,N+1,3); xb=spec_core.prolong(S24,xs,Sb); p,o,*_=Sb.unpack(xb)
    PW=(p.mean(0).ravel(), o.mean(0).ravel()) if basemode=='real' else None
    A = linop(S,k,Om,nu,PW=PW)
    X = np.repeat(S.xi,S.Np); T = S.theta.ravel()
    f = np.exp(-(np.exp(X)*np.cos(T)-2.0)**2-(np.exp(X)*np.sin(T)-0.5)**2)+0j   # smooth blob forcing in F, at (2,0.5)
    b=np.concatenate([0*f,f]); w=np.arange(S.Np); ot=(S.Nx-1)*S.Np+w; b[w]=b[n+w]=b[ot]=b[n+ot]=0
    u=np.linalg.solve(A,b); om=np.abs(u[n:]).reshape(S.Nx,S.Np)
    m=S.r<1.05; m2=(S.r>1.5)&(S.r<3)
    # radial chebyshev tail of omega
    c=np.abs(spec_core.cheb_coeffs(u[n:].reshape(1,S.Nx,S.Np).real,1)[0]); tail=c[-4:].max()/c.max()
    print("%s k=%d N=%d  wall|om| %.4e  (1.5-3) %.4e  radtail %.1e  wall argmax th=%.3f"%(basemode,k,N,om[m].max(),om[m2].max(),tail,S.theta[0][np.argmax(om[0])]),flush=True)
