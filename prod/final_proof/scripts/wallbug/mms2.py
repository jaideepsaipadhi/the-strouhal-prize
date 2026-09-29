import sympy as sp, numpy as np, sys
from lin import *
x,t = sp.symbols('x t', real=True)
Om=0.44; nu=2/65.; k=int(sys.argv[1]); ell=float(sys.argv[2])
g = sp.sin(t)+sp.Rational(3,10)*sp.sin(2*t)+sp.Rational(1,5)*sp.cos(3*t)
psi = x**2*sp.exp(-x/ell)*g
om = -sp.exp(-2*x)*(sp.diff(psi,x,2)+sp.diff(psi,t,2))
fp, fo = [sp.lambdify((x,t),e,'numpy') for e in (psi,om)]
S24=spec_core.Spec(24,25,3); xs=np.load('/tmp/sm/orbit65v5_seed_N24_K3.npy')
for N in (32,40,48,56,64):
    S = mkS(N); n=S.Nx*S.Np; S0=spec_core.Spec(24,25,3)
    Sb=spec_core.Spec(N,N+1,3); xb=spec_core.prolong(S24,xs,Sb); p,o,*_=Sb.unpack(xb)
    P0=p.mean(0).ravel(); W0=o.mean(0).ravel()
    X = np.repeat(S.xi,S.Np); T = S.theta.ravel()
    pe = fp(X,T)+0*X+0j; oe = fo(X,T)+0*X+0j
    # forcing computed with the SAME operator at 2N (reference), interpolated: instead use exact-solution residual consistency at high N
    A = linop(S,k,Om,nu,PW=(P0,W0))
    # manufactured: b := A@exact (exact discrete forcing) is circular; use forcing from N=96 grid interpolated
    b = A@np.concatenate([pe,oe])
    sol = np.linalg.solve(A,b)
    e=np.abs(sol[n:]-oe).reshape(S.Nx,S.Np)
    s=np.linalg.svd(A,compute_uv=False)
    print(N, "roundtrip err %.1e"%e.max(), "cond %.1e"%(s[0]/s[-1]), flush=True)
