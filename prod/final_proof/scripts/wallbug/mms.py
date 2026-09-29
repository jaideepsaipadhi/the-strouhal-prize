import sympy as sp, numpy as np, sys
from lin import *
x,t = sp.symbols('x t', real=True)
Om=0.44; nu=2/65.; k=int(sys.argv[1]) if len(sys.argv)>1 else 3; ell=float(sys.argv[2]) if len(sys.argv)>2 else 0.3
g = sp.sin(t)+sp.Rational(3,10)*sp.sin(2*t)+sp.Rational(1,5)*sp.cos(3*t)+sp.Rational(1,4)*sp.sin(t)**2*sp.cos(t)
psi = x**2*sp.exp(-x/ell)*g
om = -sp.exp(-2*x)*(sp.diff(psi,x,2)+sp.diff(psi,t,2))
P0 = 2*sp.sinh(x)*sp.sin(t)
f = nu*sp.exp(-2*x)*(sp.diff(om,x,2)+sp.diff(om,t,2)) - sp.exp(-2*x)*(sp.diff(P0,t)*sp.diff(om,x)-sp.diff(P0,x)*sp.diff(om,t)) - sp.I*k*Om*om
fp, fo, ff = [sp.lambdify((x,t),e,'numpy') for e in (psi,om,f)]
for warp in (True, False):
  for N in (24,32,40,48,56):
    S = mkS(N, warp=warp); n=S.Nx*S.Np
    X = np.repeat(S.xi,S.Np); T = S.theta.ravel()
    pe = fp(X,T)+0*X; oe = fo(X,T)+0*X; fe = ff(X,T)+0j*X
    A = linop(S,k,Om,nu)
    b = np.concatenate([0*X+0j, fe])
    w=np.arange(S.Np); ot=(S.Nx-1)*S.Np+w
    b[w]=0; b[n+w]=0; b[ot]=pe[ot]; b[n+ot]=oe[ot]
    # consistency: residual of exact solution
    res = A@np.concatenate([pe,oe]) - b
    sol = np.linalg.solve(A,b)
    eo = np.abs(sol[n:]-oe).reshape(S.Nx,S.Np); ep=np.abs(sol[:n]-pe).reshape(S.Nx,S.Np)
    m = S.r<1.05
    print("warp=%d N=%2d k=%d  |res_G| %.1e |res_F| %.1e | err om wall-band %.2e  all %.2e (|om|max %.2f) err psi %.1e"%(warp,N,k,np.abs(res[:n]).max(),np.abs(res[n:]).max(),eo[m].max(),eo.max(),np.abs(oe).max(),ep.max()),flush=True)
