# mid_ht_exact.py: sympy+numpy (<5 s). Exact Fourier coeffs of 1/(1-a cos phi)^3, a=2b/(1+b^2), and exact rho-tail.
import sympy as sp, numpy as np
b,z,j,q,w=sp.symbols('beta z j q w',positive=True)
g=((1+b**2)*z/((1-b*z)*(z-b)))**3
res=sp.diff(g*z**(j-1)*(z-b)**3,z,2).subs(z,b)/2      # j>=0: only pole z=b inside |z|=1
P=sp.factor(sp.simplify(res/b**j)); print("h_j = beta^j *",P)
bv=0.72395; av=2*bv/(1+bv**2); N=4096; ph=2*np.pi*np.arange(N)/N
h=np.real(np.fft.fft(1/(1-av*np.cos(ph))**3))/N
f=sp.lambdify(j,P.subs(b,bv))
print([ (h[k], bv**k*f(k)) for k in (0,1,5,20)])
