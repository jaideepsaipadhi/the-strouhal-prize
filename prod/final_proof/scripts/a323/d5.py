import numpy as np
from common323 import *
k=1
so = old_solve(k, 256); n=256
t,_=cgl(n); Yn=np.zeros(n+1,complex); Yn[np.arange(n,0,-1)]=so['Y']
# chebyshev coefficients from CGL values
from numpy.polynomial import chebyshev as C
c = C.chebfit(t, Yn, n)
print("cheb coeff |c_j| (blocks of 16 max):", [f"{np.abs(c[j:j+16]).max():.1e}" for j in range(0,n,16)])
sp = np.r_[np.linspace(0,2,9), np.linspace(5,50,10), np.linspace(100,1000,10)]
Y = so['Yfun'](sp); base = 0.2228*np.exp(-g1*sp)*Wf(R0+sp)
for a,b,c_ in zip(sp, Y, Y/base): print(f"s={a:8.2f}  Y={b.real:+.6f}{b.imag:+.6f}i   Y/base={c_.real:.6f}{c_.imag:+.6f}i")
