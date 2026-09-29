# mid_tbs_check: tiny check (<2 s) of the Chebyshev L2-pairing identity and tail bound used in MID_TBS_SCALAR.md
import sympy as sp, numpy as np
x=sp.symbols('x')
for n in range(0,9):
  for j in range(0,9):
    I=sp.integrate(sp.chebyshevt(n,x)*sp.chebyshevt(j,x),(x,-1,1))
    F=0 if (n+j)%2 else sp.Rational(1,1-(n+j)**2)+sp.Rational(1,1-(n-j)**2)
    assert sp.simplify(I-F)==0,(n,j)
print("I_nj formula OK n,j<=8")
# bound: |int T_n f| <= 8||a||_1/(n^2-4) + 2*sum_{j>n/2}|a_j|  (n>=3)
from numpy.polynomial import chebyshev as C
f=lambda s: np.exp(2*s)*np.cos(3*s)/(1.5-s)      # analytic test weight
a=C.chebinterpolate(f,120); worst=0
def I(n,j): return 0 if (n+j)%2 else 1/(1-(n+j)**2)+1/(1-(n-j)**2)
for n in range(3,100):
  exact=sum(a[j]*I(n,j) for j in range(len(a)))
  bnd=8*np.abs(a).sum()/(n*n-4)+2*np.abs(a[[j for j in range(len(a)) if j>n/2]]).sum()
  worst=max(worst,abs(exact)/bnd)
print("max |l(T_n)|/bound over 3<=n<100:",worst)
