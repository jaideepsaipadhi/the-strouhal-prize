"""339: k=2 vs (k=1)^2 sign/phase from a converged orbit (IND, float).
For radii r in [RMIN, R] of the outer element, on the wake arc x>0, eta = r sin th/sqrt(nu r):
  c_{k,m} = int omega_k(eta) psi_m(eta/sqrt2) d eta          (vorticity Hermite coeffs, 328 basis)
  F2_m    = int N2(eta) psi_m(eta/sqrt2) d eta,  N2 = -(u_1 . grad omega_1)  (k=2 component of k=1 x k=1 advection)
Prints rho = c_{2,1}/c_{1,0}^2 and g = F2_1/c_{1,0}^2 (time-shift invariant; phase/sign is the observable),
and the divergence-form prediction ratio F2_1/F1_0 vs exact Galerkin -2 is in 339_K2_SIGN.md.
usage: GAL_R=<R> OMP_NUM_THREADS=1 python3 sign339.py ORBIT.npz [RMIN=250] [ETA=8]"""
import sys, os, math
HERE = os.path.dirname(os.path.abspath(__file__)); A232 = os.path.join(os.path.dirname(HERE), 'a232')
ORB = sys.argv[1]; RMIN = float(sys.argv[2]) if len(sys.argv) > 2 else 250.0; ETA = float(sys.argv[3]) if len(sys.argv) > 3 else 8.0
pre = open(os.path.join(A232, 'trace232.py')).read().split("col = [at(xv)")[0]
sys.argv = ['trace232.py', ORB, '1.0']; g = {'__file__': os.path.join(A232, 'trace232.py'), '__name__': 't339'}
exec(compile(pre, 'trace232_prefix', 'exec'), g)
import numpy as np
from numpy.polynomial.hermite import hermval
K, nu, at, am, bh = g['K'], g['nu'], g['at'], g['am'], g['bh']
mv = np.arange(-g['M'], g['M']+1)
def hf(m, x):
    c = np.zeros(m+1); c[m] = 1
    return hermval(x, c)*np.exp(-x*x/2)/math.sqrt(2**m*math.factorial(m)*math.sqrt(math.pi))
a0, b0 = float(am.mid()-bh.mid()), float(am.mid()+bh.mid())
print(f"element [{a0:.1f},{b0:.1f}]  K={K}  Omega={g['Om']:.6f}  nu={nu}")
if K < 2: sys.exit("K<2: no second harmonic")
RMIN = min(RMIN, b0)
for r in sorted(set([max(RMIN, a0), 0.5*(max(RMIN, a0)+b0), b0])):
    xv = (r - float(am.mid()))/float(bh.mid())
    rr, psi, psir, om, omr, er = at(xv)
    w = math.sqrt(nu*rr); tm = math.asin(min(1.0, ETA*w/rr)); th = np.linspace(-tm, tm, 4001); eta = rr*np.sin(th)/w
    E = np.exp(1j*np.outer(th, mv)); im = 1j*mv
    def fld(k):   # omega, u_r, u_th, omega_r, (1/r) d_th omega on arc
        j = k + K
        return (E@om[j], E@(im*psi[j])/rr, -(E@psir[j]), E@omr[j], E@(im*om[j])/rr)
    w1, ur, ut, wr, wt = fld(1); w2 = fld(2)[0]
    N2 = -(ur*wr + ut*wt)
    P = lambda f, m: np.trapezoid(f*hf(m, eta/math.sqrt(2)), eta)
    c10, c11, c20, c21, F21 = P(w1, 0), P(w1, 1), P(w2, 0), P(w2, 1), P(N2, 1)
    rho = c21/c10**2; gg = F21/c10**2
    print(f"r={rr:7.2f} |c10|={abs(c10):.3e} |c11|/|c10|={abs(c11)/abs(c10):.2e} |c20|/|c21|={abs(c20)/abs(c21):.2e}  "
          f"rho=c21/c10^2={rho:.3e} arg={np.angle(rho)/np.pi:+.3f}pi  F21/c10^2={gg:.3e} arg={np.angle(gg)/np.pi:+.3f}pi  sign(Re g)={int(np.sign(gg.real)):+d}")
