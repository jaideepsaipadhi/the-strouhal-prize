# 43: CZ-route e-entries a, b', c, h of 24 §2.2 as functions of k at Omega (default 0.42), from the Oseen masses
# M0^W, M0^{W^2} (same quadrature as cert/int_inv_oseen.py, extended to large k).  FLOAT, INDICATIVE.
#   a  = [3.51 M0^{W2} + (8.38 M0^W + 1.71 M0^{W2})/alpha]/Om      (31 §1.4 back-solve)
#   b' = M0^{W2}/(alpha Om),  c = 3873.3 M0^{W2}/Om,  h = C_Ra E_a M0^{W2}/Om = 345.63 M0^{W2}/Om
# Usage: python3 eblock_vel_cz.py [Omega]
import numpy as np, sys
from scipy.special import kve
nu = 2/65; al = 0.75
Om = float(sys.argv[1]) if len(sys.argv) > 1 else 0.42
W2 = lambda x, y: (1 + np.hypot(x, y))*(1 + np.hypot(x, y) - x)
def masses(k):
    kap = np.sqrt(1/(4*nu**2) + 1j*k*Om/nu); ell = np.sqrt(nu/(k*Om))
    L = 60/(kap.real - 1/(2*nu)) + 40*ell
    rho = np.concatenate([np.geomspace(1e-9, ell, 400), np.geomspace(ell, L, 3000)[1:]]); th = np.linspace(-np.pi, np.pi, 4001)
    P, T = np.meshgrid(rho, th, indexing='ij'); X = P*np.cos(T); Y = P*np.sin(T)
    g = np.abs(kve(0, kap*P))*np.exp(X/(2*nu) - kap.real*P)/(2*np.pi*nu)
    dA = np.gradient(rho)[:, None]*(th[1] - th[0])*P
    w2 = W2(X, Y)
    return np.sum(g*np.sqrt(w2)*dA)*k*Om, np.sum(g*w2*dA)*k*Om
def entries(k):
    MW, MW2 = masses(k)
    a = (3.51*MW2 + (8.38*MW + 1.71*MW2)/al)/Om
    return dict(MW=MW, MW2=MW2, a=a, b=MW2/(al*Om), c=3873.3*MW2/Om, h=345.63*MW2/Om)
if __name__ == "__main__":
    for k in [26, 50, 100, 200, 400, 1000, 2000, 5000, 20000, 100000]:
        e = entries(k)
        # CZ e-block at this k, optimal theta for this k alone
        c, a, h, b = e['c'], e['a'], e['h'], e['b']
        th = (-(a - h) + np.sqrt((a - h)**2 + 4*c*b))/(2*c)
        print(f"k={k:6d} M0^W={e['MW']:.4f} M0^W2={e['MW2']:.4f}  a={a:.1f} b'={b:.2f} c={c:.4g} h={h:.4g}  CZ-eblock(theta*={th:.4f})={a+th*c:.4g}", flush=True)
