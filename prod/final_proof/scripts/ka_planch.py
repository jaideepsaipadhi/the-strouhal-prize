# 142 §2: arb Plancherel quantities for k != 0:  P_k^2 = ||E_k||^2_{L2(R^2)},  X_k = (2pi)^-2 int 1/(d+ conj(d-)),
# and the HALF-PLANE bound  Q_k^2 = P^2/2 + P_e P_o >= sup_theta ||E_k||^2_{L2(H_theta)},  P_e^2,P_o^2 = (P^2 +- Re X)/2.
# Since x - C lies in the half-plane H = {z . x/|x| >= 0} for every |x| >= 100, ||E_k(x-.)||_{L2(C)} <= Q_k for all x.
# Usage: python3 ka_planch.py [Om] [Kmax or k1,k2,...]  -> ka_planch.json
import sys, json, os, time
from flint import arb, acb, ctx
ctx.prec = 64
HERE = os.path.dirname(os.path.abspath(__file__))
OM = float(sys.argv[1]) if len(sys.argv) > 1 else 0.436271
_ks = sys.argv[2] if len(sys.argv) > 2 else '1100'
KLIST = [int(v) for v in _ks.split(',')] if ',' in _ks else list(range(1, int(_ks) + 1))
nu = arb(2)/65
def integ(k, which, X=arb(10)**5):
    mu = arb(k)*arb(OM)
    def f(x, analytic):
        c1 = x*x + acb(0, 1)*(mu + x)/nu
        c2 = x*x - acb(0, 1)*(mu - x)/nu
        s1 = c1.sqrt(analytic=analytic); s2 = c2.sqrt(analytic=analytic)
        if which == 'P':
            return acb.pi()/(nu**2*s1*s1.conjugate()*(s1 + s1.conjugate()))
        return acb.pi()/(nu**2*s1*s2*(s1 + s2))
    lm = float(k*OM)
    pts = [-X, arb(-4*lm), arb(-2*lm), arb(-lm), arb(-lm/2), arb(0), arb(lm/2), arb(lm), arb(2*lm), arb(4*lm), X]
    s = acb(0)
    for p, q in zip(pts[:-1], pts[1:]):
        s += acb.integral(f, p, q, rel_tol=1e-10)
    tail = arb.pi()/(2*nu**2*X**2)            # |integrand| <= pi/(2 nu^2 |x|^3) for |x| > X (both kernels)
    return s.real/(4*arb.pi()**2), tail/(4*arb.pi()**2)
if __name__ == "__main__":
    t0 = time.time(); out = {}
    for k in KLIST:
        P2, tP = integ(k, 'P'); X, tX = integ(k, 'X')
        P2u = P2 + tP; Xb = X + arb(0, tX.upper())
        Pe2 = (P2u + Xb)/2; Po2 = (P2u - Xb)/2
        Q2 = P2u/2 + (Pe2*Po2).sqrt() if Po2 > 0 else P2u/2 + (Pe2*arb(Po2.upper())).sqrt()
        out[k] = dict(P=float(P2u.sqrt().upper()), Q=float(Q2.sqrt().upper()), X_over_P2=float((Xb/P2u).mid()))
        if k in (1, 2, 4, 16, 64, 128, 256, 289, 400, 700, 1100):
            print(f"k={k:5d}  P_k<={out[k]['P']:.5f}  Q_k<={out[k]['Q']:.5f}  Q/P={out[k]['Q']/out[k]['P']:.4f}  ReX/P^2={out[k]['X_over_P2']:.4f}  ({time.time()-t0:.0f}s)", flush=True)
    json.dump(dict(Om=OM, table={str(k): v for k, v in out.items()}), open(os.path.join(HERE, 'ka_planch.json'), 'w'), indent=0)
    print("done", time.time() - t0)
