"""242: ring traces of the k != 0 harmonics in the similarity norm, and the TRUE-street exterior sups of 242 §3-§6.
Reuses trace232's arb element evaluation (values at r = R).  Per k = 1..K:
  A_k   = R sqrt(nu) ( int |omega_k(R cos th, R sin th)|^2 e^{eta^2/4} d eta )^{1/2},  eta = R sin th / sqrt(nu R), |eta| <= ETA (arc, x>0)
  W_k   = max_{r=R} |omega_k|  (grid, IND)
  gamma_k = kappa_k - mu_k^max   (mu from erate.gen at x = R; mu decreasing in x -- IND sample, see 242 §2)
  sup|U_k|    <= C_BS R^{-1/2} A_k                                   (Lemma S, frozen-x, IND)
  sup|omega_k| <= W_k + (1-eps0)^{-1} C_BS R^{-1/2} A_k * dOm / gamma_k   (Lemma M', dOm = eps0/(2 nu R))
  sup|grad U_k|_F <= 2 C_BS |lam_k| R^{-1/2} A_k + sup|omega_k|      (Lemma S')
Totals (x2 for +-k): L0 = sum sup|U_k|, L1 = sum k sup|U_k|, L0p = sum sup|grad U_k|, L1p = sum k sup|grad U_k|.
usage: BETA=0.125 GAL_R=<R> OMP_NUM_THREADS=1 python3 trace242.py ORBIT.npz D [ETA=11]  -> trace242_<orbit>.json   (float; IND)"""
import sys, os, json, math
HERE = os.path.dirname(os.path.abspath(__file__)); A232 = os.path.join(os.path.dirname(HERE), 'a232')
ORB = sys.argv[1]; Dd = float(sys.argv[2]); ETA = float(sys.argv[3]) if len(sys.argv) > 3 else 11.0
src = open(os.path.join(A232, 'trace232.py')).read()
pre = src.split("col = [at(xv)")[0]                      # everything up to the ring evaluation at xi = 1
sys.argv = ['trace232.py', ORB, '1.0']; g = {'__file__': os.path.join(A232, 'trace232.py'), '__name__': 't232'}
exec(compile(pre, 'trace232_prefix', 'exec'), g)
import numpy as np
R, K, om, mmv, Om, nu = float(g['R']), g['K'], g['om'], g['mm'][0], g['Om'], g['nu']
sys.argv = ['erate.py', str(Om), str(Dd), '401']; e = {'__name__': 'e242'}
exec(open(os.path.join(HERE, 'erate.py')).read().split("if __name__")[0], e)
eps0R = Dd/(2*math.sqrt(math.pi*nu*R)); BETA = float(os.environ.get("BETA", "0.25")); CBS = (math.pi/BETA)**0.25/math.sqrt(2)   # (int e^{-BETA eta^2})^{1/2}/sqrt2
w = math.sqrt(nu*R); tmax = math.asin(min(1.0, ETA*w/R)); th = np.linspace(-tmax, tmax, 4001); eta = R*np.sin(th)/w
thf = np.linspace(0, 2*np.pi, 8192, endpoint=False)
out = []; tot = dict(L0=0, L1=0, L0p=0, L1p=0)
for k in range(1, K+1):
    c_ = om[k+K]; f = np.exp(1j*np.outer(th, mmv)) @ c_
    A = R*math.sqrt(nu)*math.sqrt(np.trapezoid(np.abs(f)**2*np.exp(float(os.environ.get("BETA","0.25"))*eta**2), eta))
    W = float(np.abs(np.exp(1j*np.outer(thf, mmv)) @ c_).max())
    par = 0 if k % 2 else 1
    Ak, lam = e['gen'](k, 200.0 if R >= 200 else R, 1, 1); mu = e['mu'](Ak, par)
    kap = -lam.real; gam = kap - max(mu, 0.0)
    Us = CBS*A/math.sqrt(R); dOm = eps0R/(2*nu*R)
    ws = W + Us*dOm/((1-eps0R)*gam) if gam > 0 else float('inf')
    Gs = 2*CBS*abs(lam)*A/math.sqrt(R) + ws
    out.append(dict(k=k, A=A, W=W, kappa=kap, mu=mu, gamma=gam, Usup=Us, wsup=ws, Gsup=Gs))
    tot['L0'] += 2*Us; tot['L1'] += 2*k*Us; tot['L0p'] += 2*Gs; tot['L1p'] += 2*k*Gs
    print(f"k={k:2d} A={A:.3e} W={W:.3e} kap={kap:.3e} mu={mu:.3e} gam={gam:.3e} sup|U|<={Us:.3e} sup|w|<={ws:.3e} sup|gradU|<={Gs:.3e}", flush=True)
print("totals (both signs):", {k: round(v, 5) for k, v in tot.items()})
json.dump(dict(orbit=os.path.basename(ORB), R=R, Omega=Om, D=Dd, ETA=ETA, per_k=out, totals=tot),
          open(os.path.join(HERE, f"trace242_{os.path.splitext(os.path.basename(ORB))[0]}.json"), 'w'), indent=1)
