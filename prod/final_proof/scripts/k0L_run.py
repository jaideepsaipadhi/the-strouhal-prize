"""k0L_run.py -- 151: ||K_rr|| (k=0 exterior, whole-plane Oseen-e1 reference) at LARGE R1 with the matched
Oseen far wake (Gaussian deficit + source, osn) at unit force F=1.  FLOAT, IND.
K is LINEAR in F (w = F * w_1 for the Oseen asymptotic family), so one run gives ||K||(F) = F * ||K||(1) for
F in {1.364 (Cd, pod S2 DNS), 1.391 (Cd, pol_k16), 1.466 (momentum-deficit fit at x<=90, 130 §2)}.
Scale invariance used (exact for the osn family and the Oseen reference):
   K(nu, F, R1, window, h)  ==  K(nu/lam, F/lam, R1/lam, window/lam, h/lam)   (unitary dilation of L^2)
so only Re_F = F/nu and the ratios R1 : window : h matter.  --scalecheck verifies this numerically.
python k0L_run.py R1 Xin hx hy [wake=osn|gauss] [x0=0] [Yfac=1.2] [nu=2/65]
   x0 = virtual origin of the wake (Gaussian in x-x0), for matching sensitivity."""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k0b_ops as O
a = sys.argv
R1, Xin, hx, hy = map(float, a[1:5])
wake = a[5] if len(a) > 5 else 'osn'
x0 = float(a[6]) if len(a) > 6 else 0.0
Yfac = float(a[7]) if len(a) > 7 else 1.2
if len(a) > 8: O.nu = float(eval(a[8]))
nu = O.nu
def wfield(X, Y, F):
    xs = X - x0; r2 = X*X + Y*Y; A = F/np.sqrt(4*np.pi*nu)
    xp = np.where(xs > 1e-9, xs, 1.0)
    d = np.where(xs > 1e-9, A/np.sqrt(xp)*np.exp(-Y*Y/(4*nu*xp)), 0.0)
    if wake == 'gauss': return -d, 0*d
    return -d + F*X/(2*np.pi*r2), -(Y/(2*xp))*d + F*Y/(2*np.pi*r2)
t0 = time.time()
Yin = max(Yfac*R1, 5*np.sqrt(4*nu*Xin))
b = O.Box(R1, Xin, Yin, hx, hy, P=3)
w1, w2 = wfield(b.X, b.Y, 1.0)
sig = np.sqrt(2*nu*R1)
out = dict(R1=R1, Xin=Xin, hx=hx, hy=hy, Yin=Yin, wake=wake, x0=x0, nu=nu, nx=b.nx, ny=b.ny,
           hy_over_sigmaR1=hy/sig)
K = O.Kop(b, w1, w2, 'div'); k1 = K.norm()
out['K_perF'] = k1
for F in (1.364, 1.391, 1.466): out[f'K_F{F}'] = F*k1
import resource; out['maxRSS_GB'] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6
out['time'] = time.time()-t0
print(json.dumps(out), flush=True)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'k0L_main.jsonl'), 'a') as f:
    f.write(json.dumps(out) + '\n')
