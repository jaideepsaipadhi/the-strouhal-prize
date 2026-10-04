"""k0b_run.py -- 130: ||K|| (whole-plane Oseen-e1 reference, real pol_k16 mean wake) on the exterior r>R1,
window x in [-1.5 R1, Xin].  FLOAT, IND.
python k0b_run.py R1 Xin hx hy [P=3] [modes=div] [F_far=1.466] [Yin=auto] [wake=real|osn]
  wake=osn uses the Oseen asymptotic everywhere (for comparison with 124's base).
Also reports the border couplings ||K E_drag||, ||K E_lift|| (unit-force Oseenlet asymptotics, same window)."""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k0b_ops as O, k0b_mean as MF
a = sys.argv
R1, Xin, hx, hy = map(float, a[1:5])
P = int(a[5]) if len(a) > 5 else 3
modes = (a[6] if len(a) > 6 else 'div').split(',')
Ff = float(a[7]) if len(a) > 7 else 1.466
Yin = float(a[8]) if len(a) > 8 and a[8] != 'auto' else max(1.2*R1, 5*np.sqrt(4*O.nu*Xin))
wake = a[9] if len(a) > 9 else 'real'
t0 = time.time()
b = O.Box(R1, Xin, Yin, hx, hy, P=P)
if wake == 'real':
    w1, w2 = np.zeros(b.X.shape), np.zeros(b.X.shape)
    w1[b.win], w2[b.win] = MF.w_eval(b.X[b.win], b.Y[b.win], Ff)
elif wake == 'osn':
    w1, w2 = MF.osn_w(b.X, b.Y, Ff)
else:   # 'gauss': critical part only, w = (-Gaussian deficit, 0)
    xp = np.where(b.X > 1e-9, b.X, 1.0)
    w1 = np.where(b.X > 1e-9, -Ff/np.sqrt(4*np.pi*O.nu*xp)*np.exp(-b.Y**2/(4*O.nu*xp)), 0.0); w2 = 0*w1
out = dict(R1=R1, Xin=Xin, hx=hx, hy=hy, P=P, Yin=Yin, F_far=Ff, wake=wake, nx=b.nx, ny=b.ny,
           max_w=float(np.max(np.hypot(w1, w2)[b.win])))
for m in modes:
    K = O.Kop(b, w1, w2, m); out['K_'+m] = K.norm()
    print(f"  mode {m}: ||K|| = {out['K_'+m]:.4f}  ({time.time()-t0:.0f}s)", flush=True)
# border couplings: unit Oseenlets (asymptotic), evaluated on the same window coefficient
K = O.Kop(b, w1, w2, 'free')
r2 = b.X**2 + b.Y**2
e1, e2 = MF.osn_w(b.X, b.Y, 1.0)                      # drag Oseenlet (F=1): wake + source
Ed = np.nan_to_num(np.array([e1, e2]))
r2 = np.where(r2 < 1, 1, r2); El = np.array([-b.Y/(2*np.pi*r2), b.X/(2*np.pi*r2)])  # lift Oseenlet: potential vortex (unit circulation); wake part O(x^-1) omitted
out['KE_drag'] = K.apply_field(Ed); out['KE_lift'] = K.apply_field(El)
out['time'] = time.time()-t0
print(json.dumps(out), flush=True)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'k0b_main.jsonl'), 'a') as f:
    f.write(json.dumps(out) + '\n')
