"""k0p_run.py -- 150: contraction constant in the production-term reference.  FLOAT, IND.
python k0p_run.py R1 Xin hx hy N wake whats [Fref=1.466] [Ffar=1.466] [x0=0]
  wake = real (pol_k16 mean + Oseen asymptotic beyond r=98, as 130) | gauss (Gaussian deficit only)
  whats = comma list of comp,rem,ACT,full   (full = 130's K with Fref=0, for comparison)"""
import sys, os, json, time, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import k0p_ops as O, k0b_mean as MF
a = sys.argv
R1, Xin, hx, hy = map(float, a[1:5]); N = int(a[5]); wake = a[6]; whats = a[7].split(',')
Fref = float(a[8]) if len(a) > 8 else 1.466
Ff = float(a[9]) if len(a) > 9 else 1.466
x0 = float(a[10]) if len(a) > 10 else 0.0
Yin = max(1.2*R1, 5*np.sqrt(4*O.nu*Xin))
t0 = time.time()
b = O.Box4(R1, Xin, Yin, hx, hy, P=3)
if wake == 'real':
    w1, w2 = np.zeros(b.X.shape), np.zeros(b.X.shape)
    w1[b.win], w2[b.win] = MF.w_eval(b.X[b.win], b.Y[b.win], Ff)
else:
    xp = np.where(b.X > 1e-9, b.X, 1.0)
    w1 = np.where(b.X > 1e-9, -Ff/np.sqrt(4*np.pi*O.nu*xp)*np.exp(-b.Y**2/(4*O.nu*xp)), 0.0); w2 = 0*w1
out = dict(R1=R1, Xin=Xin, hx=hx, hy=hy, N=N, wake=wake, Fref=Fref, Ffar=Ff, x0=x0, nx=b.nx, ny=b.ny)
pr = O.PRef(b, Fref, N=N, x0=x0)
ev = np.linalg.eigvals(pr.TA)
out.update(nTA=pr.TA.shape[0], lam_min_herm=pr.lam_min_herm, normC=pr.normC, normTA=float(np.linalg.norm(pr.TA, 2)),
           min_abs_1pev=float(np.min(np.abs(1+ev))), max_re_ev=float(ev.real.max()), t_build=time.time()-t0)
print(json.dumps(out), flush=True)
for w in whats:
    if w == 'full':
        K = O.Kp(b, w1, w2, O.PRef(b, 0.0, N=1, x0=x0, build=False), 'rem')
    else:
        K = O.Kp(b, w1, w2, pr, w)
    out['K_'+w] = K.norm()[0]
    print(f"  {w}: {out['K_'+w]:.4f}  ({time.time()-t0:.0f}s)", flush=True)
out['time'] = time.time()-t0
print(json.dumps(out), flush=True)
with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'k0p_main.jsonl'), 'a') as f:
    f.write(json.dumps(out) + '\n')
