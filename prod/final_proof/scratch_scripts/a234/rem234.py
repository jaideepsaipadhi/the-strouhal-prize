"""rem234.py -- 234 §2 (FLOAT, IND): physical f = sqrt(x)(1-U) on the orbit mean flow vs the explicit f_D = D sqrt(x) Phi.
Prints per ring (sector |theta|<=SEC): sup|d_eta^k f|, sup|d_eta^k (f - f_D)| (k=0..3), sup|d_tau^j ...| (j=1, k=0,1),
and ||q||_e on the ring.  usage: python3 rem234.py ORBIT.npz D [radii...]"""
import numpy as np, sys, os
from scipy.special import k0e
nu = float(os.environ.get('PPL_NU', 2/65)); a = 1/(2*nu)
# PROV62 patch: ORBIT_NPZ env overrides the positional orbit (then args are D [radii...]).  A gal orbit npz (packed 'x')
# is first sampled onto the log-polar grid by scripts/db_meanflow.py (R = GAL_R, DB_HX [0.015], DB_NTH [768]); a grid npz
# (xi, th, PS0, PS1, OM1) is used directly.  JSON output labelled PROVISIONAL (OUT_DIR env, default cwd).
import json, subprocess, glob
if os.environ.get('ORBIT_NPZ'): sys.argv.insert(1, os.environ['ORBIT_NPZ'])
ORB = sys.argv[1]; PROV = os.environ.get('PROVISIONAL', '1') != '0'; OUTDIR = os.environ.get('OUT_DIR', os.getcwd())
z = np.load(ORB, allow_pickle=True)
if 'x' in z.files:
    GR = os.environ.get('GAL_R'); assert GR, 'rem234: gal orbit npz needs GAL_R (outer radius) in env'
    hx, nth = os.environ.get('DB_HX', '0.015'), os.environ.get('DB_NTH', '768')
    DBM = os.environ.get('DB_MEANFLOW', os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'scripts', 'db_meanflow.py'))
    tag = os.path.splitext(os.path.basename(ORB))[0] + '_'
    subprocess.run([sys.executable, DBM, GR, hx, nth], check=True, env=dict(os.environ, ORBIT_NPZ=ORB, OUT_DIR=OUTDIR, DB_TAG=tag))
    GRID = sorted(glob.glob(os.path.join(OUTDIR, f'db_orbit_{tag}R*_N{nth}.npz')), key=os.path.getmtime)[-1]
    print('[rem234] grid', GRID, flush=True); z = np.load(GRID)
else: GRID = ORB
D = float(sys.argv[2]); A = D/np.sqrt(4*np.pi*nu)
print(f'[rem234] ORB={ORB} nu={nu} D={D} SEC={os.environ.get("SEC", "0.6")} PROVISIONAL={PROV}', flush=True)
RES = dict(status='PROVISIONAL' if PROV else 'final', orbit=os.path.abspath(ORB), grid=os.path.abspath(GRID), nu=nu, D=D, A=float(A),
           SEC=float(os.environ.get('SEC', '0.6')), GAL_R=os.environ.get('GAL_R'), rings=[], extra=[])
xi, th = z['xi'], z['th']; r = np.exp(xi)[:, None]; T = th[None, :]; N = len(th); k = np.fft.fftfreq(N, 1.0/N)
dth = lambda F: np.real(np.fft.ifft(1j*k*np.fft.fft(F, axis=1), axis=1)); dxi = lambda F: np.gradient(F, xi, axis=0, edge_order=2)
S, C = np.sin(T), np.cos(T); x, y = r*C, r*S
dx = lambda F: (C*dxi(F) - S*dth(F))/r; dy = lambda F: (S*dxi(F) + C*dth(F))/r
Dp = lambda F: (1 - S**2/2)*dxi(F) - (S*C/2)*dth(F)
P0 = z['PS0']; ur, ut = dth(P0)/r, -dxi(P0)/r; ux = ur*C - ut*S
xp = np.maximum(x, 1e-9)
uD = D/(2*np.pi*nu)*k0e(a*r)*np.exp(a*(x - r))
d = 1 - ux; e = d - uD
P1, O1 = z['PS1'], z['OM1']; u1r, u1t = dth(P1)/r, -dxi(P1)/r; u1x, u1y = u1r*C - u1t*S, u1r*S + u1t*C
gx = 2*np.real(np.conj(O1)*(-u1y)); gy = 2*np.real(np.conj(O1)*u1x); q = dx(gy) - dy(gx)
W2 = (1+r)*(1+r-x); Wh2 = (1+r)*(1+np.tanh(r-x)); V = (1+r)**0.25; ew = np.minimum(W2**2, Wh2**2.5*V**2)
sec = float(os.environ.get('SEC', '0.6')); m = np.abs(np.angle(np.exp(1j*T[0]))) <= sec
def rows(F):   # sups on a ring of sqrt(x) (nu x)^{k/2} d_y^k F ; tau-derivatives sqrt(x)(1/2 + D_p) F
    out = []; G = F
    for kk in range(4):
        out.append(np.sqrt(xp)*(nu*xp)**(kk/2)*np.abs(G)); G = dy(G)
    Ft = (0.5*F + Dp(F)); out.append(np.sqrt(xp)*np.abs(Ft)); out.append(np.sqrt(xp)*np.sqrt(nu*xp)*np.abs(dy(Ft)))
    return out
Rf, Re = rows(d), rows(e)
rad = [float(t) for t in sys.argv[3:]] or [40, 60, 80, 95]
print('D=%.4f A=%.4f ; columns: k=0..3 then tau, tau-eta' % (D, A))
for R in rad:
    i = np.argmin(np.abs(r[:, 0] - R))
    f = [v[i, m].max() for v in Rf]; g = [v[i, m].max() for v in Re]
    RES['rings'].append(dict(r=float(r[i, 0]), f=[float(t) for t in f], f_minus_fD=[float(t) for t in g], q_e=float((ew*np.abs(q))[i].max())))
    print('r=%5.1f  f : %s | f-f_D : %s | ||q||_e=%.2f' % (r[i, 0], ' '.join('%.3f' % t for t in f), ' '.join('%.3f' % t for t in g), (ew*np.abs(q))[i].max()))
# extra rows on the full f: E1 = sup|eta f'|, B0 = sup|int_0^eta f_tau d eta| (trapezoid along the ring), F2t = sup|d_eta^2 f_tau|
Ft = 0.5*d + Dp(d)
print('extra (full f): r | E1 | B0 | F2t | E1t')
for R in rad:
    i = np.argmin(np.abs(r[:, 0] - R)); xs = x[i, m]; ys = y[i, m]; eta = ys/np.sqrt(nu*xs)
    E1 = np.max(np.abs(eta*np.sqrt(xs)*np.sqrt(nu*xs)*dy(d)[i, m]))
    ft = np.sqrt(xs)*Ft[i, m]; o = np.argsort(eta); et, fo = eta[o], ft[o]; j0 = np.argmin(np.abs(et))
    cum = np.concatenate([[0], np.cumsum((fo[1:]+fo[:-1])/2*np.diff(et))]); B0 = np.max(np.abs(cum - cum[j0]))
    F2t = np.max(np.sqrt(xs)*nu*xs*np.abs(dy(dy(Ft))[i, m])); E1t = np.max(np.abs(eta*np.sqrt(xs)*np.sqrt(nu*xs)*dy(Ft)[i, m]))
    print('r=%5.1f  %.3f  %.3f  %.3f  %.3f' % (r[i, 0], E1, B0, F2t, E1t))
    RES['extra'].append(dict(r=float(r[i, 0]), E1=float(E1), B0=float(B0), F2t=float(F2t), E1t=float(E1t)))
_out = os.path.join(OUTDIR, 'rem234_' + ('PROVISIONAL_' if PROV else '') + os.path.splitext(os.path.basename(ORB))[0] + f'_D{D:g}.json')
json.dump(RES, open(_out, 'w'), indent=1); print('wrote', _out)
