# 153: proof-norm (12/83 weighted sup) exterior rows at R1 in {200,300,500}, k in {1,2,4,8,16}; ref B (ek1_ops) on the
# REAL pol_k16 mean flow; coupling S_k B_{w_{+-1}}, S_k B_{w_{+-2}}.  float, IND.
# usage: python3 e3_run.py R1 k [spread=0|1] [Lfac=1] [tstride=2]   -> one json line
#   spread=0: 132 continuation (j>=1: profile frozen at x=88, Oseen-e1 decay e^{-(q_j-a)(x-88)})   [conservative amplitude]
#   spread=1: Oseen-wake asymptotics  w_j(x,y) = sqrt(s0/s) w_j(88, y sqrt(s0/s)) e^{-(q_j-a)(x-88)}, s = x-x0 (x0 = fitted
#             virtual origin of the mean wake): transverse heat spreading with conserved flux (the e1-Oseen far field).
import sys, time, json, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import ek1_field as ef, ek1_ops as eo, wknp_ops as wo
nu, Om = eo.nu, eo.Om
R1 = float(sys.argv[1]); k = int(sys.argv[2]); spread = int(sys.argv[3]) if len(sys.argv) > 3 else 0
Lfac = float(sys.argv[4]) if len(sys.argv) > 4 else 1.0; ts = int(sys.argv[5]) if len(sys.argv) > 5 else 2
if spread:
    _orig = ef.field; x0 = ef.FIT['x0']; Xs = 88.0; s0 = Xs - x0
    def field_sp(j, x, y, **kw):
        if j == 0: return _orig(j, x, y, **kw)
        x = np.asarray(x, float); y = np.asarray(y, float); sh = x.shape; xr = x.ravel(); yr = y.ravel()
        f = np.sqrt(s0/np.maximum(xr - x0, s0)); far = xr > Xs
        u1, u2 = _orig(j, xr, yr, **kw)
        if far.any():
            a1, a2 = _orig(j, xr[far], yr[far]*f[far], **kw); u1[far] = a1*f[far]; u2[far] = a2*f[far]
        return u1.reshape(sh), u2.reshape(sh)
    ef.field = field_sp
a = 1/(2*nu); q = np.sqrt(a*a+1j*k*Om/nu); ell = 1/(q.real-a)
t0 = time.time(); out = dict(R1=R1, k=k, spread=spread, Lfac=Lfac, ell=ell)
th = 1j*(np.sqrt(1+4j*nu*k*Om)-1)/(2*nu); ellw = 1/th.imag; lam = 2*np.pi/(k*Om)
L = Lfac*min(300., max(3*ellw, 25*lam, 20.)); hx = max(L/(320*Lfac), min(lam/14, 1.0))
Y = max(15., 4*np.sqrt(4*nu*(R1+L))); hy0 = min(0.25, max(0.1, 0.1*np.sqrt(8/k))); ny = 44
g = wo.Grid(R1, L, hx, Y, ny, hy0)
Ko = eo.KopS(g, k, 'B'); W, x, y = eo.Wdof(g)
Bs = {'B0': Ko.B}
for j in (1, 2):
    Bs['B%d' % j] = eo.build_Bj(g, j); Bs['B%dc' % j] = eo.build_Bj(g, j, conj=True)
ix = np.r_[np.tile(np.arange(g.nx-1)[:, None], (1, g.ny)).ravel(), np.tile(np.arange(g.nx)[:, None], (1, g.ny-1)).ravel()]
iy = np.r_[np.tile(np.arange(g.ny)[None, :], (g.nx-1, 1)).ravel(), np.tile(np.arange(g.ny-1)[None, :], (g.nx, 1)).ravel()]
stride = max(1, int(np.ceil(g.nx/24)))
tm = ((ix % stride == 0) | (ix < 3)) & (iy % ts == 0) & (np.abs(y) < 8)
tgt = np.nonzero(tm)[0]
r = eo.sup_rows(Ko, Bs, tgt, W)
o = {}
for nm, (wr, pr) in r.items():
    i = int(np.argmax(wr)); o[nm] = dict(W=float(wr[i]), at=[round(float(x[tgt[i]]), 2), round(float(y[tgt[i]]), 3)], plain=float(pr.max()))
tot = r['B0'][0] + r['B1'][0] + r['B1c'][0] + r['B2'][0] + r['B2c'][0]; i = int(np.argmax(tot))
o['total'] = dict(W=float(tot[i]), at=[round(float(x[tgt[i]]), 2), round(float(y[tgt[i]]), 3)])
xt = x[tgt]; xb = np.unique(np.round(xt, 1))
if len(xb) > 12: xb = xb[np.linspace(0, len(xb)-1, 12).astype(int)]
cp = r['B1'][0] + r['B1c'][0]
o['prof'] = [[float(v), float(r['B0'][0][np.abs(xt-v) < 0.051].max()), float(cp[np.abs(xt-v) < 0.051].max())] for v in xb]
# local coefficient sups at the window inflow (for the scaling law)
yy = np.linspace(-8, 8, 161); w1 = ef.field(1, np.full_like(yy, R1), yy)
o['w1_R1'] = float(np.sqrt(np.abs(w1[0])**2+np.abs(w1[1])**2).max())
out.update(L=L, hx=g.hx, Y=Y, n=int(Ko.n), nt=int(len(tgt)), rows=o, sec=round(time.time()-t0, 1))
print(json.dumps(out)); sys.stdout.flush()
