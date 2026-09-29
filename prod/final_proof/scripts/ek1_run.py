# 132 driver.  python ek1_run.py R1 k [res=1] [mode=auto|win|box] [l2=0] [Lfac=1]  -> one json line (float, IND)
#  win (k<=16): 113's window [R1,R1+L]x[-Y,Y], u=0 on the box, 113's L/hx/hy rules; targets: all dofs on a stride.
#  box (k>=32): kernel is local on 1/|q|; uniform boxes centred at wake points (xc,yc), targets = inner part.
import sys, time, json, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import ek1_ops as eo, wknp_ops as wo
nu, Om = eo.nu, eo.Om
R1 = float(sys.argv[1]); k = int(sys.argv[2]); res = float(sys.argv[3]) if len(sys.argv) > 3 else 1.0
mode = sys.argv[4] if len(sys.argv) > 4 else 'auto'; l2 = int(sys.argv[5]) if len(sys.argv) > 5 else 0
Lfac = float(sys.argv[6]) if len(sys.argv) > 6 else 1.0
if mode == 'auto': mode = 'win' if k <= 16 else 'box'
a = 1/(2*nu); q = np.sqrt(a*a+1j*k*Om/nu); kap = q.real-a; ell = 1/kap
t0 = time.time(); out = dict(R1=R1, k=k, res=res, mode=mode, Lfac=Lfac, ell=ell)

def run_grid(g, tmask, tag):
    Ko = eo.KopS(g, k, 'B'); W, x, y = eo.Wdof(g)
    Bs = {'B0': Ko.B}
    for j in (1, 2):
        if j <= 2: Bs['B%d' % j] = eo.build_Bj(g, j); Bs['B%dc' % j] = eo.build_Bj(g, j, conj=True)
    tgt = np.nonzero(tmask)[0]
    r = eo.sup_rows(Ko, Bs, tgt, W)
    o = {}
    for nm, (wr, pr) in r.items():
        i = int(np.argmax(wr)); o[nm] = dict(W=float(wr[i]), at=[round(float(x[tgt[i]]), 2), round(float(y[tgt[i]]), 3)],
                                             plain=float(pr.max()))
    wr = r['B0'][0]; xt = x[tgt]; xb = np.unique(np.round(xt, 1))
    if len(xb) > 12: xb = xb[np.linspace(0, len(xb)-1, 12).astype(int)]
    o['B0_prof'] = [[float(v), float(wr[np.abs(xt-v) < 0.051].max())] for v in xb]
    wr1 = r['B1'][0]+r['B1c'][0]; o['B1pm_prof'] = [[float(v), float(wr1[np.abs(xt-v) < 0.051].max())] for v in xb]
    if l2: o['L2_B0'] = Ko.norm(1)
    o['n'] = int(Ko.n); o['nt'] = int(len(tgt))
    return o

if mode == 'win':
    th = 1j*(np.sqrt(1+4j*nu*k*Om)-1)/(2*nu); ellw = 1/th.imag; lam = 2*np.pi/(k*Om)
    L = Lfac*min(300., max(3*ellw, 25*lam, 20.)); hx = max(L/(320*Lfac), min(lam/14, 1.0))/res
    Y = max(15., 4*np.sqrt(4*nu*(R1+L))); hy0 = min(0.25, max(0.1, 0.1*np.sqrt(8/k)))/res; ny = int(44*res)
    g = wo.Grid(R1, L, hx, Y, ny, hy0)
    W, x, y = eo.Wdof(g)
    ix = np.r_[np.tile(np.arange(g.nx-1)[:, None], (1, g.ny)).ravel(), np.tile(np.arange(g.nx)[:, None], (1, g.ny-1)).ravel()]
    iy = np.r_[np.tile(np.arange(g.ny)[None, :], (g.nx-1, 1)).ravel(), np.tile(np.arange(g.ny-1)[None, :], (g.nx, 1)).ravel()]
    stride = max(1, int(np.ceil(g.nx/24)))
    tm = ((ix % stride == 0) | (ix < 3)) & (iy % 2 == 0) & (np.abs(y) < 8)
    out.update(L=L, hx=g.hx, ny=ny, Y=Y, hy0=hy0)
    out['win'] = run_grid(g, tm, 'win')
else:
    Q = abs(q); h = 1/(3*Q)/res
    Lx = max(40/Q, 10*ell); up = 6/Q; Yb = 15/Q
    res_b = []
    for xc in (R1, R1+30):
        for yc in (0.0, 0.75, 1.5, 2.5, 4.0):
            g = wo.Grid(xc-up, up+Lx, h, Yb, int(round(2*Yb/h)), 2*Yb/int(round(2*Yb/h)))
            g = eo.shift_grid(g, yc)
            W, x, y = eo.Wdof(g)
            tm = (x >= xc) & (x <= xc+max(2*ell, 5/Q)) & (np.abs(y-yc) <= Yb/3)
            o = run_grid(g, tm, 'box'); o['xc'] = xc; o['yc'] = yc; res_b.append(o)
            eo._FC.clear()
    out['boxes'] = res_b
    out['h'] = h; out['Lx'] = Lx; out['Yb'] = Yb
    agg = {}
    for nm in ('B0', 'B1', 'B1c', 'B2', 'B2c'):
        b = max(res_b, key=lambda o: o[nm]['W']); agg[nm] = dict(W=b[nm]['W'], at=b[nm]['at'], plain=max(o[nm]['plain'] for o in res_b))
    out['win'] = agg
out['sec'] = round(time.time()-t0, 1)
print(json.dumps(out)); sys.stdout.flush()
