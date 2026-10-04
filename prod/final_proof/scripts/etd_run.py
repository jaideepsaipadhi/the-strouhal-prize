# 152 driver: python etd_run.py R1 kmin kmax mode L hx [ny=40] [Y=0(auto)] [xstride_cells=0(auto)] [ymax=6]
#  -> one json line: per target block k, weighted-sup row of K = S_chain R (total, per tag, Wiener-weighted), argmax.
#  Norm as 132: ||K||_W = max_t sum_s |K_ts| W_t/W_s (max-over-MAC-components sup), sources summed over ALL k'.
import sys, time, json, numpy as np
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import etd_ops as et, ek1_ops as eo, wknp_ops as wo
R1 = float(sys.argv[1]); kmin, kmax = int(sys.argv[2]), int(sys.argv[3]); mode = sys.argv[4]
L = float(sys.argv[5]); hx = float(sys.argv[6]); ny = int(sys.argv[7]) if len(sys.argv) > 7 else 40
Y = float(sys.argv[8]) if len(sys.argv) > 8 and float(sys.argv[8]) > 0 else max(15., 4*np.sqrt(4*et.nu*(R1+L)))
xs = int(sys.argv[9]) if len(sys.argv) > 9 else 0; ymax = float(sys.argv[10]) if len(sys.argv) > 10 else 6.0
ks = list(range(kmin, kmax+1)); t0 = time.time()
hy0 = min(0.25, max(0.1, 0.1*np.sqrt(8/kmax)))
g = wo.Grid(R1, L, hx, Y, ny, hy0)
ch = et.Chain(g, ks, mode); tfac = time.time()-t0
n, Nb = ch.n, ch.Nb; W, x, y = eo.Wdof(g); iW = 1/W
ix = np.r_[np.tile(np.arange(g.nx-1)[:, None], (1, g.ny)).ravel(), np.tile(np.arange(g.nx)[:, None], (1, g.ny-1)).ravel()]
iy = np.r_[np.tile(np.arange(g.ny)[None, :], (g.nx-1, 1)).ravel(), np.tile(np.arange(g.ny-1)[None, :], (g.nx, 1)).ravel()]
stride = xs if xs > 0 else max(1, int(np.ceil(g.nx/16)))
tm = ((ix % stride == 0) | (ix < 2) | (ix >= g.nx-3)) & (iy % 2 == 0) & (np.abs(y) < ymax)
tl = np.nonzero(tm)[0]
rem = ch.rem(); srcs = sorted(set(r[1] for r in rem)); tags = sorted(set(r[3] for r in rem))
om = lambda k: 1.0+abs(k)
res = {k: dict(tot=np.zeros(len(tl)), wie=np.zeros(len(tl)), **{tg: np.zeros(len(tl)) for tg in tags}) for k in ks}
RT = [(i, src, M.T.tocsr(), tg) for (i, src, M, tg) in rem]
for bi, k in enumerate(ks):
    tg_glob = bi*Nb+tl
    for t, R in ch.rows(tg_glob):
        ii = np.searchsorted(tg_glob, t)
        acc = {s: 0 for s in srcs}; acct = {}
        for (i, src, MT, tg) in RT:
            v = MT@(R[:, i*Nb:i*Nb+n].T)          # (n, nt) : row over source src
            acc[src] = acc[src]+v; acct[tg] = acct.get(tg, 0)+np.abs(v)
        tot = sum(iW@np.abs(acc[s]) for s in srcs); wie = sum(iW@np.abs(acc[s])*om(k)/om(s) for s in srcs)
        res[k]['tot'][ii] = W[t-bi*Nb]*tot; res[k]['wie'][ii] = W[t-bi*Nb]*wie
        for tg, a in acct.items(): res[k][tg][ii] = W[t-bi*Nb]*(iW@a)
out = dict(R1=R1, ks=ks, mode=mode, L=L, hx=g.hx, ny=ny, Y=Y, hy0=hy0, N=int(ch.G.shape[0]), nt=int(len(tl)),
           nnzLU=int(ch.lu.L.nnz+ch.lu.U.nnz), tfac=round(tfac, 1))
blk = {}
for k in ks:
    r = res[k]; i = int(np.argmax(r['tot'])); xt, yt = x[tl], y[tl]
    blk[k] = dict(tot=float(r['tot'][i]), at=[round(float(xt[i]), 2), round(float(yt[i]), 2)], wiener=float(r['wie'].max()),
                  **{tg: float(r[tg].max()) for tg in tags})
    xb = np.unique(np.round(xt, 1)); xb = xb[np.linspace(0, len(xb)-1, min(8, len(xb))).astype(int)]
    blk[k]['prof'] = [[float(v), round(float(r['tot'][np.abs(xt-v) < 0.051].max()), 4)] for v in xb]
out['blocks'] = blk; out['sec'] = round(time.time()-t0, 1)
print(json.dumps(out)); sys.stdout.flush()
