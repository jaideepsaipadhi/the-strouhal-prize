"""846b: Gamma in separate processes (memory cgroup ~6.3 GB: the W solver (5.3 GB) and the gal/coupling side cannot coexist).
usage: python gstage.py W  fwd|adj  IN.npz OUT.npz      (W side:  dy = -A^{-1} J_d dd   |  dbar = -J_d^T A^{-T} ybar)
       python gstage.py C  <op> IN.npz OUT.npz           (gal/coupling side: see ops below)
Pytrees are stored flat in npz with '/'-joined keys."""
import os, sys, numpy as np
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, '..', 'gal'))
import jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
def flat(T, pre=''):
    out = {}
    for k, v in T.items():
        kk = pre + str(k)
        if isinstance(v, dict): out.update(flat(v, kk + '/'))
        else: out[kk] = np.asarray(v)
    return out
def unflat(F):
    T = {}
    for kk, v in F.items():
        parts = kk.split('/'); d = T
        for p in parts[:-1]:
            p = int(p) if p.lstrip('-').isdigit() else p; d = d.setdefault(p, {})
        p = parts[-1]; p = int(p) if p.lstrip('-').isdigit() else p; d[p] = jnp.asarray(v)
    return T
cj = lambda T: jax.tree_util.tree_map(jnp.conj, T)
TV = lambda f, ct: cj(f(cj(ct))[0])
side, op, fin, fout = sys.argv[1:5]
if side == 'W':
    import wjax as W, wsolve as WS, scipy.sparse.linalg as spl
    GW = W.load('/tmp/cplW176d/wenv.json', '/tmp/cplW176d/w.npz'); S = WS.setup(GW); N = S['N']; Dsc = S['Dsc']
    _, Jd = jax.linearize(lambda d: S['res'](S['y0'], d), S['d0']); _, vJd = jax.vjp(lambda d: S['res'](S['y0'], d), S['d0'])
    def gm(A, M_, b):
        it = [0]; L = spl.LinearOperator((N, N), matvec=lambda v: A(M_(v)))
        u, info = spl.gmres(L, b, rtol=1e-10, restart=300, maxiter=2, callback=lambda r: it.__setitem__(0, it[0] + 1), callback_type='pr_norm')
        print('W gmres its', it[0], 'info', info, flush=True); return M_(u)
    X = unflat(dict(np.load(fin)))
    if op == 'fwdOm':   # 847: dy = -A^{-1} (J_d dd + d_Om res), d_Om res by central FD of the rebuilt residual
        h = 1e-4 * GW['Om']; rp = W.build(dict(GW, Om=GW['Om'] + h)); rm = W.build(dict(GW, Om=GW['Om'] - h))
        rO = jax.tree_util.tree_map(lambda a, b: (a - b) / (2 * h), rp(S['y0'], S['d0']), rm(S['y0'], S['d0']))
        print('W |d_Om res| %.3e' % np.linalg.norm(S['rpack'](rO)), flush=True)
        dy = gm(S['mv'], S['pc'], -Dsc * (S['rpack'](Jd(X)) + S['rpack'](rO))); np.savez(fout, **flat(S['yunpack'](dy))); sys.exit(0)
    if op == 'fwd':
        dy = gm(S['mv'], S['pc'], -Dsc * S['rpack'](Jd(X))); np.savez(fout, **flat(S['yunpack'](dy)))
    else:
        z = gm(S['mvTs'], S['pcT'], S['ypack'](X))          # (DJ)^T z = ybar
        r = S['runpack'](Dsc * z); db = TV(vJd, r); np.savez(fout, **flat(jax.tree_util.tree_map(lambda a: -a, db)))
    sys.exit(0)
# ---------------- C side
import cpl_jax as C, gpts, gal_bc as gb
G = C.setup('/tmp/cplW176d/wenv.json', '/tmp/R48M176d/orbit.npz', '/tmp/cplW176c/w.npz', '/tmp/cplW176d/w.npz'); C.points(G); C.post_setup(G, '/tmp/cplW176d/w.npz')
core, K, M, KW = G.core, G.K, G.M, G.KW
Wd = np.load('/tmp/cplW176d/w.npz'); n = len(Wd['phi'])
inflow = np.where(G.wgrid['inflow'])[0]; xin, yin = G.xf[inflow], G.yv[inflow]
iN = np.where(np.load('/tmp/cplW176d/nudge.npz')['mask'])[0]; xN, yN = G.xf[iN], G.yv[iN]
zc = lambda m: jnp.zeros(m, complex)
PZ = dict(psiH={k: zc(len(G.Hx)) for k in range(K + 1)}, omq={k: zc(len(G.PX)) for k in range(K + 1)}, psiIn={k: zc(len(G.ins)) for k in range(KW + 1)},
          uIn={0: zc(len(G.ins))}, fpsi={k: zc(len(xin)) for k in range(KW + 1)}, fom={k: zc(len(xin)) for k in range(KW + 1)},
          nom={k: zc(len(xN)) for k in range(KW + 1)}, D=jnp.asarray(0.0))
yZ = dict(phi=jnp.zeros(n), Wv=jnp.zeros(n)); yZ.update({('%s%d' % (a, k)): zc(n) for k in range(1, KW + 1) for a in ('ps', 'a')})
ypk = lambda y: {kk: y[kk] for kk in ['Wv'] + ['a%d' % k for k in range(1, KW + 1)]}
def prep(P, yp):
    L, co = C.lat_data(G, P, yp)
    d = dict(phi_in=jnp.real(P['fpsi'][0]), W_in=G.X0W * jnp.real(P['fom'][0]), phiy=L['phiy'], W_g=jnp.zeros(n).at[iN].set(xN * jnp.real(P['nom'][0])))
    for k in range(1, KW + 1):
        d['om_in%d' % k] = P['fom'][k]; d['ps_in%d' % k] = P['fpsi'][k]; d['lps%d' % k] = L['ps%d' % k]; d['nom%d' % k] = jnp.zeros(n, complex).at[iN].set(P['nom'][k])
    return d
def post(P, yp, y):
    co = {k: C.Hfit(G, k, P['psiH'], P['omq'], yp) for k in range(K + 1)}
    gA, gB = C.g_rows(G, co, P, yp, y, P['D']); return jnp.concatenate([jnp.stack(gA).ravel(), jnp.stack(gB).ravel()])
def LIN(f, z, tr=False):
    jf = lambda t: jax.jvp(f, (z,), (t,))[1]
    return jf, (jax.vjp(f, z)[1] if tr else None)     # f affine: vjp at any point = transpose of its linear part
def pts_E(dc, x, y, which, ch=250):
    r = np.hypot(x, y); th = np.arctan2(y, x); out = {w: [] for w in which}
    for i in range(0, len(r), ch):
        o = gpts.E(core, dc, r[i:i + ch], th[i:i + ch], which)
        for w in which: out[w].append(o[w])
    return {w: np.concatenate(out[w], axis=1) for w in which}
def pts_ET(Gb, x, y, ch=250):
    r = np.hypot(x, y); th = np.arctan2(y, x); acc = 0
    for i in range(0, len(r), ch): acc = acc + gpts.ET(core, {w: v[:, i:i + ch] for w, v in Gb.items()}, r[i:i + ch], th[i:i + ch])
    return acc
def P_from_dc(dc):
    H = pts_E(dc, G.Hx, G.Hy, ('psi',)); Q = pts_E(dc, G.PX, G.PY, ('om',)); I = pts_E(dc, G.xf[G.ins], G.yv[G.ins], ('psi', 'ux'))
    F = pts_E(dc, xin, yin, ('psi', 'om')); Nn = pts_E(dc, xN, yN, ('om',))
    D = float(np.real(gb.drag_functional(core.basis, dc, 0.04, total=False)[0][K]))
    return dict(psiH={k: H['psi'][K + k] for k in range(K + 1)}, omq={k: Q['om'][K + k] for k in range(K + 1)}, psiIn={k: I['psi'][K + k] for k in range(KW + 1)},
                uIn={0: I['ux'][K]}, fpsi={k: F['psi'][K + k] for k in range(KW + 1)}, fom={k: F['om'][K + k] for k in range(KW + 1)},
                nom={k: Nn['om'][K + k] for k in range(KW + 1)}, D=np.asarray(D))
def P_T(Pb):
    def stack(d, kmax):
        a = np.zeros((2 * K + 1,) + np.asarray(d[0]).shape, complex)
        for k in range(kmax + 1): a[K + k] = np.asarray(d[k])
        return a
    out = pts_ET({'psi': stack(Pb['psiH'], K)}, G.Hx, G.Hy) + pts_ET({'om': stack(Pb['omq'], K)}, G.PX, G.PY)
    out = out + pts_ET({'psi': stack(Pb['psiIn'], KW), 'ux': stack(Pb['uIn'], 0)}, G.xf[G.ins], G.yv[G.ins])
    out = out + pts_ET({'psi': stack(Pb['fpsi'], KW), 'om': stack(Pb['fom'], KW)}, xin, yin) + pts_ET({'om': stack(Pb['nom'], KW)}, xN, yN)
    E3 = core.basis.eval(np.array([float(core.basis.nodes[0])]), 3)[0]; al = -0.04 * 1j * np.pi; s = float(np.real(Pb['D']))
    out[K, M + 1] += s * np.conj(al) * E3; out[K, M - 1] += -s * np.conj(al) * E3
    return out
X = dict(np.load(fin))
if op == 'P':        # dc -> P, dd_P = prep_P P
    dc = X['dc']; P = P_from_dc(dc); f, _ = LIN(lambda P_: prep(P_, ypk(yZ)), PZ)
    np.savez(fout, **flat({'P': P, 'dd': f(unflat(flat(P)))}))
elif op == 'Y':      # dy -> dd_Y = prep_Y dy
    f, _ = LIN(lambda y: prep(PZ, ypk(y)), yZ); np.savez(fout, **flat(f(unflat(X))))
elif op == 'G':      # (P, dy) -> dg
    T = unflat(X); fP, _ = LIN(lambda P_: post(P_, ypk(yZ), yZ), PZ); fY, _ = LIN(lambda y: post(PZ, ypk(y), y), yZ)
    np.savez(fout, g=np.asarray(fP(T['P']) + fY(T['y'])))
elif op == 'GY':     # dy -> dg (y path only)
    T = unflat(X); fY, _ = LIN(lambda y: post(PZ, ypk(y), y), yZ); np.savez(fout, g=np.asarray(fY(T['y'])))
elif op == 'GT':     # wg -> (Pbar from post, ybar from post)
    w = jnp.asarray(X['g']); _, tP = LIN(lambda P_: post(P_, ypk(yZ), yZ), PZ, True); _, tY = LIN(lambda y: post(PZ, ypk(y), y), yZ, True)
    np.savez(fout, **flat({'Pb': TV(tP, w), 'yb': TV(tY, w)}))
elif op == 'YT':     # dbar -> ybar contribution through prep_Y
    _, tY = LIN(lambda y: prep(PZ, ypk(y)), yZ, True); np.savez(fout, **flat(TV(tY, unflat(X))))
elif op == 'PT':     # (Pb, dbar) -> dc_bar = P^T (Pb + prep_P^T dbar)
    T = unflat(X); _, tP = LIN(lambda P_: prep(P_, ypk(yZ)), PZ, True); Pb2 = TV(tP, T['db'])
    Pt = jax.tree_util.tree_map(lambda a, b: a + b, T['Pb'], Pb2); np.savez(fout, dc=P_T(Pt))
elif op == 'Om':     # 847: explicit Omega derivative of prep (street phase) and post (closure rows) at the base state
    P0 = unflat(flat(P_from_dc(np.asarray(G.c))))
    Wp = np.load('/tmp/cplW176c/w.npz'); Wc = np.load('/tmp/cplW176d/w.npz')
    yb = lambda Wq: {kk: jnp.asarray(Wq[kk]) for kk in yZ}
    yp0, y0 = ypk(yb(Wp)), yb(Wc); Om0, Ph0 = G.Om, [p.copy() for p in G.Phs]; h = 1e-4 * Om0
    def at(Om):
        G.Om = Om; G.Phs = [p * Om / Om0 for p in Ph0]; return prep(P0, yp0), post(P0, yp0, y0)
    dp, gp = at(Om0 + h); dm, gm_ = at(Om0 - h); G.Om, G.Phs = Om0, Ph0
    dd = jax.tree_util.tree_map(lambda a, b: (a - b) / (2 * h), dp, dm); gO = (gp - gm_) / (2 * h)
    print('C |dd_Om| %.3e |g_Om explicit| %.3e' % (np.sqrt(sum(float(jnp.sum(abs(v) ** 2)) for v in jax.tree_util.tree_leaves(dd))), float(jnp.linalg.norm(gO))), flush=True)
    np.savez(fout, **flat({'dd': dd}), gO=np.asarray(gO))
print('C', op, 'done', flush=True)
