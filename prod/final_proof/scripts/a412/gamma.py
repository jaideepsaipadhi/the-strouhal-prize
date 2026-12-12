"""846: Gamma = dg/dc (coupled exterior derivative, Omega fixed) and its transpose.
 dc -> point values dP (gpts.E) -> W data dd (prep, affine) -> W tangent with BS self-coupling (yp = y at the fixed point)
 -> dg (post).  All linear parts via jax.jvp/vjp at zero primal (maps are affine)."""
import os, sys, numpy as np, jax, jax.numpy as jnp, time, scipy.sparse.linalg as spl
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, '..', 'gal'))
import wjax as W, wsolve as WS
RSS = lambda t: print(t, 'rss %.2f GB' % (__import__('resource').getrusage(__import__('resource').RUSAGE_SELF).ru_maxrss / 1e6), flush=True)
GW = W.load('/tmp/cplW176d/wenv.json', '/tmp/cplW176d/w.npz'); S = WS.setup(GW); RSS('W solver')
import cpl_jax as C, gpts
G = C.setup('/tmp/cplW176d/wenv.json', '/tmp/R48M176d/orbit.npz', '/tmp/cplW176c/w.npz', '/tmp/cplW176d/w.npz'); C.points(G); C.post_setup(G, '/tmp/cplW176d/w.npz'); RSS('cpl setup')
core, K, M, KW = G.core, G.K, G.M, G.KW; n = GW['n']
inflow = np.where(GW['inflow'])[0]; xin, yin = G.xf[inflow], G.yv[inflow]
mN = np.load('/tmp/cplW176d/nudge.npz')['mask']; iN = np.where(mN)[0]; xN, yN = G.xf[iN], G.yv[iN]
import gal_bc as gb
def pts_E(dc, x, y, which, ch=250):
    r = np.hypot(x, y); th = np.arctan2(y, x); out = {w: [] for w in which}
    for i in range(0, len(r), ch):
        o = gpts.E(core, dc, r[i:i + ch], th[i:i + ch], which)
        for w in which: out[w].append(o[w])
    return {w: np.concatenate(out[w], axis=1) for w in which}
def pts_ET(Gb, x, y, ch=250):
    r = np.hypot(x, y); th = np.arctan2(y, x); acc = 0
    for i in range(0, len(r), ch):
        acc = acc + gpts.ET(core, {w: v[:, i:i + ch] for w, v in Gb.items()}, r[i:i + ch], th[i:i + ch])
    return acc
# ---------------- point values (perturbation) as a dict of jnp arrays indexed [k]
def P_from_dc(dc):
    H = pts_E(dc, G.Hx, G.Hy, ('psi',)); Q = pts_E(dc, G.PX, G.PY, ('om',)); I = pts_E(dc, G.xf[G.ins], G.yv[G.ins], ('psi', 'ux'))
    F = pts_E(dc, xin, yin, ('psi', 'om')); N = pts_E(dc, xN, yN, ('om',))
    D = float(np.real(gb.drag_functional(core.basis, dc, 0.04, total=False)[0][K]))
    return dict(psiH={k: jnp.asarray(H['psi'][K + k]) for k in range(K + 1)}, omq={k: jnp.asarray(Q['om'][K + k]) for k in range(K + 1)},
                psiIn={k: jnp.asarray(I['psi'][K + k]) for k in range(KW + 1)}, uIn={0: jnp.asarray(I['ux'][K])},
                fpsi={k: jnp.asarray(F['psi'][K + k]) for k in range(KW + 1)}, fom={k: jnp.asarray(F['om'][K + k]) for k in range(KW + 1)},
                nom={k: jnp.asarray(N['om'][K + k]) for k in range(KW + 1)}, D=jnp.asarray(D))
def P_T(Pb):
    """adjoint of P_from_dc: cotangent dict -> dc_bar (full array)."""
    def stack(d, kmax):
        a = np.zeros((2 * K + 1,) + np.asarray(d[0]).shape, complex)
        for k in range(kmax + 1): a[K + k] = np.asarray(d[k])
        return a
    out = pts_ET({'psi': stack(Pb['psiH'], K)}, G.Hx, G.Hy) + pts_ET({'om': stack(Pb['omq'], K)}, G.PX, G.PY)
    out = out + pts_ET({'psi': stack(Pb['psiIn'], KW), 'ux': stack(Pb['uIn'], 0)}, G.xf[G.ins], G.yv[G.ins])
    out = out + pts_ET({'psi': stack(Pb['fpsi'], KW), 'om': stack(Pb['fom'], KW)}, xin, yin) + pts_ET({'om': stack(Pb['nom'], KW)}, xN, yN)
    # drag: D = Re(-nu i pi (f1 - fm1)), f = p3 at wall, k = 0
    E3 = core.basis.eval(np.array([float(core.basis.nodes[0])]), 3)[0]; al = -0.04 * 1j * np.pi; s = float(np.real(Pb['D']))
    out[K, M + 1] += s * np.conj(al) * E3; out[K, M - 1] += -s * np.conj(al) * E3
    return out
# ---------------- prep: (P, yp) -> W data (keys as wjax.data_from), linear part
def prep(P, yp):
    L, co = C.lat_data(G, P, yp)
    d = dict(phi_in=jnp.real(P['fpsi'][0]), W_in=G.X0W * jnp.real(P['fom'][0]), phiy=L['phiy'],
             W_g=jnp.zeros(n).at[iN].set(xN * jnp.real(P['nom'][0])))
    for k in range(1, KW + 1):
        d['om_in%d' % k] = P['fom'][k]; d['ps_in%d' % k] = P['fpsi'][k]; d['lps%d' % k] = L['ps%d' % k]
        d['nom%d' % k] = jnp.zeros(n, complex).at[iN].set(P['nom'][k])
    return d, co
def post(P, yp, y):
    _, co = C.lat_data(G, P, yp) if False else (None, {k: C.Hfit(G, k, P['psiH'], P['omq'], yp) for k in range(K + 1)})
    gA, gB = C.g_rows(G, co, P, yp, y, P['D'])
    return jnp.concatenate([jnp.stack(gA).ravel(), jnp.stack(gB).ravel()])
# ---------------- linear maps at zero primal (exact linear parts of the affine maps)
cj = lambda T: jax.tree_util.tree_map(jnp.conj, T)
def zlike(T): return jax.tree_util.tree_map(jnp.zeros_like, T)
y0 = S['y0']; yZ = zlike(y0)
zc = lambda m: jnp.zeros(m, complex)
PZ = dict(psiH={k: zc(len(G.Hx)) for k in range(K + 1)}, omq={k: zc(len(G.PX)) for k in range(K + 1)}, psiIn={k: zc(len(G.ins)) for k in range(KW + 1)},
          uIn={0: zc(len(G.ins))}, fpsi={k: zc(len(xin)) for k in range(KW + 1)}, fom={k: zc(len(xin)) for k in range(KW + 1)},
          nom={k: zc(len(xN)) for k in range(KW + 1)}, D=jnp.asarray(0.0))
ypk = lambda y: {kk: y[kk] for kk in ['Wv'] + ['a%d' % k for k in range(1, KW + 1)]}
def LIN(f, z):
    jf = lambda t: jax.jvp(f, (z,), (t,))[1]
    return jf, jax.linear_transpose(jf, z)
import gc as _g, ctypes as _ct; _g.collect(); _ct.CDLL('libc.so.6').malloc_trim(0); RSS('pre-LIN'); prepP, tp_prepP = LIN(lambda P: prep(P, ypk(yZ))[0], PZ)
prepY, tp_prepY = LIN(lambda y: prep(PZ, ypk(y))[0], yZ)
postP, tp_postP = LIN(lambda P: post(P, ypk(yZ), yZ), PZ)
postY, tp_postY = LIN(lambda y: post(PZ, ypk(y), y), yZ)
_, Jd = jax.linearize(lambda d: S['res'](y0, d), S['d0']); _, tp_Jd = jax.vjp(lambda d: S['res'](y0, d), S['d0'])
_, tp_Jy = jax.vjp(lambda y: S['res'](y, S['d0']), y0)
RSS('W lin')
vjp_prepP = lambda ct: tp_prepP(ct); vjp_prepY = lambda ct: tp_prepY(ct); vjp_postP = lambda ct: tp_postP(ct)
vjp_postY = lambda ct: tp_postY(ct); vjp_Jd = lambda ct: tp_Jd(ct); vjp_Jy = lambda ct: tp_Jy(ct)
RSS('linearized')
TV = lambda f, ct: cj(f(cj(ct))[0])                       # real-inner-product transpose from jax vjp
Dsc = S['Dsc']; N = S['N']
def Aop(v):                                               # scaled (J_y + J_d prep_y) on packed y
    y = S['yunpack'](np.asarray(v, float)); r = [a + b for a, b in zip(S['Jy'](y), Jd(prepY(y)))]
    return Dsc * S['rpack'](r)
def AopT(w):
    r = S['runpack'](Dsc * np.asarray(w, float))
    yb = TV(vjp_Jy, r); dbar = TV(vjp_Jd, r); yb2 = TV(vjp_prepY, dbar)
    return S['ypack'](jax.tree_util.tree_map(lambda a, b: a + b, yb, yb2))
def gm(A, M_, b, tol=1e-9):
    it = [0]; Lop = spl.LinearOperator((N, N), matvec=lambda v: A(M_(v)))
    u, info = spl.gmres(Lop, b, rtol=tol, restart=300, maxiter=1, callback=lambda r: it.__setitem__(0, it[0] + 1), callback_type='pr_norm')
    print('   gmres its', it[0], 'info', info, flush=True); return M_(u)
def gamma(dc):
    P = P_from_dc(dc)
    rhs = -Dsc * S['rpack'](Jd(prepP(P)))
    dy = S['yunpack'](gm(Aop, S['pc'], rhs))
    return np.asarray(postP(P) + postY(dy))
def gammaT(wg):
    wg = jnp.asarray(wg)
    Pb = TV(vjp_postP, wg); yb = TV(vjp_postY, wg)                # g-cotangent onto P and y
    z = gm(AopT, S['pcT'], S['ypack'](yb))                        # (D A)^T z = yb  ->  z is the scaled-residual cotangent
    r = S['runpack'](Dsc * z)                                     # residual cotangent  rbar = D z
    dbar = TV(vjp_Jd, r); Pb2 = TV(vjp_prepP, dbar)
    Pt = jax.tree_util.tree_map(lambda a, b: a - b, Pb, Pb2)
    return P_T(Pt)
if __name__ == '__main__':
    rng = np.random.default_rng(0); sh = (2 * K + 1, 2 * M + 1, core.n)
    dc = (rng.standard_normal(sh) + 1j * rng.standard_normal(sh)) * 1e-3
    t = time.time(); gv = gamma(dc); print('Gamma %.0fs |Gamma dc| %.3e' % (time.time() - t, np.linalg.norm(gv)), flush=True)
    wg = rng.standard_normal(gv.shape) + (1j * rng.standard_normal(gv.shape) if np.iscomplexobj(gv) else 0)
    t = time.time(); gt = gammaT(wg); print('GammaT %.0fs' % (time.time() - t), flush=True)
    print('dot test <w,G dc> %.10e  <GT w, dc> %.10e' % (np.real(np.vdot(wg, gv)), np.real(np.vdot(gt, dc))), flush=True)
