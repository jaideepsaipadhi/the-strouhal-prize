"""843b: tangent W solve  J_y dy = b  (and J_y^T), GMRES with block-Jacobi PC (mean Newton J, street LUs)."""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spl, jax, jax.numpy as jnp, time
import wjax as W, resource
RSS=lambda tag: print(tag,'rss %.2f GB'%(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6),flush=True)
def setup(G):
    res = W.build(G); y0, d0 = W.state_from(G), W.data_from(G); n, KW = G['n'], G['KW']
    # ---- PC blocks
    g = G; phi, Wv = np.asarray(G['phi']), np.asarray(G['Wv'])
    src = open(W.os.path.join(W.here, 'w_s3.py')).read()
    body = src[src.index('        Bp, Ap, BW, AW = B @ phi'):src.index('        J = sp.bmat([[J11, J12], [J21, J22]]).tocsr(); R = np.r_[R1, R2]')]
    body = '\n'.join(l[8:] for l in body.splitlines())
    loc = dict(g); loc.update(phi=phi, Wv=Wv, rhs=np.zeros(n)); exec(body, loc)
    Jm = sp.bmat([[loc['J11'], loc['J12']], [loc['J21'], loc['J22']]]).tocsc()
    RSS('mean J built'); scm = 1 / np.maximum(abs(Jm).max(axis=1).toarray().ravel(), 1e-300); lum = spl.splu((sp.diags(scm) @ Jm).tocsc().astype(np.float32)); RSS('mean LU')
    om0 = g['ix'] * Wv; u0 = 1 + g['eps'] * (g['B'] @ phi); v0 = -(g['Dx'] @ phi); w0x, w0y = g['Dx'] @ om0, g['Dy'] @ om0
    import gc as _gc, ctypes as _ct
    _trim = _ct.CDLL('libc.so.6').malloc_trim; sk = {}
    PCK = int(W.os.environ.get('PCK', '3'))
    for k in range(1, PCK + 1): _s = g['street_system'](k, u0, v0, w0x, w0y); sk[k] = (getattr(_s[0], 'lu', _s[0]),) + tuple(_s[1:]); del _s; _gc.collect(); _trim(0); RSS('street %d' % k)
    fy = jax.jit(lambda y: res(y, d0))
    _, Jy = jax.linearize(lambda y: res(y, d0), y0); Jy = jax.jit(Jy)
    _, vjp = jax.vjp(lambda y: res(y, d0), y0)
    keys = ['phi', 'Wv'] + [nm % k for k in range(1, KW + 1) for nm in ('ps%d', 'a%d')]
    cplx = [False, False] + [True] * (2 * KW)
    # real packing of state (same order as residual blocks: R1~phi, R2~Wv, (ps,a)_k)
    def ypack(y): return np.concatenate([np.asarray(y[kk]).real if not c else np.r_[np.asarray(y[kk]).real, np.asarray(y[kk]).imag] for kk, c in zip(keys, cplx)])
    def yunpack(v):
        y = {}; o = 0
        for kk, c in zip(keys, cplx):
            if c: y[kk] = jnp.asarray(v[o:o + n] + 1j * v[o + n:o + 2 * n]); o += 2 * n
            else: y[kk] = jnp.asarray(v[o:o + n], dtype=jnp.float64); o += n
        return y
    def rpack(r): return np.concatenate([np.asarray(r[i]).real if not c else np.r_[np.asarray(r[i]).real, np.asarray(r[i]).imag] for i, c in enumerate(cplx)])
    def runpack(v):
        out = []; o = 0
        for c in cplx:
            if c: out.append(jnp.asarray(v[o:o + n] + 1j * v[o + n:o + 2 * n])); o += 2 * n
            else: out.append(jnp.asarray(v[o:o + n])); o += n
        return out
    N = len(ypack(y0))
    mv0 = lambda v: rpack(Jy(yunpack(np.asarray(v, float))))
    cj = lambda T: jax.tree_util.tree_map(jnp.conj, T)
    mvT = lambda w: ypack(cj(vjp(cj(runpack(w)))[0]))
    # row scaling D (as w_s3 scales each block): mean scm, street sc_k (k > PCK reuse the last available)
    Dsc = [scm]
    for k in range(1, KW + 1):
        sck = sk[min(k, max(sk))][1]; Dsc.append(np.r_[sck[:n], sck[:n], sck[n:], sck[n:]])
    Dsc = np.concatenate(Dsc)
    def pc(v):
        out = np.empty_like(v); out[:2 * n] = lum.solve((v[:2 * n]).astype(np.float32)).astype(float); o = 2 * n
        for k in range(1, KW + 1):
            r = v[o:o + 4 * n]; rc = np.r_[r[:n] + 1j * r[n:2 * n], r[2 * n:3 * n] + 1j * r[3 * n:]]
            if k in sk: lu, sc, _, _ = sk[k]; z = lu.solve(rc.astype(np.complex64)).astype(complex)
            else: z = rc
            out[o:o + 4 * n] = np.r_[z[:n].real, z[:n].imag, z[n:].real, z[n:].imag]; o += 4 * n
        return out
    mv = lambda v: Dsc * mv0(v)
    mvTs = lambda w: mvT(Dsc * np.asarray(w, float))          # (D J)^T
    def pcT(v):
        out = np.empty_like(v); out[:2 * n] = lum.solve((v[:2 * n]).astype(np.float32), trans='T').astype(float); o = 2 * n
        for k in range(1, KW + 1):
            r = v[o:o + 4 * n]; rc = np.r_[r[:n] + 1j * r[n:2 * n], r[2 * n:3 * n] + 1j * r[3 * n:]]
            if k in sk: lu = sk[k][0]; z = lu.solve(rc.astype(np.complex64), trans='H').astype(complex)
            else: z = rc
            out[o:o + 4 * n] = np.r_[z[:n].real, z[:n].imag, z[n:].real, z[n:].imag]; o += 4 * n
        return out
    return dict(mvTs=mvTs, pcT=pcT, Dsc=Dsc, mv0=mv0, N=N, mv=mv, mvT=mvT, pc=pc, ypack=ypack, yunpack=yunpack, rpack=rpack, runpack=runpack, y0=y0, d0=d0, res=res, Jy=Jy)
def solve(S, b, tol=1e-10, trans=False):
    N = S['N']; it = [0]
    if not trans:
        A = spl.LinearOperator((N, N), matvec=lambda v: S['mv'](S['pc'](v)))
        u, info = spl.gmres(A, b, rtol=tol, restart=int(W.os.environ.get('RST', 300)), maxiter=int(W.os.environ.get('MAXR', 1)), callback=lambda r: (it.__setitem__(0, it[0] + 1), print('  it', it[0], 'rel %.3e' % r, flush=True) if it[0] % 10 == 0 else None), callback_type='pr_norm')
        return S['pc'](u), info, it[0]
    A = spl.LinearOperator((N, N), matvec=lambda v: S['mvTs'](S['pcT'](v)))
    u, info = spl.gmres(A, b, rtol=tol, restart=int(W.os.environ.get('RST', 300)), maxiter=int(W.os.environ.get('MAXR', 1)), callback=lambda r: (it.__setitem__(0, it[0] + 1), print('  itT', it[0], 'rel %.3e' % r, flush=True) if it[0] % 10 == 0 else None), callback_type='pr_norm')
    return S['pcT'](u), info, it[0]
if __name__ == '__main__':
    G = W.load('/tmp/cplW176d/wenv.json', '/tmp/cplW176d/w.npz'); t = time.time(); S = setup(G); print('setup %.0fs N %d' % (time.time() - t, S['N']), flush=True)
    rng = np.random.default_rng(0); x = rng.standard_normal(S['N']); b = S['mv'](x)
    if W.os.environ.get('TRANS'):
        b = S['mvTs'](x); t = time.time(); y, info, its = solve(S, b, trans=True)
        print('gmresT info', info, 'its', its, '%.0fs' % (time.time() - t), 'rel err %.2e' % (np.linalg.norm(y - x) / np.linalg.norm(x)), flush=True)
        # dot test of the scaled operator
        u = rng.standard_normal(S['N']); v = rng.standard_normal(S['N']); print('dot test (DJ): %.10e %.10e' % (u @ S['mv'](v), S['mvTs'](u) @ v)); raise SystemExit
    t = time.time(); y, info, its = solve(S, b); print('gmres info', info, 'its', its, '%.0fs' % (time.time() - t), 'rel err %.2e' % (np.linalg.norm(y - x) / np.linalg.norm(x)), 'resid %.2e' % (np.linalg.norm(S['mv'](y) - b) / np.linalg.norm(b)), flush=True)
