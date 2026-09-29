"""Space-time Newton prototype (gaps 2+3 mechanics): harmonics |k|<=K, grid = dns2 (log-r FD4 x theta collocation),
unknowns (omega_k, psi_k)_k and Omega; GMRES on the bordered Jacobian, preconditioned by the DEFLATED NEUMANN inverse
of L2'' (mean-flow blocks + rank-r deflation + N sweeps).  Usage: python3 st_newton.py Nr Nt K R"""
import numpy as np, sys, os, time, gc, scipy.sparse as sp, scipy.sparse.linalg as spla
src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'm1s.py')).read().split("Dfull = DF(2 * K)")[0]
exec(src)                                   # spins up the orbit, builds grid operators, block(), tang, dOm, harm()
nk = len(ks); dimS = 2 * M * nk
# ---------- state <-> harmonics ----------
x = np.concatenate([np.concatenate([harm(k)[1].ravel(), harm(k)[0].ravel()]) for k in ks] + [np.array([Om + 0j])])
def herm(x):
    y = x.copy()
    for i, k in enumerate(ks):
        j = ks.index(-k); a = y[2*M*i:2*M*(i+1)]; b = y[2*M*j:2*M*(j+1)]
        m = (a + np.conj(b)) / 2; y[2*M*i:2*M*(i+1)] = m; y[2*M*j:2*M*(j+1)] = np.conj(m)
    y[-1] = y[-1].real
    return y
x = herm(x)
if os.environ.get('RESTART'): x = herm(np.load(os.environ['RESTART']))
xref = x.copy(); tref = np.conj(tang) / np.linalg.norm(tang)
def unpack(x):
    W = {k: x[2 * M * i: 2 * M * i + M] for i, k in enumerate(ks)}; P = {k: x[2 * M * i + M: 2 * M * (i + 1)] for i, k in enumerate(ks)}
    return W, P, x[-1].real
NTS = 4 * K + 4; ts = 2 * np.pi * np.arange(NTS) / NTS
bc_out = np.zeros(M); bc_out[outer] = (d.R * np.sin(np.tile(d.th, nr)))[outer]          # psi = R sin(th) at r = R (k=0)
def resid(x):
    W, P, Om_ = unpack(x)
    wt = [sum(W[k] * np.exp(1j * k * t) for k in ks).real for t in ts]; pt = [sum(P[k] * np.exp(1j * k * t) for k in ks).real for t in ts]
    Nt_ = [e2 @ ((Dt @ p) * (Ds @ w) - (Ds @ p) * (Dt @ w)) for w, p in zip(wt, pt)]
    out = []
    for k in ks:
        Nk = sum(n_ * np.exp(-1j * k * t) for n_, t in zip(Nt_, ts)) / NTS
        w, p = W[k], P[k]
        fw = Mi @ (1j * k * Om_ * w + Nk - nu * (Lap @ w) + sig @ w) + Bo @ w + Wc @ p
        fp = Mi @ (Lap @ p + w) + Bo @ p - (bc_out if k == 0 else 0)
        out += [fw, fp]
    return np.concatenate(out + [np.array([tref @ (x[:-1] - xref[:-1])])])
def jac(x):
    W, P, Om_ = unpack(x)
    global ADV
    ADV = {j: (adv(P[j].reshape(nr, nt), W[j].reshape(nr, nt)) if abs(j) <= K else (sp.csr_matrix((M, M)), sp.csr_matrix((M, M))))
           for j in range(-2 * K, 2 * K + 1)}
    globals()['Om'] = Om_
    Bm = sp.bmat([[block(k, kp, 2 * K) for kp in ks] for k in ks]).tocsr()
    dO = np.concatenate([np.concatenate([Mi @ (1j * k * W[k]), np.zeros(M)]) for k in ks])
    n = dimS + 1
    def mv(v):
        v = np.ravel(v).astype(complex)
        return np.concatenate([Bm @ v[:-1] + dO * v[-1], np.array([tref @ v[:-1]])])
    D = spla.LinearOperator((n, n), matvec=mv, dtype=complex)
    D0 = sp.block_diag([block(k, k, 0) for k in ks]).tocsr()
    return D, Bm, D0
def precond(Bm, D0, r=4, Nsw=int(os.environ.get('NSW', '12'))):
    lus = [spla.splu(block(k, k, 0).tocsc(), permc_spec='MMD_AT_PLUS_A') for k in ks]
    E = (Bm - D0).tocsr()
    def D0inv(b):
        out = np.empty_like(b)
        for i, lu in enumerate(lus): sl = slice(2 * M * i, 2 * M * (i + 1)); out[sl] = lu.solve(b[sl])
        return out
    def TH(y):
        z = np.empty_like(y)
        for i, lu in enumerate(lus): sl = slice(2 * M * i, 2 * M * (i + 1)); z[sl] = lu.solve(y[sl], trans='H')
        return -(E.conj().T @ z)
    T = lambda v: -D0inv(E @ v)
    opR = spla.LinearOperator((dimS, dimS), matvec=lambda v: T(np.ravel(v).astype(complex)), dtype=complex)
    opL = spla.LinearOperator((dimS, dimS), matvec=lambda v: TH(np.ravel(v).astype(complex)), dtype=complex)
    lr, V = spla.eigs(opR, k=r, which='LM', tol=1e-8); ll, Wv = spla.eigs(opL, k=r, which='LM', tol=1e-8)
    Wv = Wv[:, [int(np.argmin(abs(np.conj(ll) - l))) for l in lr]]; Wv = Wv @ np.linalg.inv(Wv.conj().T @ V).conj().T
    TV = np.column_stack([T(V[:, i]) for i in range(r)]); Sm = np.linalg.inv(np.eye(r) - Wv.conj().T @ TV)
    Q = lambda v: v - V @ (Wv.conj().T @ v)
    def Ainv(b):                              # approx (I - T)^{-1} D0^{-1} b
        c = D0inv(b); y = V @ (Sm @ (Wv.conj().T @ c)); q = Q(c); acc = q.copy()
        for _ in range(Nsw - 1): q = Q(T(Q(q))); acc += q
        return y + acc
    print('   deflated eigenvalues', np.round(lr, 3), flush=True)
    return Ainv
print('initial |F| =', np.linalg.norm(resid(x)), flush=True)
for it in range(12):
    t0 = time.time(); Fx = resid(x); nF = np.linalg.norm(Fx)
    print(f'Newton {it}: |F| = {nF:.3e}  Omega = {x[-1].real:.10f}', flush=True)
    if nF < 1e-10: break
    Ainv = None; gc.collect()
    D, Bm, D0 = jac(x); Ainv = precond(Bm, D0)
    Pop = spla.LinearOperator(D.shape, matvec=lambda v: np.concatenate([Ainv(np.ravel(v)[:-1].astype(complex)), np.ravel(v)[-1:]]), dtype=complex)
    cnt = [0]
    dx, info = spla.gmres(D, -Fx, M=Pop, rtol=1e-8, restart=60, maxiter=4, callback=lambda r_: cnt.__setitem__(0, cnt[0] + 1), callback_type='pr_norm')
    print(f'      dOmega = {dx[-1].real:+.4e} (discarded Im {dx[-1].imag:+.2e})', flush=True)
    dx[-1] = dx[-1].real          # Omega is a REAL unknown; resid uses only Re, so the Jacobian's complex
                                  # Omega-column is inconsistent unless the step is projected
    best = None
    for al in (1.0, 0.5, 0.25, 0.125, 0.0625, 0.03125):
        nn = np.linalg.norm(resid(x + al * dx))
        print(f'      alpha {al}: |F| = {nn:.3e}', flush=True)
        if best is None or nn < best[1]: best = (al, nn)
        if nn < nF: break
    x = herm(x + best[0] * dx); np.save(f'st_x_{Nr}_{Nt}_{K}.npy', x)
    print(f'   gmres info {info}, iters {cnt[0]}, alpha {best[0]}, {time.time() - t0:.0f}s', flush=True)
np.save(f'st_x_{Nr}_{Nt}_{K}.npy', x)
