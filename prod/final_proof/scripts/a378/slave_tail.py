import os, sys, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); SC = os.path.dirname(HERE)
sys.path[:0] = [os.path.join(SC, 'gal')]
import gal_core as gc, gal_fourier as gf, gal_jac as J, gal_pc as GP, gal_newton as gn, gal_jac as gj
import scipy.sparse as sp, scipy.sparse.linalg as spla
seed, ssz, K1 = sys.argv[1], sys.argv[2], int(sys.argv[3]); sweeps = int(sys.argv[4]) if len(sys.argv) > 4 else 3
gn.set_re(float(os.environ.get('GAL_RE', '65')))
p = ssz.split(','); K0 = int(p[3]); p[3] = str(K1); S = ','.join(p)
t0 = time.time()
x = gn.prolong_gal(gn.load_checkpoint(seed)[0], ssz, S)
C = gc._core_for(S); K, M, n = C.K, C.M, C.n; nm = 2*M + 1
c, Om = gc.unpack_x(x, S)
gc.set_phase_ref(S, c)
def norms(c): return [np.linalg.norm(c[K + k]) for k in range(K + 1)]
def res_c(c): return gc.unpack_x(gc.residual(gc.pack_x(gf.P_S(gf.make_real(c), -1), Om, S), S), S)[0]
r0 = res_c(c); print("seed residual per k: " + ' '.join(f"{np.linalg.norm(r0[K+k]):.1e}" for k in range(K + 1)), flush=True)
lu = {}
for k in range(K0 + 1, K + 1):
    B = J.block(C, c, Om, k, k, 1).tocsr()
    if C.use_bc_rows:
        kept, band, lr = GP._closure_parts(C, Om, k, 1); ti = np.asarray(C.basis.trace_idx); r_, c_, v_ = [], [], []
        for key in set(kept) | set(band):
            D = kept.get(key, 0) - band.get(key, 0)
            if np.any(D):
                tt, jj = np.nonzero(D); r_.append(key[0]*n + ti[tt]); c_.append(key[1]*n + jj); v_.append(D[tt, jj])
        if r_: B = B + sp.csr_matrix((np.concatenate(v_), (np.concatenate(r_), np.concatenate(c_))), shape=B.shape)
    lu[k] = spla.splu(B.tocsc())
print(f"LUs built {time.time()-t0:.0f}s", flush=True)
hk = list(range(K0 + 1, K + 1))
def pk(c): return gc.pack_x(gf.P_S(gf.make_real(c), -1), Om, S)
def hi(c):  return np.concatenate([c[K + k].ravel() for k in hk])
def put(c, h):
    c = c.copy(); L = nm*n
    for i, k in enumerate(hk): c[K + k] = h[i*L:(i+1)*L].reshape(nm, n); c[K - k] = np.conj(c[K + k])[::-1]
    return c
Z = np.zeros_like(c)
for it in range(sweeps):
    r = res_c(c); rh = hi(r); print(f"newton {it}: |R_high| {np.linalg.norm(rh):.2e}  |c_k| k={K0}..{K}: " + ' '.join(f"{v:.2e}" for v in norms(c)[K0:]), flush=True)
    xc = pk(c); N = len(rh); L = nm*n
    def cx(v): return v[:N] + 1j*v[N:]
    def rl(h): return np.concatenate([h.real, h.imag])
    A = spla.LinearOperator((2*N,)*2, matvec=lambda v: rl(hi(gc.unpack_x(gj.jac_action(xc, pk(put(Z, cx(v))), S), S)[0])))
    P = spla.LinearOperator((2*N,)*2, matvec=lambda v: rl(np.concatenate([lu[k].solve(cx(v)[i*L:(i+1)*L]) for i, k in enumerate(hk)])))
    nl = [0]; d, info = spla.gmres(A, -rl(rh), M=P, rtol=1e-6, restart=100, maxiter=3, callback=lambda q: nl.__setitem__(0, nl[0]+1), callback_type='pr_norm')
    lam = 1.0
    while lam > 1e-3:
        cn = gf.P_S(gf.make_real(put(c, hi(c) + lam*cx(d))), -1)
        if np.linalg.norm(hi(res_c(cn))) < np.linalg.norm(rh): break
        lam /= 2
    if lam <= 1e-3: print(f"   gmres {nl[0]} info {info}: no descent; stopping", flush=True); break
    c = cn; print(f"   gmres {nl[0]} info {info} lam {lam}", flush=True)
nk = norms(c)
print("ratios: " + ' '.join(f"k{k}:{nk[k]/nk[k-1]:.3f}" for k in range(2, K + 1)))
print("low-k residual induced: " + ' '.join(f"{np.linalg.norm(res_c(c)[K+k]):.1e}" for k in range(K0 + 1)))
print(f"done {time.time()-t0:.0f}s")
