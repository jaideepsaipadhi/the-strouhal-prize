"""a390 time-stepper, milestone 0: is the harmonic-balance (HB) residual the time-FFT of a time-local semi-discrete operator?
   R_k(c, Om) = i k Om (B c)_k + FFT_t[ G(a(t)) ]_k,   a(t) = sum_k c_k e^{i k t},  G = the K=0 (steady) gal residual.
Checks it row by row: interior Galerkin rows should agree to roundoff; boundary (DtN/trace) rows are frequency-dependent
and are expected to differ for k != 0 -- that difference is what the time-stepper's periodic boundary scheme must supply.
usage: GAL_R=100 GAL_BC_M0=DTN python3 ts0_consistency.py ORBIT.npz SPEC"""
import os, sys, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path[:0] = [os.path.join(os.path.dirname(HERE), 'gal')]
import gal_core as gc, gal_jac as J, gal_fourier as gf, gal_newton as gn
gn.set_re(float(os.environ.get('GAL_RE', '65')))
src, S = sys.argv[1], sys.argv[2]
x = gn.load_checkpoint(src)[0]
p = S.split(','); p0 = list(p); p0[3] = '0'; S0 = ','.join(p0)            # same mesh / M, K = 0
C = gc._core_for(S); c, Om = gc.unpack_x(x, S); K, M, n = C.K, C.M, C.n
C0 = gc._core_for(S0)
R = gc.residual(x, S); Rk, _ = gc.unpack_x(R, S) if R.ndim == 1 else (R, None)
Rarr = C.residual(c, Om)                                                    # (2K+1, 2M+1, n) array form
D = J._domega(C, c, Om=Om)                                                  # dR/dOm = i k (B c)_k (+ row terms)
Nt = 4*K + 4; t = 2*np.pi*np.arange(Nt)/Nt; E = np.exp(1j*np.outer(t, np.arange(-K, K + 1)))
G = np.zeros((Nt, 2*M + 1, n), complex)
for a in range(Nt):
    at = np.tensordot(E[a], c, axes=(0, 0))[None]                          # (1, 2M+1, n): a(t_a) as a K=0 state
    G[a] = C0.residual(at, Om)[0]
Gk = np.tensordot(np.conj(E).T / Nt, G, axes=(1, 0))                        # FFT_t -> (2K+1, 2M+1, n)
lhs, rhs = Rarr, Om*D + Gk
act = C.zone.act if C.zone is not None else np.ones((2*M + 1, n), bool)
ti = np.asarray(C.basis.trace_idx) if C.use_bc_rows else np.array([], int)
bnd = np.zeros(n, bool); bnd[ti] = True
sc = np.abs(lhs).max()
for k in range(K + 1):
    d = np.abs(lhs[K + k] - rhs[K + k])
    print(f"k={k}: interior rows max diff {d[:, ~bnd][act[:, ~bnd]].max()/sc:.1e} | boundary rows max diff {d[:, bnd].max()/sc if bnd.any() else 0:.1e}")
