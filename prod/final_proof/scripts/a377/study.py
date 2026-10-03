import sys, time, numpy as np
from zsolve import *
n, Nr = int(sys.argv[1]), int(sys.argv[2]); NT = int(sys.argv[3]) if len(sys.argv) > 3 else 2048
a, b, K = 60.0, 200.0, 1
th = 2*np.pi*np.arange(NT)/NT - np.pi
def wake_data(r, d):   # self-similar wake psi (k=0 erf step, k=1 decaying Hermite street), r-derivative d
    B = hb.basis_rderivs(r, th, 0, 4, 0.8, NU)                 # cols: [F0, g0..g3, S]
    S = B[d][-1]; G = B[d][1:5]; G0 = B[0][1:5]
    e = 0.05*np.exp(-4e-3*(r-a)); de = -4e-3*e
    p1 = e*(G[1] + 0.5j*G[2]) if d == 0 else e*(G[1] + 0.5j*G[2]) + de*(G0[1] + 0.5j*G0[2])
    return np.array([0.5/(2*np.pi)*S, p1])
t0 = time.time()
A = Annulus(a, b, K, Nr, NT, hybrid(8, n), UC=1.0, bc_a=('data', lambda d: wake_data(a, d)), bc_b=('soft', lambda d: wake_data(b, 0)))
x = A.solve(its=3)
rr = list(np.linspace(a+5, b-5, 9))
S = A.strong_residual(x, rr)
print(f"n={n} Nr={Nr} N={A.N}  ({time.time()-t0:.0f}s)  strong residual/max|zeta| k=0: max {S[:,0].max():.1e} med {np.median(S[:,0]):.1e} | k=1: max {S[:,1].max():.1e} med {np.median(S[:,1]):.1e}", flush=True)
f = A.F(x); nres = A.res_rows(x[None]).size*2
print(f"  |res rows| {np.linalg.norm(f[:nres]):.2e}  |bc rows| {np.linalg.norm(f[nres:]):.2e}", flush=True)
for r in (80.0, 130.0):
    P = A.fields_at(x[None], r); R = hres_b.residual_b(P, r, K, OM, NU, NT, base=base_d(r, th))[0]
    for k in (0, 1):
        i = np.argmax(np.abs(R[K+k])); Rf = np.fft.fft(R[K+k]); mmx = np.fft.fftfreq(NT, 1/NT)[np.argsort(-np.abs(Rf))[:4]]
        # in-span part vs out-of-span part
        B0 = A.basis(r, th)[0]; Q, _ = np.linalg.qr(B0.T); ins = Q @ (Q.conj().T @ R[K+k])
        print(f"  r={r} k={k}: |R|max {np.abs(R[K+k]).max():.2e} at theta {th[i]:+.3f}; top m {mmx}; in-span {np.abs(ins).max():.2e} out-of-span {np.abs(R[K+k]-ins).max():.2e}")
