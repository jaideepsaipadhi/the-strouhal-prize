"""strongres2.py -- 185 (a): basis-independent residual ||P F(x)||_{L2} for a Galerkin orbit x (mod gradients).
rho = curl F (strong vorticity-equation residual, full untruncated products => exact continuum residual of the finite x),
then per (k,m): -(psi_ss - m^2 psi) = r^2 rho on s = log r in [0, log R], psi = 0 at both ends, ||P F||^2 = 2pi*2pi * sum int(|psi_s|^2+m^2|psi|^2) ds.
Split: in-space (|k|<=K,|m|<=M) vs tails; radial shells.  FLOAT (IND).  usage: python3 strongres2.py x.npz SIZE [Kt Mt] [Ns]"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gal'))
import numpy as np, gal_core as gc, gal_fourier as gf, scipy.linalg as sl
f, size = sys.argv[1], sys.argv[2]
d = np.load(f, allow_pickle=True); x = d['x']; gc.set_re(65)
c, Om = gc.unpack_x(x, size); core = gc._core_for(size); K, M = core.K, core.M
Ns = int(os.environ.get('NS', '1500'))
if len(sys.argv) > 4: c = gf.resize(gf.resize(c, int(sys.argv[3]), int(sys.argv[4])), K, M)
K2, M2 = 2*K, 2*M; kv = gf.kvec(K2)[:, None, None]; mv2 = gf.mvec(M2)[None, :, None]
S = np.log(core.R if hasattr(core, 'R') else 100.0); s = np.linspace(0, S, Ns+2)[1:-1]; h = s[1]-s[0]; r = np.exp(s)
def F(rr):
    ur, ut, z, z1 = core.fields(c, rr); br, bt, bz, bz1 = core.base_fields(rr)
    P = lambda a: gf.resize(a, K2, M2)
    ur, ut, z, z1, br, bt, bz, bz1 = map(P, (ur, ut, z, z1, br, bt, bz, bz1))
    Ur, Ut, Z, Z1 = ur+br, ut+bt, z+bz, z1+bz1; ri = (1/rr)[None, None, :]
    return (1j*Om*kv*ur + core.nu*1j*mv2*Z*ri - gf.product(Z, Ut, K2, M2),
            1j*Om*kv*ut - core.nu*Z1 + gf.product(Z, Ur, K2, M2))
rho = np.zeros((2*K2+1, 2*M2+1, Ns), complex); eps = 1e-5
for a in range(0, Ns, 100):
    rr = r[a:a+100]
    Frc, Ftc = F(rr); _, Ftp = F(rr*(1+eps)); _, Ftm = F(rr*(1-eps))
    dFt = (Ftp - Ftm)/(2*eps*rr)[None, None, :]
    rho[..., a:a+100] = (Ftc/rr + dFt) - 1j*mv2*Frc/rr      # (1/r)(r F_th)' - (i m / r) F_r
e_in = e_tk = e_tm = 0.0; shells = {}
main = -2*np.ones(Ns); off = np.ones(Ns-1)
kk = np.abs(gf.kvec(K2)); mm = np.abs(gf.mvec(M2))
edges = [1, 5, 20, 50, 100.001]
for j, mval in enumerate(gf.mvec(M2)):
    A = (np.diag(main) + np.diag(off, 1) + np.diag(off, -1))/h**2 - mval**2*np.eye(Ns)
    lu = sl.lu_factor(-A)
    rhs = (r**2)[None, :]*rho[:, j, :]
    psi = sl.lu_solve(lu, rhs.T).T                       # (nk, Ns)
    en = (np.abs(np.gradient(psi, h, axis=1))**2 + mval**2*np.abs(psi)**2)*h*(2*np.pi)**2   # per-point energy
    for i_k in range(2*K2+1):
        ek = en[i_k]; tot = ek.sum()
        if kk[i_k] <= K and abs(mval) <= M: e_in += tot; cls = 0
        elif kk[i_k] > K: e_tk += tot; cls = 1
        else: e_tm += tot; cls = 1
        for a_, b_ in zip(edges[:-1], edges[1:]):
            key = f'{a_:g}-{b_:g}'; sel = (r >= a_) & (r < b_); shells.setdefault(key, [0, 0]); shells[key][cls] += ek[sel].sum()
tag = size + (f" trunc K={sys.argv[3]} M={sys.argv[4]}" if len(sys.argv) > 4 else "")
print(f"{tag}: ||P F|| in-space = {np.sqrt(e_in):.4e}  tail|k|>K = {np.sqrt(e_tk):.4e}  tail|m|>M = {np.sqrt(e_tm):.4e}  (Ns={Ns})")
print("   shells (in, tail):", {k: (f'{np.sqrt(v[0]):.2e}', f'{np.sqrt(v[1]):.2e}') for k, v in shells.items()})
