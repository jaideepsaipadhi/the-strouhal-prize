"""326 (d): N_A^h on the Fix(S) subspace the NK map lives on, with a production-feasible assembly.

Same definition as a309/na309.py (306 sec.4 class N; K = per-m Gram of grad u, W = per-m Gram of grad(A phi_i) over interior
rows, edge rows carry 0), but:
  (1) J0 restricted to Fix(S) (b8_orbit's packing: c[0,m] = i y_m, c[0,-m] = -i y_m, m = 1..M; rows = Im of outputs m >= 1),
      assembled by b8_block.packed_block (drag eliminated = gal_jac.block(0,0), bit-checked by b8_block selftest).  na309's
      gal_jac.block allocates (2bm+1)(2M+1) n^2 complex = ~160 GB at 23,14,128 and cannot run at production size.
      Packed: y real, dim M n (35 456 at 23,14,128,8) -> dense LU, 10 GB, minutes.
  (2) Gram reduction for c = i y (+-m):  ||grad u||^2 = sum_{m>=1} y_m^T (2 Re K_m) y_m;  data b_m = i beta_m, b_{-m} = -i beta_m
      (Fix(S) residual parity):  ||b||_{W^-1}^2 = sum_{m>=1} beta_m^T (2 Re W_m^{-1}) beta_m.
  (3) the BC / DtN convention is taken FROM THE CHECKPOINT META and the process env must agree (refuses otherwise).
  N_A^h,S := || (2ReK)^{1/2} Lp^{-1} P_int (2 Re W^{-1})^{-1/2} ||_2.  Also reports the top singular vector's per-m weight.
usage: python3 na326.py ORBIT.npz [--k 4] [--full-check]   (--full-check: also na309's full-coordinate value, small sizes only)"""
import sys, os, json, argparse, time
import numpy as np
ap = argparse.ArgumentParser()
ap.add_argument('npz'); ap.add_argument('--k', type=int, default=4)
ap.add_argument('--full-check', dest='full', action='store_true')
a = ap.parse_args()
z = np.load(a.npz, allow_pickle=True); meta = json.loads(str(z['meta'])); x = z['x']
os.environ['GAL_R'] = repr(float(meta.get('R', 100.0))); os.environ['GAL_RE'] = repr(float(meta.get('Re', 65.0)))
for key, env in (('bc_m0', 'GAL_BC_M0'), ('dtn_k0', 'GAL_DTN_K0'), ('dtn_knz', 'GAL_DTN_KNZ')):
    if meta.get(key) is not None:
        if os.environ.get(env) not in (None, '', str(meta[key])):
            sys.exit("na326: env %s=%s but checkpoint meta %s=%s -- refusing (309 sec.1.4)" % (env, os.environ[env], key, meta[key]))
        os.environ[env] = str(meta[key])
    else:
        print("[na326] WARNING: checkpoint meta has no %s; using env %s=%s" % (key, env, os.environ.get(env, '(default)')), flush=True)
if meta.get('dtn_knz') == 'arb':
    os.environ['GAL_DTN_KNZ_OMEGA'] = meta['dtn_knz_omega_hex']
if meta.get('dtn_anchor') is not None: os.environ['GAL_DTN_ANCHOR'] = repr(float(meta['dtn_anchor']))
os.environ.setdefault('B8_DENSE_MAX', '60000')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'gal')); sys.path.insert(0, os.path.join(HERE, '..'))
import gal_core as gc, gal_bc as gb
import b8_block as BB
import scipy.linalg as la, scipy.sparse.linalg as sla
t0 = time.time()
size = meta['size']['spec'] if isinstance(meta.get('size'), dict) else meta['size']
core = gc._core_for(size); c, Om = gc.unpack_x(x, size)
gc.set_phase_ref(size, c)
b, M, n = core.basis, core.M, core.n
print(f"[na326] {a.npz}: size {size} R={core.R:g} Om={Om:.10f} bc_m0={gb.m0_edge()} dtn_k0={gb.k0_dtn_mode()} "
      f"dtn_knz={gb.knz_dtn_mode()} rowB(k!=0)={gb.resolve_dtn(M)}", flush=True)
Lp, _, ex = BB.packed_block(core, c, Om, 0, drag_border=True)
Lp = Lp.toarray() if hasattr(Lp, 'toarray') else np.asarray(Lp)
N = Lp.shape[0]
print(f"[na326] packed J0 (Fix(S)) n = {N} dense={ex['dense']}  [{time.time()-t0:.1f}s]", flush=True)
ti = b.trace_idx
edge_loc = np.zeros(n, bool); edge_loc[ti[0]] = True; edge_loc[ti[1]] = True
r, w = b.quad(core.npts)
P = [b.eval(r, d) for d in range(3)]
W2 = 2 * np.pi * w * r
_h = 1e-6 * r
_TF = (core.test_fields(r + _h), core.test_fields(r - _h), core.test_fields(r))
mv = core.mv.astype(int)
def gramK(m):
    ur = 1j * m * P[0] / r[:, None]; ut = -P[1]
    dur = 1j * m * (P[1] / r[:, None] - P[0] / r[:, None] ** 2); dut = -P[2]
    a1 = (1j * m * ur - ut) / r[:, None]; a2 = (1j * m * ut + ur) / r[:, None]
    return sum((f.conj().T * W2) @ f for f in (dur, dut, a1, a2))
def gramW(im, m, rows):
    (Arp, Atp), (Arm, Atm), (Ar, At) = _TF
    Ar, At = Ar[im][:, rows], At[im][:, rows]
    dAr = ((Arp - Arm)[im][:, rows]) / (2 * _h[:, None]); dAt = ((Atp - Atm)[im][:, rows]) / (2 * _h[:, None])
    a1 = (1j * m * Ar - At) / r[:, None]; a2 = (1j * m * At + Ar) / r[:, None]
    return sum((f.conj().T * W2) @ f for f in (dAr, dAt, a1, a2))
rows = np.where(~edge_loc)[0]
UK, LW = [], []
for m in range(1, M + 1):
    im = M + m
    K = gramK(m); K = (K + K.conj().T) / 2
    UK.append(la.cholesky(2 * K.real, lower=False))                       # (2 Re K)^{1/2}, upper
    Wm = gramW(im, m, rows); Wm = (Wm + Wm.conj().T) / 2
    ev = la.eigvalsh(Wm)
    Ainv = 2 * la.inv(Wm + 1e-14 * ev[-1] * np.eye(len(rows))).real      # 2 Re W^{-1}
    Ainv = (Ainv + Ainv.T) / 2
    LW.append(la.cholesky(la.inv(Ainv), lower=True))                      # (2 Re W^{-1})^{-1/2}
print(f"[na326] Grams built  [{time.time()-t0:.1f}s]", flush=True)
lu = la.lu_factor(Lp, overwrite_a=True, check_finite=False)
del Lp
nr = len(rows)
def inj(g):
    bb = np.zeros(N)
    for i in range(M):
        bb[i * n + rows] = LW[i] @ g[i * nr:(i + 1) * nr]
    return bb
def injT(bb):
    return np.concatenate([LW[i].T @ bb[i * n + rows] for i in range(M)])
def Kh(y):  return np.concatenate([UK[i] @ y[i * n:(i + 1) * n] for i in range(M)])
def KhT(v): return np.concatenate([UK[i].T @ v[i * n:(i + 1) * n] for i in range(M)])
T = sla.LinearOperator((N, M * nr), matvec=lambda g: Kh(la.lu_solve(lu, inj(np.ravel(g)), check_finite=False)),
                       rmatvec=lambda v: injT(la.lu_solve(lu, KhT(np.ravel(v)), trans=1, check_finite=False)), dtype=float)
U, s, Vt = sla.svds(T, k=a.k, tol=1e-10)
o = np.argsort(s)[::-1]; s = s[o]; U = U[:, o]
wm = np.array([np.linalg.norm(U[i * n:(i + 1) * n, 0]) ** 2 for i in range(M)])
top = np.argsort(wm)[::-1][:5] + 1
print(f"[na326] N_A^h,S = {s[0]:.6e}   (next: {', '.join('%.4e' % v for v in s[1:])});  1/nu = {core.nu**-1:.4f}  [{time.time()-t0:.1f}s]")
print(f"[na326] top singular vector: energy share by m (largest): " + ", ".join("m=%d %.3f" % (m, wm[m - 1]) for m in top), flush=True)
