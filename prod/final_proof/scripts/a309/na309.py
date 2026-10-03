"""309 (c): N_A^h -- the Galerkin proxy of N_A (306 sec.4), computed from an orbit checkpoint.

DEFINITION (k = 0, the "group-A" inverse in the Neumann-dual class N of 306 sec.4):
  J0      := dR_0/dc_0, the k = 0 diagonal block of the gal_core Jacobian at the orbit (gal_jac.block(core, c, Om, 0, 0):
             linearisation about the time mean c_0 + base, trace rows = gal_bc rows with the env GAL_BC_M0 convention,
             drag eliminated by the drag row), i.e. L_w at k = 0 on D_2 = {1 < r < R} with the r = R closure
             (B_w on D_2 only; chi_w == 0 beyond R, 306 T1-c).
  output  : ||grad u||_{L2(D2)},  K = per-m Gram of grad(grad^perp phi_j)  (u = grad^perp psi, all dofs incl. trace/flux).
  input   : interior-row data b_i = <rho, A phi_i> (Stokes pairing, BASIS_SPEC sec.3); edge rows carry 0 (transparency
            defects are booked separately, 306 sec.3).  For rho = div G:  |a^H b| <= ||G|| ||grad A phi_a||, so
            ||rho||_N >= ||b||_{W^-1},  W = per-m Gram of grad(A phi_i) over interior rows i.
  N_A^h   := sup_b ||grad J0^{-1} b|| / ||b||_{W^-1} = || K^{1/2} J0^{-1} P_int W^{1/2} ||_2     (=> ||grad u|| <= N_A^h ||rho||_N
            for rho in the discrete interior-row class).
  The FORCE column (F delta_*, 306 sec.4) is not included: add max(.., Phi_F)-type term (07) separately.
STATUS: N_A^h is a float Galerkin quantity (IND); the rigorous N_A needs an enclosure of J0^{-1} (certinv2-type) and the
  discretisation defect (Z1^c).  grad(A phi) is taken by a centred FD in r (h = 1e-6 r, inside elements) -- IND.
usage: python3 na309.py ORBIT_NPZ [--m0 DTN|0F] [--k 4]    (sets GAL_R / GAL_RE from the checkpoint meta BEFORE import)"""
import sys, os, json, argparse, time
import numpy as np
ap = argparse.ArgumentParser()
ap.add_argument('npz'); ap.add_argument('--m0', default=os.environ.get('GAL_BC_M0', 'DTN'))
ap.add_argument('--k', type=int, default=3, help='number of singular values')
a = ap.parse_args()
z = np.load(a.npz, allow_pickle=True); meta = json.loads(str(z['meta'])); x = z['x']
os.environ['GAL_R'] = repr(float(meta.get('R', 100.0))); os.environ['GAL_RE'] = repr(float(meta.get('Re', 65.0)))
os.environ['GAL_BC_M0'] = a.m0
if meta.get('dtn_anchor') is not None: os.environ['GAL_DTN_ANCHOR'] = repr(float(meta['dtn_anchor']))
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '..', 'gal'))
import gal_core as gc, gal_jac as gj, gal_bc as gb
import scipy.sparse.linalg as sla, scipy.linalg as la
t0 = time.time()
size = meta['size']['spec'] if isinstance(meta.get('size'), dict) else meta['size']
core = gc._core_for(size); c, Om = gc.unpack_x(x, size)
b, M, n = core.basis, core.M, core.n
print(f"[na309] {a.npz}: size {size} R={core.R:g} Re={2/core.nu:g} Om={Om:.8f} GAL_BC_M0={gb.m0_edge()} "
      f"(checkpoint meta records no BC convention: {'GAL_BC_M0' not in meta}) dtn={gb.resolve_dtn(M)}", flush=True)
J0 = gj.block(core, c, Om, 0, 0).tocsc()
nm = 2 * M + 1; Nt = nm * n
ti = b.trace_idx
edge = np.zeros(Nt, bool)
for im, m in enumerate(core.mv.astype(int)):
    edge[im * n + ti[1]] = True                  # q = 1 row: row B (m != 0) / swirl edge (m = 0)
    if m != 0: edge[im * n + ti[0]] = True       # q = 0 row: row A (m != 0); m = 0 q = 0 is the flux Stokes row (kept)
r, w = b.quad(core.npts)
P = [b.eval(r, d) for d in range(3)]
W2 = 2 * np.pi * w * r
def gramK(m):
    ur = 1j * m * P[0] / r[:, None]; ut = -P[1]
    dur = 1j * m * (P[1] / r[:, None] - P[0] / r[:, None] ** 2); dut = -P[2]
    a1 = (1j * m * ur - ut) / r[:, None]; a2 = (1j * m * ut + ur) / r[:, None]
    return sum((f.conj().T * W2) @ f for f in (dur, dut, a1, a2))
_h = 1e-6 * r
_TF = (core.test_fields(r + _h), core.test_fields(r - _h), core.test_fields(r))
def gramW(im, m, rows):
    h = _h
    (Arp, Atp), (Arm, Atm), (Ar, At) = _TF
    Ar, At = Ar[im][:, rows], At[im][:, rows]
    dAr = ((Arp - Arm)[im][:, rows]) / (2 * h[:, None]); dAt = ((Atp - Atm)[im][:, rows]) / (2 * h[:, None])
    a1 = (1j * m * Ar - At) / r[:, None]; a2 = (1j * m * At + Ar) / r[:, None]
    return sum((f.conj().T * W2) @ f for f in (dAr, dAt, a1, a2))
LK, LW, IW = [], [], []
minK, minW = np.inf, np.inf
for im, m in enumerate(core.mv.astype(int)):
    K = gramK(m); K = (K + K.conj().T) / 2
    ek = la.eigvalsh(K)[0]; minK = min(minK, ek / la.eigvalsh(K)[-1])
    LK.append(la.cholesky(K, lower=True))
    rows = np.where(~edge[im * n:(im + 1) * n])[0]
    Wm = gramW(im, m, rows); Wm = (Wm + Wm.conj().T) / 2
    ev = la.eigvalsh(Wm); minW = min(minW, ev[0] / ev[-1])
    LW.append(la.cholesky(Wm + 1e-14 * ev[-1] * np.eye(len(rows)), lower=True)); IW.append(rows)
print(f"[na309] Grams built: min rel eig K {minK:.2e}, W {minW:.2e}   [{time.time()-t0:.1f}s]", flush=True)
lu = sla.splu(J0)
nin = sum(len(i) for i in IW)
def Wc(g):                       # g (nin) -> b (Nt), b = P_int W^{1/2} g
    bb = np.zeros(Nt, complex); s = 0
    for im in range(nm):
        k_ = len(IW[im]); bb[im * n + IW[im]] = LW[im] @ g[s:s + k_]; s += k_
    return bb
def WcH(bb):
    out = []; 
    for im in range(nm): out.append(LW[im].conj().T @ bb[im * n + IW[im]])
    return np.concatenate(out)
def KH(u):  return np.concatenate([LK[im].conj().T @ u[im * n:(im + 1) * n] for im in range(nm)])
def Kl(v):  return np.concatenate([LK[im] @ v[im * n:(im + 1) * n] for im in range(nm)])
T = sla.LinearOperator((Nt, nin), matvec=lambda g: KH(lu.solve(Wc(np.ravel(g)))),
                       rmatvec=lambda v: WcH(lu.solve(Kl(np.ravel(v)), trans='H')), dtype=complex)
s = sla.svds(T, k=min(a.k, nin - 2), return_singular_vectors=False, tol=1e-10)
s = np.sort(s)[::-1]
# sanity: plain L2-coefficient inverse norm
s0 = sla.svds(sla.LinearOperator((Nt, Nt), matvec=lambda v: lu.solve(np.ravel(v)), rmatvec=lambda v: lu.solve(np.ravel(v), trans='H'),
              dtype=complex), k=1, return_singular_vectors=False, tol=1e-8)[0]
print(f"[na309] N_A^h = {s[0]:.6e}   (next: {', '.join('%.4e' % v for v in s[1:])});  ||J0^-1||_2 (coeff) = {s0:.4e};"
      f"  1/nu = {core.nu**-1:.4f}  [{time.time()-t0:.1f}s]")
