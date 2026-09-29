"""b8_dtn_ab.py -- 146 Sec.4: symbol vs exact row-B DtN on the k = 0 Fix(S) block about the pol_k16 time mean (FLOAT diagnostic).
  GAL_DTN=symbol python3 b8_dtn_ab.py X.npz SIZE      (and again with GAL_DTN=exact; one mode per process: gal_bc freezes it)
SIZE e.g. 4,6,352,1 (M >= 350 so the exact DtN resolves the trace; small radial so the dense SVD fits the sandbox).
Reports sigma_min, sigma_2, sigma_3 of L0 and of the drag-bordered M_D, s_D (float), ||L0^-1||_inf (float)."""
import sys, os, json, time
here = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, here); sys.path.insert(0, os.path.join(here, 'gal'))
import numpy as np
import gal_core as gc, gal_bc as bc, gal_newton as gn, b8_block as BB
xf, dst = sys.argv[1], sys.argv[2]
z = np.load(xf, allow_pickle=True); meta = json.loads(str(z['meta']))
src = ','.join(str(meta['size'][k]) for k in ('elems', 'p', 'M', 'K')); gc.set_re(float(meta.get('Re', 65.0)))
t0 = time.time()
x = gn.prolong_gal(np.asarray(z['x'], float), src, dst)
core = gc._core_for(dst); c, Om = gc.unpack_x(x, dst); M, nj = core.M, core.n; nm = 2*M + 1
mode = bc.resolve_dtn(M)
if mode == 'exact': bc.set_dtn_anchor(bc.dtn_anchor(Om))
L0, _, _ = BB.packed_block(core, c, Om, 0, drag_border=False)
Uc, Vc = bc.bordered_k0(core); ti0 = int(np.asarray(core.basis.trace_idx)[0])
Up = np.zeros(M*nj); Vp = np.zeros(M*nj)
u = np.zeros(nm*nj, complex)
for mo in range(nm):
    if mo != M: u[mo*nj + ti0] = Uc[mo, ti0]
v = Vc.ravel()
for m in range(1, M + 1):                      # packed: Up = Im u[m>0]; Vp = Re(Q0^T v) = Re(i v_m - i v_-m)
    Up[(m - 1)*nj:m*nj] = u[(M + m)*nj:(M + m + 1)*nj].imag
    Vp[(m - 1)*nj:m*nj] = (1j*v[(M + m)*nj:(M + m + 1)*nj] - 1j*v[(M - m)*nj:(M - m + 1)*nj]).real
ta = time.time() - t0
# Ruiz equilibration (10 sweeps): S = Dr L0 Dc; the float SVD of L0 itself is below its rounding floor (u*sigma_max ~ 1e-3
# at M = 352), so only the equilibrated spectrum is reported as meaningful.  Dr, Dc powers of 2 (exact scaling).
Dr = np.ones(L0.shape[0]); Dc = np.ones(L0.shape[0]); S = L0.copy()
for _ in range(10):
    r = 2.0**np.round(-0.5*np.log2(np.abs(S).max(1))); cc = 2.0**np.round(-0.5*np.log2(np.abs(S).max(0)))
    S = r[:, None]*S*cc[None, :]; Dr *= r; Dc *= cc
svS = np.linalg.svd(S, compute_uv=False)
sv = np.linalg.svd(L0, compute_uv=False)
Md = np.block([[L0, Up[:, None]], [-Vp[None, :], np.ones((1, 1))]]); svM = np.linalg.svd(Md, compute_uv=False)
sD = 1 + Vp @ np.linalg.solve(L0, Up)
Li = np.abs(np.linalg.inv(L0)).sum(1).max()
print(json.dumps(dict(x=xf, size=dst, dtn=mode, Omega=Om, N=L0.shape[0], eq_sigma=[float(t) for t in svS[-3:][::-1]], eq_sigma_max=float(svS[0]),
                      eq_cond=float(svS[0]/svS[-1]), eq_isolation=float(svS[-2]/svS[-1]), raw_floor=float(2**-53*sv[0]), sigma_L0=[float(s) for s in sv[-3:][::-1]],
                      sigma_MD=[float(s) for s in svM[-3:][::-1]], isolation=float(sv[-2]/sv[-1]), sD_float=float(sD),
                      Linv_inf_float=float(Li), sigma_max=float(sv[0]), t_assemble=ta, t=time.time() - t0)), flush=True)
