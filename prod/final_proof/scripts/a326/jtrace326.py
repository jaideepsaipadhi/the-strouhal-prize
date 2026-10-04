"""326 (a): Jacobian consistency of the k != 0 edge rows (the rows GAL_DTN_KNZ=arb changes), at a small checkpoint.
jac_action vs central FD of gal_core.residual on the trace rows (q = 0, 1; all m) of each harmonic slot k != 0, for a
random field and for the Omega direction (the Taylor row's Omega-column).  Prints the k != 0 trace-row residual.
usage: GAL_DTN_K0=arb GAL_DTN_KNZ=arb|off GAL_DTN_KNZ_OMEGA=.. GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN python3 jtrace326.py CKPT SIZE"""
import sys, os
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "gal"))
import gal_newton as gn, gal_core as gc, gal_jac as gj, gal_fourier as gf, gal_bc as gb
ck, S = sys.argv[1], sys.argv[2]
gn.set_re(float(os.environ.get("GAL_RE", "65")))
x, meta, arr = gn.load_checkpoint(ck, arrays=True)
gc.set_phase_ref(S, gc.unpack_x(arr.get("xref", x), S)[0])
C = gc._core_for(S)
K, M, n = C.K, C.M, C.n
ti = C.basis.trace_idx
def knzrows(r):
    R = gf.unpack(np.asarray(r[:-1]).reshape(-1, n), K, M, -1)
    return np.concatenate([np.concatenate([R[K + k, :, ti[0]].ravel(), R[K + k, :, ti[1]].ravel()]) for k in range(-K, K + 1) if k])
F = lambda y: gc.residual(y, S)
R0 = F(x)
print("GAL_DTN_KNZ=%s  |R| %.4e   |k!=0 trace rows of R| %.4e" % (gb.knz_dtn_mode(), np.linalg.norm(R0), np.linalg.norm(knzrows(R0))), flush=True)
rng = np.random.default_rng(1)
nx = np.linalg.norm(x[:-1])
v = rng.standard_normal(x.size); v[-1] = 0
vo = np.zeros(x.size); vo[-1] = 1.0
for name, v in (("random field", v), ("Omega", vo)):
    v = v / np.linalg.norm(v)
    Jv = knzrows(gj.jac_action(x, v, S))
    out = []
    for h in (1e-4, 1e-6):
        hh = h * max(nx, 1.0)
        fd = knzrows((F(x + hh * v) - F(x - hh * v)) / (2 * hh))
        out.append(np.linalg.norm(Jv - fd) / max(np.linalg.norm(fd), 1e-300))
    print("%-14s k!=0 trace rows: rel err h=1e-4 %.2e  h=1e-6 %.2e   |J v|_rows %.6e" % (name, out[0], out[1], np.linalg.norm(Jv)), flush=True)
