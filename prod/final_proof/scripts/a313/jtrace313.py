"""313 (a): Jacobian consistency of the k = 0 edge rows (the rows GAL_DTN_K0=arb changes), at a small checkpoint.
Compares gal_jac.jac_action against a central FD of gal_core.residual ONLY on the k = 0 trace rows (q = 0, 1; all m),
for a random k = 0 direction and for random directions, and prints the k = 0 row-B residual (so the active row is visible).
usage: GAL_DTN_K0=arb|off GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN GAL_DTN_ANCHOR=0.472 python3 jtrace313.py CKPT SIZE"""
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


def k0rows(r):
    R = gf.unpack(np.asarray(r[:-1]).reshape(-1, n), K, M, -1)
    return np.concatenate([R[K, :, ti[0]].ravel(), R[K, :, ti[1]].ravel()])


F = lambda y: gc.residual(y, S)
R0 = F(x)
print("GAL_DTN_K0=%s  k0 mode %s  |R| %.4e   |k=0 trace rows of R| %.4e" % (os.environ.get("GAL_DTN_K0", "off"),
      gb.k0_dtn_mode(), np.linalg.norm(R0), np.linalg.norm(k0rows(R0))), flush=True)
rng = np.random.default_rng(1)
c, Om = gc.unpack_x(x, S)
nx = np.linalg.norm(x[:-1])
dirs = {}
dc = np.zeros_like(c)
dc[K] = rng.standard_normal(c[K].shape) + 1j * rng.standard_normal(c[K].shape)
dc = gf.make_real(dc) if hasattr(gf, "make_real") else dc
dirs["random k=0 field"] = np.asarray(gc.pack_x(dc, 0.0)).real
v = rng.standard_normal(x.size); v[-1] = 0
dirs["random field"] = v
for name, v in dirs.items():
    v = v / np.linalg.norm(v)
    Jv = k0rows(gj.jac_action(x, v, S))
    out = []
    for h in (1e-4, 1e-6):
        hh = h * max(nx, 1.0)
        fd = k0rows((F(x + hh * v) - F(x - hh * v)) / (2 * hh))
        out.append(np.linalg.norm(Jv - fd) / max(np.linalg.norm(fd), 1e-300))
    print("%-20s k=0 trace rows: rel err h=1e-4 %.2e  h=1e-6 %.2e   |J v|_k0rows %.4e" % (name, out[0], out[1],
          np.linalg.norm(Jv)), flush=True)
