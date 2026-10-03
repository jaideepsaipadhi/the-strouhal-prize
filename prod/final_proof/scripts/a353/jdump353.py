"""353: dense core Jacobian at a checkpoint (one DtN convention per process).  numpy float => IND.
usage: GAL_DTN_K0=off|arb GAL_DTN_KNZ=off|arb GAL_DTN_KNZ_OMEGA=.. GAL_R=300 GAL_RE=65 GAL_BC_M0=DTN GAL_DTN_CACHE=..
       python3 jdump353.py CKPT SIZE OUT.npy"""
import sys, os, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "gal"))
import gal_newton as gn, gal_core as gc, gal_jac as gj, gal_bc as gb
ck, S, out = sys.argv[1:4]
gn.set_re(float(os.environ.get("GAL_RE", "65")))
x, meta, arr = gn.load_checkpoint(ck, arrays=True)
gc.set_phase_ref(S, gc.unpack_x(arr.get("xref", x), S)[0])
N = x.size; J = np.empty((N, N)); t0 = time.time(); e = np.zeros(N)
for j in range(N):
    e[j] = 1.0; J[:, j] = gj.jac_action(x, e, S); e[j] = 0.0
    if j == 20: print("eta %.0fs" % ((time.time()-t0)/21*N), flush=True)
print("k0=%s knz=%s |R|=%.3e  %.0fs" % (gb.k0_dtn_mode(), gb.knz_dtn_mode(), np.linalg.norm(gc.residual(x, S)), time.time()-t0), flush=True)
np.save(out, J)
