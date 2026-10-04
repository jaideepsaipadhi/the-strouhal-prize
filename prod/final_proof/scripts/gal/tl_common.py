"""tl_common -- two-level defect correction (round v28 item 6): shared pieces.

Iteration (fine size F, Newton-polishable coarse size C, same radial basis, M_C < M_F, K_C <= K_F):
    r  = R_F(x)                                  (fine residual, gal_core.residual; the only fine-size op)
    x <- x - P J_C^{-1} Rst r                    (coarse correction; J_C = coarse Jacobian, frozen at Rst x0,
                                                  solved by gal_newton.gmres_defl + gal_pc 'oseen' PC at C)
    x <- x - S R_F(x)      (nu times)            (fine smoother on the complement; S = one of SMOOTHERS)
Rst = row truncation of the packed residual (Galerkin rows |m| <= M_C, |k| <= K_C are the SAME test functions at C;
      the closure rows are per-m); P = gal_newton.prolong_gal (zero pad; exact embedding). Omega/phase: coarse only.
Nothing in gal_*.py is edited.
"""
import os
import sys
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
if HERE not in sys.path:
    sys.path.insert(0, HERE)
import gal_core as gc          # noqa: E402
import gal_fourier as gf       # noqa: E402
import gal_newton as gn        # noqa: E402
import gal_jac as J            # noqa: E402


def restrict_res(r, F, C):
    """packed fine residual [pack(R),phase] -> coarse rows (truncation in k, m; phase row passed through)."""
    CF, CC = gc._core_for(F), gc._core_for(C)
    R = gf.unpack(np.asarray(r[:-1]).reshape(-1, CF.n), CF.K, CF.M, parity=-1)
    R = gf.resize(R, CC.K, CC.M)
    return np.concatenate([gf.pack(R, -1).real.ravel(), [r[-1]]])


def restrict_x(x, F, C):
    return gn.prolong_gal(x, F, C)


def prolong(dx, C, F):
    return gn.prolong_gal(dx, C, F)


def m_split(r, size, Mc):
    """(|rows with |m|<=Mc|, |rows |m|>Mc|, |phase|) of a packed residual (quadrature-free l2 on packed rows)."""
    Co = gc._core_for(size)
    R = gf.unpack(np.asarray(r[:-1]).reshape(-1, Co.n), Co.K, Co.M, parity=-1)
    m = np.abs(np.arange(-Co.M, Co.M + 1))
    lo = np.sqrt(np.sum(np.abs(R[:, m <= Mc]) ** 2) / 2)
    hi = np.sqrt(np.sum(np.abs(R[:, m > Mc]) ** 2) / 2)
    return lo, hi, abs(r[-1])


class CoarseSolver:
    """J_C^{-1} at a frozen coarse state (Newton-polishable level): GMRES(gal_pc oseen) to rtol."""

    def __init__(self, xC, C, rtol=1e-8):
        os.environ.setdefault("GAL_PC_MODE", "oseen")
        os.environ.setdefault("GAL_PC_BM", "1")
        self.C, self.xC, self.rtol = C, xC, rtol
        t = time.time()
        self.prob = gn.load_galerkin_problem(C, gmres_restart=300, defl_k=40)
        self.pc = self.prob.make_pc(xC)
        self.t_build = time.time() - t
        self.defl = gn.Deflation(40)
        self.its = []

    def solve(self, b):
        pc = self.pc
        P = pc.apply if hasattr(pc, "apply") else pc
        Aop = lambda v: self.prob.jac(self.xC, P(v))
        s, its, rel = gn.gmres_defl(Aop, b, self.rtol, restart=300, maxiter=1200, defl=self.defl)
        self.its.append(its)
        return P(s)


def load_root(path):
    d = np.load(path, allow_pickle=True)
    import json
    meta = json.loads(str(d["meta"]))
    return d["x"], meta, (d["xref"] if "xref" in d else None)
