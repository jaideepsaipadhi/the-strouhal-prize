"""P5 tests (ENRICH_SPEC v90 sec.5 item 8): gal_jac with radial wave enrichment.
  python3 enrich_work/P5/tests/test_enrich_P5.py
Off: P5 gal_jac == live gal_jac bit-for-bit.  On: uses a P1/P4 STUB (enriched basis per ENRICH_SPEC sec.2 and a
per-k Core) until the real P1/P4 land; Jacobian vs central FD of the residual (exact: R quadratic), k = 0,1,K,
incl. enrichment columns; k-blocks vs jac_array; k = 0 identity rows."""
import sys, os, importlib.util
from math import comb
HERE = os.path.dirname(os.path.abspath(__file__))
GAL = os.path.dirname(HERE); REF = os.path.join(GAL, "tests", "enrich_ref", "gal")  # v91
sys.path.insert(0, GAL)
import numpy as np
import gal_fourier as gf, gal_core as gc
import importlib.util as _iu
_ls = _iu.spec_from_file_location("gal_jac_ref", os.path.join(REF, "gal_jac.py")); LIVE = _iu.module_from_spec(_ls); _ls.loader.exec_module(LIVE)
from gal_basis import RadialBasis, uniform_geometric

_spec = importlib.util.spec_from_file_location("gal_jac_P5", os.path.join(GAL, "gal_jac.py"))
J = importlib.util.module_from_spec(_spec); _spec.loader.exec_module(J)


# ------------------------------------------------------------------ stubs (P1 basis, P4 Core)
class StubBasis:
    """Polynomial RadialBasis + enrichment slots W_{k,e,n} = exp(i kap_k (r-a_e)) B_n on chosen elements."""
    def __init__(self, E, p, kap, elems_enr):
        self.inner = RadialBasis(uniform_geometric(E), p)
        self.kap = kap                                 # {k: complex}, k >= 1
        self.n_poly = self.inner.n
        cols = []
        for e in elems_enr:
            bub = [j for j, c in self.inner._pieces[e] if isinstance(c, tuple) and c[0] == 'B']
            for nn, j in enumerate(bub):
                cols.append((e, nn, j))
        self.cols = cols
        self.n_enr = len(cols)
        self.n = self.n_poly + self.n_enr
        self.enr_slice = slice(self.n_poly, self.n)
        self.enrich_idx = {(e, nn): self.n_poly + i for i, (e, nn, _) in enumerate(cols)}
        self.enr_elems = sorted(set(elems_enr))

    def __getattr__(self, a):
        return getattr(self.inner, a)

    def eval(self, r, d=0, k=None):
        r = np.atleast_1d(np.asarray(r, float))
        base = self.inner.eval(r, d)
        out = np.zeros((len(r), self.n), complex)
        out[:, :self.n_poly] = base
        if k is None or k == 0:
            return out
        kk = abs(int(k)); kap = self.kap[kk]
        B = [self.inner.eval(r, i) for i in range(d + 1)]
        for i, (e, nn, j) in enumerate(self.cols):
            a = self.inner.elems[e][0]
            g = np.exp(1j * kap * (r - a))
            f = sum(comb(d, t) * B[d - t][:, j] * (1j * kap) ** t for t in range(d + 1))
            out[:, self.n_poly + i] = f * g
        return out if k > 0 else out.conj()

    def eval_all(self, r, d=0, K=None):
        return np.stack([self.eval(r, d, k) for k in range(K + 1)])


class StubCore(gc.Core):
    def fields(self, c, r):
        ps = [np.stack([c[i] @ self.basis.eval(r, d, int(k)).T for i, k in enumerate(gf.kvec(self.K))])
              for d in range(4)]
        return self._derive(ps, r)

    def test_fields(self, r, k=None):
        b = self.basis
        orig = b.eval
        b_eval = lambda rr, d: orig(rr, d, k)
        try:
            b.eval = b_eval
            return gc.Core.test_fields(self, r)
        finally:
            del b.eval

    def residual(self, c, Omega, f=None, fgrid=None, bc_rows=None):
        K, M, n = self.K, self.M, self.n
        R = np.zeros((2 * K + 1, 2 * M + 1, n), complex)
        for s in range(0, len(self.rq), self.chunk):
            r, w = self.rq[s:s + self.chunk], self.wq[s:s + self.chunk]
            Fr, Ft = self.momentum(c, Omega, r)
            W = (gc.TWO_PI * w * r)[None, None, :]
            for i, k in enumerate(gf.kvec(K)):
                Ar, At = self.test_fields(r, int(k))
                R[i] += np.einsum("mq,mqj->mj", Fr[i] * W[0], Ar.conj())
                R[i] += np.einsum("mq,mqj->mj", Ft[i] * W[0], At.conj())
        R[K][:, self.basis.enr_slice] = c[K][:, self.basis.enr_slice]
        use = self.use_bc_rows if bc_rows is None else bc_rows
        if use:                                  # mirrors live Core.residual
            hook = getattr(gc._bc, "boundary_rows", None) if gc._bc is not None else None
            self.Omega_current = Omega
            R = hook(self, c, R, Omega=Omega) if hook is not None else gc._standin_boundary_rows(self, c, R)
        return R


def stub_core(K=2, M=2, use_bc_rows=False):
    """v91: the REAL merged P1 basis (PU enrichment) and P4 Core (the stubs above are kept for reference only)."""
    kap = {1: -0.9 + 0.05j}
    for k in range(2, K + 1):
        kap[k] = k * kap[1]
    el = uniform_geometric(4)
    b = RadialBasis(el, 7, enrich=(el[1][0], kap, 0.05))
    assert len(b.enr_elems) >= 2 and b.enrich_vidx, (el, b.enr_elems)
    return gc.Core(b, K, M, use_bc_rows=use_bc_rows)


def rand_c(C, rng, amp=0.3):
    sh = (2 * C.K + 1, 2 * C.M + 1, C.n)
    dec = np.exp(-0.5 * np.abs(gf.kvec(C.K)))[:, None, None] * np.exp(-0.3 * np.abs(gf.mvec(C.M)))[None, :, None]
    return gf.P_S(gf.make_real(amp * dec * (rng.standard_normal(sh) + 1j * rng.standard_normal(sh))))


# ------------------------------------------------------------------ off: bit-identical to live
def test_off_identical():
    SIZE = "3,6,3,2"
    rng = np.random.default_rng(0)
    C = gc._core_for(SIZE)
    c, dc = rand_c(C, rng), rand_c(C, rng)
    gc.set_phase_ref(SIZE, rand_c(C, rng))
    x, v = gc.pack_x(c, 0.83), gc.pack_x(dc, -0.4)
    assert np.array_equal(J.jac_action(x, v, SIZE), LIVE.jac_action(x, v, SIZE))
    assert np.array_equal(J.jac_array(C, c, 0.83, dc, 0.0, real=False), LIVE.jac_array(C, c, 0.83, dc, 0.0, real=False))
    for a, b in zip(J.border(x, SIZE), LIVE.border(x, SIZE)):
        assert np.array_equal(a, b)
    for k, kp in ((0, 0), (1, 1), (1, 0), (2, 1)):
        assert (J.block(C, c, 0.83, k, kp) != LIVE.block(C, c, 0.83, k, kp)).nnz == 0
    print("off: jac_action / jac_array / border / blocks bit-identical to live")


# ------------------------------------------------------------------ on: FD, blocks, identity
def test_on_fd():
    for bcr in (False, True):
        C = stub_core(use_bc_rows=bcr)
        rng = np.random.default_rng(1)
        c, Om = rand_c(C, rng), 0.83
        sl, K = C.basis.enr_slice, C.K
        c[:, :, sl] *= 3.0                     # nonzero enrichment state
        c = gf.P_S(gf.make_real(c))
        R = lambda cc, O: C.residual(cc, O)
        dirs = {"all": rand_c(C, rng)}
        for k in (0, 1, K):
            d = np.zeros_like(c)
            d[K + k][:, sl] = rng.standard_normal((2 * C.M + 1, C.n_enr if hasattr(C, 'n_enr') else C.basis.n_enr)) \
                + 1j * rng.standard_normal((2 * C.M + 1, C.basis.n_enr))
            dirs[f"enr k={k}"] = gf.P_S(gf.make_real(d))
        for name, dc in dirs.items():
            for dOm in (0.0, -0.4):
                h = 1e-3
                fd = (R(c + h * dc, Om + h * dOm) - R(c - h * dc, Om - h * dOm)) / (2 * h)
                Jv = J.jac_array(C, c, Om, dc, dOm)
                e = np.linalg.norm(fd - Jv) / max(np.linalg.norm(Jv), 1e-300)
                print(f"on bc_rows={bcr} {name:9s} dOm={dOm:+.1f}: rel err {e:.1e}  |Jv| {np.linalg.norm(Jv):.2e}")
                assert e < 1e-8 and np.linalg.norm(Jv) > 0
        # k = 0 identity rows
        dc = dirs["enr k=0"]
        Jv = J.jac_array(C, c, Om, dc, 0.0)
        assert np.array_equal(Jv[K][:, sl], dc[K][:, sl])
        # enrichment changes things: a poly-only Jacobian would miss enr columns of k=1
        assert np.linalg.norm(J.jac_array(C, c, Om, dirs["enr k=1"], 0.0)) > 1e-6


def test_on_blocks():
    C = stub_core(use_bc_rows=False)
    rng = np.random.default_rng(5)
    c, Om = rand_c(C, rng), 0.83
    nm, n, K = 2 * C.M + 1, C.n, C.K
    cm = J.time_mean_c(c)
    blocks = J.time_mean_blocks(C, c, Om)
    for k in range(K + 1):
        d = np.zeros_like(c)
        d[K + k] = rng.standard_normal((nm, n)) + 1j * rng.standard_normal((nm, n))
        ref = J.jac_array(C, cm, Om, d, 0.0, real=False)
        got = (blocks[k] @ d[K + k].ravel()).reshape(nm, n)
        e = np.abs(got - ref[K + k]).max() / np.abs(ref[K + k]).max()
        print(f"on time-mean block k={k}: rel err {e:.1e}")
        assert e < 1e-12
    st = J.State(core=C, c=c, Omega=Om)
    vv = rng.standard_normal(st.nk * nm * n + 1) + 1j * rng.standard_normal(st.nk * nm * n + 1)
    y = J.jac_action(st, vv)
    vk = vv[:-1].reshape(st.nk, nm * n)
    b, _ = J.border(st)
    y2 = np.concatenate([sum(J.coupling_block(st, k, kp) @ vk[kp] for kp in range(st.nk)) for k in range(st.nk)])
    e = np.linalg.norm(y[:-1] - (y2 + b * vv[-1])) / np.linalg.norm(y2)
    print(f"on coupling blocks = state action: {e:.1e}"); assert e < 1e-12


if __name__ == "__main__":
    test_off_identical(); test_on_fd(); test_on_blocks(); print("P5 OK")
