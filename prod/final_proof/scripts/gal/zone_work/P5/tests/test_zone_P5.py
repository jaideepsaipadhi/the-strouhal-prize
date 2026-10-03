"""P5 tests (ZONE_SPEC v93 sec.11 item 4): gal_jac zone apply + compact blocks.
  python3 zone_work/P5/tests/test_zone_P5.py
Off: P5 gal_jac == live gal_jac bit-for-bit (jac_action, block); compact blocks == dense-block slices.
On: MOCK ZoneLayout (P1 stub per sec.2/sec.9) attached to a small Core: J v vs central FD of the zone residual
(dense residual restricted to act) <= 1e-8, k = 0, 1, K and the band crossing M_in; compact blocks vs jac_array."""
import sys, os, importlib.util
HERE = os.path.dirname(os.path.abspath(__file__))
P5 = os.path.dirname(HERE); GAL = os.path.dirname(os.path.dirname(P5))
sys.path.insert(0, GAL)
import numpy as np
import gal_fourier as gf, gal_core as gc
import gal_jac as LIVE
_s = importlib.util.spec_from_file_location("gal_jac_P5", os.path.join(P5, "gal_jac.py"))
J = importlib.util.module_from_spec(_s); _s.loader.exec_module(J)

SIZE = "4,6,4,2"            # E, p, M_out, K


class MockZone:
    """Stub of gal_zone.ZoneLayout: act per ZONE_SPEC sec.2 (support from sampling), packed order per sec.2."""
    def __init__(self, C, i_d, M_in):
        b = C.basis; self.K, self.M, self.n = C.K, C.M, C.n
        r_d = b.nodes[i_d]; self.M_in = M_in
        rr = np.linspace(b.nodes[0], b.nodes[-1], 4001)
        V = np.abs(b.eval(rr, 0)) + np.abs(b.eval(rr, 1)) + np.abs(b.eval(rr, 2))
        inner = np.any(V[rr < r_d - 1e-9] > 1e-13, axis=0)
        out = ~inner
        self.out_idx = np.nonzero(out)[0]; self.n_out = len(self.out_idx)
        mv = gf.mvec(C.M)
        self.act = np.array([np.ones(C.n, bool) if abs(m) <= M_in else out for m in mv])
        P = gf.pack(np.zeros((2 * C.K + 1, 2 * C.M + 1, C.n), complex), -1).shape   # (rows, n)
        keep = np.zeros(P, bool)
        for row in range(P[0]):
            for j in range(P[1]):
                e = np.zeros(P); e[row, j] = 1
                cu = gf.unpack(e, C.K, C.M, -1)
                keep[row, j] = not np.any(cu[:, ~self.act] != 0)
        self.keep = keep; self.P = P; self.x_len = int(keep.sum()) + 1

    def pack(self, c):
        return np.asarray(gf.pack(c, -1))[self.keep]

    def unpack(self, v):
        e = np.zeros(self.P); e[self.keep] = np.asarray(v).real
        return gf.unpack(e, self.K, self.M, -1) * self.act[None]


def rand_c(C, rng, amp=0.3):
    sh = (2 * C.K + 1, 2 * C.M + 1, C.n)
    dec = np.exp(-0.5 * np.abs(gf.kvec(C.K)))[:, None, None] * np.exp(-0.3 * np.abs(gf.mvec(C.M)))[None, :, None]
    return gf.P_S(gf.make_real(amp * dec * (rng.standard_normal(sh) + 1j * rng.standard_normal(sh))))


def test_off_identical():
    rng = np.random.default_rng(0)
    C = gc._core_for(SIZE); assert getattr(C, "zone", None) is None
    c = rand_c(C, rng); x = gc.pack_x(c, 0.83); v = gc.pack_x(rand_c(C, rng), -0.4)
    assert np.array_equal(J.jac_action(x, v, SIZE), LIVE.jac_action(x, v, SIZE))
    for k, kp in ((1, 1), (2, 1), (0, 0)):
        Bd = J.block(C, c, 0.83, k, kp, bm=1); Bl = LIVE.block(C, c, 0.83, k, kp, bm=1)
        assert (Bd != Bl).nnz == 0
        cp = J.block(C, c, 0.83, k, kp, bm=1, compact=True)
        D = Bd.toarray(); n, M = C.n, C.M; mx = 0
        for (m, dm), B in cp.items():
            ref = D[(m + M) * n:(m + M + 1) * n, (m + dm + M) * n:(m + dm + M + 1) * n]
            mx = max(mx, np.abs(B - ref).max())
        assert mx <= 1e-12 * np.abs(D).max(), mx
    print("off: bit-identical; compact == dense slices")


def zone_setup(seed=1):
    rng = np.random.default_rng(seed)
    gc.reset_state()
    C = gc._core_for(SIZE)
    Z = MockZone(C, 2, 2)                        # r_d = node 2 (2 elements per zone), M_in = 2 < M_out = 4
    C.zone = Z
    c = rand_c(C, rng) * Z.act[None]
    return C, Z, c, rng


def zres(C, Z, c, Om):
    return Z.pack(C.residual(c * Z.act[None], Om) * Z.act[None])


def test_on_fd():
    C, Z, c, rng = zone_setup()
    try:
        Om = 0.83
        x = np.concatenate([Z.pack(c), [Om]])
        orig = gc._core_for
        gc._core_for = lambda s, _o=orig: C if s == SIZE else _o(s)
        gc_unpack = gc.unpack_x
        gc.unpack_x = lambda xx, s, _u=gc_unpack: (Z.unpack(xx[:-1]), float(xx[-1])) if s == SIZE else _u(xx, s)
        try:
            def F(y): return zres(C, Z, Z.unpack(y[:-1]), float(y[-1]))
            mv = gf.mvec(C.M)
            dirs = {}
            for k in (0, 1, C.K):
                d = np.zeros_like(c); d[C.K + k] = rng.standard_normal(d[0].shape) + 1j * rng.standard_normal(d[0].shape)
                dirs[f"k={k}"] = gf.P_S(gf.make_real(d))
            d = np.zeros_like(c); band = np.abs(mv) >= Z.M_in   # modes on both sides of M_in
            d[:, band] = rng.standard_normal(d[:, band].shape) + 1j * rng.standard_normal(d[:, band].shape)
            dirs["band M_in"] = gf.P_S(gf.make_real(d))
            dirs["all"] = rand_c(C, rng)
            worst = 0
            for nm_, d in dirs.items():
                v = np.concatenate([Z.pack(d), [0.0 if nm_ != "all" else -0.3]])
                Jv = J.jac_action(x, v, SIZE)[:-1]
                for h in (1e-2, 1e-4):
                    fd = (F(x + h * v) - F(x - h * v)) / (2 * h)
                    e = np.linalg.norm(Jv - fd) / np.linalg.norm(fd)
                    worst = max(worst, e)
                    print(f"zone FD {nm_:10s} h={h:g}: rel err {e:.1e}")
                    assert e <= 1e-8
            # inactive outputs are zero
            dc = Z.unpack(v[:-1]); R = J.jac_array(C, c, Om, dc, 0.0)
            assert np.all(R[:, ~Z.act] == 0)
        finally:
            gc._core_for = orig; gc.unpack_x = gc_unpack
    finally:
        C.zone = None; gc.reset_state()


def test_on_compact():
    C, Z, c, rng = zone_setup(3)
    try:
        Om = 0.83; M, n = C.M, C.n
        cm = J.time_mean_c(c)
        for k, kp in ((0, 0), (1, 1), (C.K, C.K), (2, 1)):
            cp = J.block(C, c, Om, k, kp, bm=1, compact=True)
            for (m, dm), B in cp.items():
                assert B.shape == (int(Z.act[m + M].sum()), int(Z.act[m + dm + M].sum()))
            d = np.zeros_like(c)
            d[C.K + kp] = (rng.standard_normal((2 * M + 1, n)) + 1j * rng.standard_normal((2 * M + 1, n))) * Z.act
            base = cm if k == kp else c
            ref = J.jac_array(C, c if k != kp else cm, Om, d, 0.0, real=False)[C.K + k] if k == kp else None
            A = J.compact_to_csc(C, cp)
            vin = np.concatenate([d[C.K + kp][i][Z.act[i]] for i in range(2 * M + 1)])
            got = A @ vin
            Bd = J.block(C, c, Om, k, kp, bm=1)        # dense reference (small), restricted
            full = (Bd @ d[C.K + kp].ravel()).reshape(2 * M + 1, n)
            refc = np.concatenate([full[i][Z.act[i]] for i in range(2 * M + 1)])
            e = np.abs(got - refc).max() / np.abs(refc).max()
            print(f"compact block ({k},{kp}) vs dense restricted: {e:.1e}")
            assert e < 1e-12
            if ref is not None:
                refz = np.concatenate([ref[i][Z.act[i]] for i in range(2 * M + 1)])
                Bf = J.block(C, c, Om, k, kp, bm=None, compact=True)
                e2 = np.abs(J.compact_to_csc(C, Bf) @ vin - refz).max() / np.abs(refz).max()
                print(f"compact full-band block k={k} vs jac_array (time mean): {e2:.1e}"); assert e2 < 1e-12
    finally:
        C.zone = None; gc.reset_state()


if __name__ == "__main__":
    test_off_identical(); test_on_fd(); test_on_compact(); print("ALL P5 OK")
