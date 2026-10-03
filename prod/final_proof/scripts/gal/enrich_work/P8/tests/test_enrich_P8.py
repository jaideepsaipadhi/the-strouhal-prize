"""P8 tests (ENRICH_SPEC v90): prolong_gal / radial_transfer / check_enrich_meta / seed Projector.
P1 (enriched RadialBasis) and P3 (X token in parse_size) are STUBBED here per spec API."""
import os, sys, types, importlib
import numpy as np, pytest
from math import comb
HERE = os.path.dirname(os.path.abspath(__file__))
P8 = os.path.dirname(HERE); GAL = os.path.dirname(os.path.dirname(P8))
sys.path[:0] = [P8, GAL]
import gal_basis, gal_fourier as gf
import gal_newton as gn
import gal_seed_spec as gss
assert gn.__file__.startswith(P8) and gss.__file__.startswith(P8)


class EnrStub:
    """P1 stub: wraps a poly RadialBasis; W_{k,e,n} = exp(i kap_k (r-a_e)) * bubble_n (spec sec. 2)."""
    def __init__(self, pb, r_e, kap1, minw=1.0):
        self.pb, self.kap1 = pb, complex(kap1)
        for a in ("nodes", "p", "elems", "deg", "vertex_idx", "bubble_idx"):
            setattr(self, a, getattr(pb, a))
        self.n_poly = pb.n
        self.enrich_idx, self.enr_elems, j = {}, [], pb.n
        E = len(pb.elems)
        for e, (a, b) in enumerate(pb.elems):
            if a >= r_e and (b - a) * self.kap1.real / (2 * np.pi) >= minw and e != E - 1 and pb.p[e] >= 6:
                self.enr_elems.append(e)
                for n in range(pb.p[e] - 5):
                    self.enrich_idx[(e, n)] = j; j += 1
        self.n, self.n_enr = j, j - pb.n
        self.enr_slice = slice(pb.n, j)
        self.enrich = ("X", r_e, kap1)

    def kap(self, k): return k * self.kap1

    def quad(self, npts=None):
        return self.pb.quad(None if npts is None else npts + 8)

    def eval(self, r, d=0, k=None):
        r = np.asarray(r, float)
        out = np.zeros((r.size, self.n), complex)
        out[:, :self.n_poly] = self.pb.eval(r, d)
        if k is None or k == 0:
            return out
        if k < 0:
            return np.conj(self.eval(r, d, -k))
        kp = self.kap(k)
        P = [self.pb.eval(r, q) for q in range(d + 1)]
        for (e, n), j in self.enrich_idx.items():
            a = self.elems[e][0]
            jb = self.bubble_idx[(e, n)]
            ex = np.exp(1j * kp * (r - a))
            out[:, j] = sum(comb(d, q) * (1j * kp) ** (d - q) * P[q][:, jb] for q in range(d + 1)) * ex
        return out


def poly(E=6, p=8, R=60.0):
    return gal_basis.RadialBasis(gal_basis.uniform_geometric(E, R), p)


def test_poly_to_enriched_exact_embedding_roundtrip():
    pb = poly(); eb = EnrStub(pb, 10.0, 0.42)
    assert eb.n_enr > 0
    T = gn.radial_transfer(pb, eb)
    assert np.isrealobj(T) and np.all(T[eb.enr_slice] == 0)
    c = np.random.default_rng(0).standard_normal((3, pb.n))
    ce = c @ T.T
    r = np.linspace(1, 60, 777)
    for k in (0, 1, -2):
        for d in range(3):
            assert np.max(np.abs(eb.eval(r, d, k) @ ce.T - pb.eval(r, d) @ c.T)) == 0.0
    back = gn.radial_transfer(eb, pb, k=1)               # enriched -> poly on zero enr coeffs is exact
    assert np.max(np.abs(ce @ back.T - c)) < 1e-9


def test_enriched_projection_accuracy_and_conj():
    pb1, pb2 = poly(6, 10), poly(6, 12)
    b1, b2 = EnrStub(pb1, 10.0, 0.42), EnrStub(pb2, 20.0, 0.42)   # different r_e
    rng = np.random.default_rng(1)
    c1 = np.zeros(b1.n, complex); c1[:pb1.n] = rng.standard_normal(pb1.n) * 0.1
    c1[b1.enr_slice] = rng.standard_normal(b1.n_enr) + 1j * rng.standard_normal(b1.n_enr)
    for k in (1, 2):
        T = gn.radial_transfer(b1, b2, k=k)
        err = gn.transfer_error(b1, b2, c1, T, k)
        assert np.isfinite(err)
        Tm = gn.radial_transfer(b1, b2, k=-k)
        assert np.allclose(Tm, np.conj(T), atol=1e-10)
    # smooth seed (wave * envelope fitted into the poly part) -> projection error tiny
    rq, wq = b1.quad()
    f = np.exp(-((rq - 30) / 15) ** 2)
    cs = np.zeros(b1.n, complex); cs[:pb1.n] = np.linalg.lstsq(pb1.eval(rq), f, rcond=None)[0]
    T = gn.radial_transfer(b1, b2, k=1)
    assert gn.transfer_error(b1, b2, cs, T, 1) <= 1e-8
    T0 = gn.radial_transfer(b1, b2, k=0)
    assert np.all(T0[b2.enr_slice] == 0)


def test_prolong_gal_poly_to_enriched_identical_fields(monkeypatch):
    import gal_core as gc
    pb = poly(6, 8); eb = EnrStub(pb, 10.0, 0.42); K, M = 2, 2
    assert eb.n_enr > 0
    cores = {"P": types.SimpleNamespace(basis=pb, K=K, M=M, n=pb.n),
             "X": types.SimpleNamespace(basis=eb, K=K, M=M, n=eb.n)}
    monkeypatch.setattr(gc, "size_str", lambda s: s)
    monkeypatch.setattr(gc, "_core_for", lambda s: cores[s])
    rng = np.random.default_rng(2)
    c = rng.standard_normal((2 * K + 1, 2 * M + 1, pb.n)) + 1j * rng.standard_normal((2 * K + 1, 2 * M + 1, pb.n))
    c = gf.P_S(gf.make_real(c), -1)
    x = gc.pack_x(c, 0.8).real
    y = gn.prolong_gal(x, "P", "X")
    assert len(y) == gf.fixS_dim(K, M, -1) * eb.n + 1 and y[-1] == x[-1]
    ce, _ = gc.unpack_x(y, "X")
    assert np.max(np.abs(ce[..., :pb.n] - c)) < 1e-14 and np.all(ce[..., eb.enr_slice] == 0)
    z = gn.prolong_gal(y, "X", "P")                      # round trip
    assert np.max(np.abs(z - x)) < 1e-9
    assert set(gn.LAST_TRANSFER) == set(range(K + 1))


def test_check_enrich_meta_refuses(monkeypatch):
    import gal_core as gc
    def ps(s):                                           # P3 stub: dict passthrough / '...,X..' token
        if isinstance(s, dict): return dict(s)
        t = [u for u in str(s).split(",") if u.startswith("X")]
        return {"enrich": (None if not t or t[0] == "X0" else t[0])}
    monkeypatch.setattr(gc, "parse_size", ps)
    gn.check_enrich_meta({"size": {"spec": "s", "enrich": "X100.0:0.42"}}, "10,8,2,2,X100.0:0.42")
    gn.check_enrich_meta({"size": {"spec": "s"}}, "10,8,2,2")
    gn.check_enrich_meta({}, "10,8,2,2,X0")
    with pytest.raises(ValueError):
        gn.check_enrich_meta({"size": {"spec": "s", "enrich": "X100.0:0.42"}}, "10,8,2,2,X100.0:0.43")
    with pytest.raises(ValueError):
        gn.check_enrich_meta({"size": {"spec": "s"}}, "10,8,2,2,X100.0:0.42")


def test_seed_projector_zeros_enrichment():
    pb = poly(6, 8); eb = EnrStub(pb, 10.0, 0.42)
    assert eb.n_enr > 0
    P = gss.Projector(eb)
    rq = P.rq
    F = np.exp(-rq / 20)[:, None]
    c, _, _ = P.solve(F)
    c0, _, _ = gss.Projector(pb).solve(F)
    assert np.all(c[eb.enr_slice] == 0) and np.max(np.abs(c[:pb.n, 0] - c0[:, 0])) < 1e-8
