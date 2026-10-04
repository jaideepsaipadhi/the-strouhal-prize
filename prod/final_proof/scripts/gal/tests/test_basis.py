"""Tests for gal_basis.RadialBasis.  Run: python3 scripts/gal/tests/test_basis.py (or pytest)."""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from gal_basis import RadialBasis, uniform_geometric, DOC80_M

ELEMS = uniform_geometric(10, 100.0)


def test_c2_continuity():
    for p in (5, 8, [5, 6, 7, 8, 9, 10, 11, 12, 6, 7]):
        B = RadialBasis(ELEMS, p)
        for (a, b) in ELEMS[:-1]:
            for d in range(3):
                jump = np.abs(B.eval([b - 1e-13 * b], d) - B.eval([b + 1e-13 * b], d)).max()
                scale = np.abs(B.eval([b], d)).max() + 1
                assert jump < 1e-8 * scale, (p, b, d, jump)
        # 3rd derivative genuinely discontinuous for vertex fns (sanity: basis is not C^3)


def test_bc_and_traces():
    B = RadialBasis(ELEMS, 9)
    assert np.abs(B.eval([1.0], 0)).max() == 0 or np.abs(B.eval([1.0], 0)).max() < 1e-14
    assert np.abs(B.eval([1.0], 1)).max() < 1e-13
    assert np.abs(B.eval([1.0], 2)).max() > 0.1          # psi_rr(1) free
    for d in range(3):
        row = B.eval([100.0], d)[0]
        nz = np.nonzero(np.abs(row) > 1e-12)[0]
        assert list(nz) == [B.trace_idx[d]], (d, nz)
        assert abs(row[B.trace_idx[d]] * B.trace_scale[d] - 1) < 1e-10


def test_quadrature_exact():
    B = RadialBasis(ELEMS, 10)
    rq, wq = B.quad()
    npts = B.deg + 3
    for k in range(0, 2 * npts):
        ex = (100.0 ** (k + 1) - 1) / (k + 1)
        assert abs(wq @ rq ** k - ex) < 1e-12 * ex, k
    # stiff with over-integration unchanged
    ops = [(1, 0, 0), (1, 2, 2), (3, 1, 1), (0, 4, 0)]
    A = B.stiff(ops); A2 = B.stiff(ops, npts_per_elem=npts + 8)
    for o in ops:
        d = abs(A[o] - A2[o]).max(); s = abs(A2[o]).max()
        assert d < 1e-11 * s, (o, d / s)
    # symmetry
    M = B.stiff([(1, 2, 2)])[(1, 2, 2)]
    assert abs(M - M.T).max() < 1e-12 * abs(M).max()


def test_conditioning_table(verbose=False):
    rows = []
    for p in (5, 8, 12, 16, 20):
        B = RadialBasis(ELEMS, p)
        idx = B.interior_idx
        M = B.stiff([(1, 0, 0), (1, 2, 2)])
        def dcond(A):  # condition number after symmetric diagonal (Jacobi) scaling
            dd = 1 / np.sqrt(np.diag(A)); return np.linalg.cond(A * dd[:, None] * dd[None])
        cm = dcond(M[(1, 0, 0)].toarray())
        K = M[(1, 2, 2)].toarray()
        ck = dcond(K[np.ix_(idx, idx)])
        rows.append((p, B.n, cm, ck))
        if verbose:
            print(f"  p={p:2d} n={B.n:4d} cond_D(mass r dr)={cm:.2e} cond_D(H2 stiff,interior)={ck:.2e}")
    # growth must be polynomial, not exponential in p
    assert rows[-1][2] < 1e12 and rows[-1][3] < 1e12
    assert rows[-1][2] / rows[1][2] < 1e5


def _fit_h2(B, f, fs):
    """least squares in the norm sum_d int r |u^(d)-f^(d)|^2, d=0..2; f satisfies f(1)=f'(1)=0."""
    rq, wq = B.quad(B.deg + 10)
    A = np.vstack([B.eval(rq, d) * np.sqrt(wq * rq)[:, None] for d in range(3)])
    y = np.concatenate([fs[d](rq) * np.sqrt(wq * rq) for d in range(3)])
    c, *_ = np.linalg.lstsq(A, y, rcond=None)
    return c


def _derivs_smooth():
    # f=(r-1)^2 e^{-r}/r, derivatives by sympy-free closed forms via finite complex step? use sympy if present
    import sympy as s
    r = s.symbols('r')
    return r, [(s.lambdify(r, s.diff((r - 1) ** 2 * s.exp(-r / 8) / r, r, d), 'numpy')) for d in range(5)], \
        [(s.lambdify(r, s.diff((1 - s.exp(-(r - 1) * 20)) ** 2 * 0 + (r - 1) ** 2 * s.exp(-20 * (r - 1)) * 400, r, d), 'numpy')) for d in range(5)]


def test_spectral_approximation(verbose=False):
    _, fs, bl = _derivs_smooth()
    # (r-1)^2 e^{-r/8}/r (slow decay so it's nontrivial on [1,100]); plus boundary layer delta=1/20
    elems = uniform_geometric(8, 100.0, ratio=1.8)
    for name, F, elems in (("smooth", fs, elems), ("bdry-layer", bl, uniform_geometric(10, 100.0, ratio=2.4))):
        errs = []
        for p in (6, 9, 12, 15, 18):
            B = RadialBasis(elems, p)
            c = _fit_h2(B, None, F)
            rt = np.linspace(1, 100, 4001)
            e = [np.abs(B.eval(rt, d) @ c - F[d](rt)).max() / (np.abs(F[d](rt)).max()) for d in range(5)]
            errs.append(e)
            if verbose:
                print(f"  {name:10s} p={p:2d} rel max err d0..d4: " + " ".join(f"{x:.1e}" for x in e))
        errs = np.array(errs)
        assert errs[-1, 0] < 1e-9 and errs[-1, 2] < 1e-7 and errs[-1, 4] < 1e-4, (name, errs[-1])
        assert errs[-1, 0] < 1e-4 * errs[0, 0]  # spectral decay


def test_derivative_consistency():
    B = RadialBasis(ELEMS, 11)
    r = np.linspace(1.01, 99.9, 300); h = 1e-5
    for d in range(4):
        fd = (B.eval(r + h, d) - B.eval(r - h, d)) / (2 * h)
        ex = B.eval(r, d + 1)
        # skip points within h of nodes
        ok = np.min(np.abs(r[:, None] - np.array(B.nodes)[None]), axis=1) > 2 * h
        assert np.abs(fd[ok] - ex[ok]).max() < 1e-4 * (np.abs(ex).max() + 1), d


# ---------------- thin lift element + doc80 layout (66 s4.2, 80 s3.4) ----------------
DELTA = 1.0 / 128


def _lifted(p=8):
    return RadialBasis(ELEMS, p, lift_delta=DELTA)


def test_lift_structure():
    B = _lifted()
    assert B.lift_elem == len(B.elems) - 1 and B.p[-1] == 5 and B.delta == DELTA
    a, b = B.elems[-1]
    assert abs(b - 100) < 1e-12 and abs(b - a - DELTA) < 1e-12 and a > 99.0      # supp L cap [98,99] empty
    assert not any(e == B.lift_elem for e, _ in B.bubble_idx)            # p=5: no lift bubbles
    assert list(B.lift_idx) == list(B.trace_idx)
    # lift fns: supported in [100-delta,100], vanish to 2nd order at 100-delta
    r = np.linspace(1, a, 3000); r[-1] = a
    for d in range(3):
        assert np.abs(B.eval(r, d)[:, B.lift_idx]).max() < 1e-9
    # every non-lift fn has psi=psi'=psi''=0 at 100 (R-100)
    for d in range(3):
        row = B.eval([100.0], d)[0]
        assert np.abs(np.delete(row, B.lift_idx)).max() < 1e-13 * np.abs(row).max()
        assert abs(row[B.trace_idx[d]] * B.trace_scale[d] - 1) < 1e-10
    # trace dofs owned by the lift element
    assert all(B.elem_of(j) == B.lift_elem for j in B.trace_idx)


def test_lift_continuity_and_bc():
    for B in (_lifted(), RadialBasis.from_layout("doc80_small")):
        eps = 1e-9 * B.h.min()
        for (a, b) in B.elems[:-1]:
            for d in range(3):
                jl, jr = B.eval([b - eps], d), B.eval([b + eps], d)
                sc = np.abs(B.eval([b], d)).max() + 1
                slope = max(np.abs(B.eval([b - eps], d + 1)).max(), np.abs(B.eval([b + eps], d + 1)).max())
                assert np.abs(jl - jr).max() < 1e-7 * sc + 4 * eps * slope, (b, d)
        assert np.abs(B.eval([1.0], 0)).max() < 1e-14 and np.abs(B.eval([1.0], 1)).max() < 1e-12
        w2 = np.nonzero(np.abs(B.eval([1.0], 2)[0]) > 1e-12)[0]
        assert list(w2) == [B.vertex_idx[(0, 2)]]                        # (MB): only psi_rr(1)


def test_lift_quadrature_and_conditioning(verbose=False):
    B0 = RadialBasis(ELEMS, 8); B = _lifted(8)
    rq, wq = B.quad()
    for k in range(0, 2 * (B.deg + 3)):
        ex = (100.0 ** (k + 1) - 1) / (k + 1)
        assert abs(wq @ rq ** k - ex) < 1e-12 * ex, k
    ops = [(1, 0, 0), (1, 2, 2)]
    A = B.stiff(ops); A2 = B.stiff(ops, npts_per_elem=B.deg + 11)
    for o in ops:
        assert abs(A[o] - A2[o]).max() < 1e-11 * abs(A2[o]).max()

    def dcond(M):
        dd = 1 / np.sqrt(np.diag(M)); return np.linalg.cond(M * dd[:, None] * dd[None])
    c0 = dcond(B0.mass().toarray()); c1 = dcond(B.mass().toarray())
    K = B.stiff([(1, 2, 2)])[(1, 2, 2)].toarray(); i = B.interior_idx
    ck = dcond(K[np.ix_(i, i)])
    Bmin = RadialBasis(ELEMS, 8, lift_delta=DELTA, node_scale="min")
    cmin = dcond(Bmin.mass().toarray())
    if verbose:
        print(f"  cond_D mass: no lift {c0:.2e}, lift(auto) {c1:.2e}, lift(min-scale) {cmin:.2e}; H2 interior {ck:.2e}")
    assert c1 < 1e3 * c0 and ck < 1e12 and c1 <= 1.01 * cmin


def test_doc80_layout(verbose=False):
    B = RadialBasis.from_layout("doc80")
    assert len(B.elems) == 29 and B.lift_elem == 28 and DOC80_M == 603
    assert B.p[:3] == [44] * 3 and B.p[3:20] == [64] * 17 and B.p[20:] == [57, 48, 42, 37, 33, 30, 19, 18, 5]
    x = np.array(B.nodes)
    assert x[0] == 1 and x[-1] == 100 and np.all(np.diff(x) > 0)
    assert all(abs(v * 1024 - round(v * 1024)) < 1e-9 for v in x[:-2])   # dyadic nodes
    for v in (1.5, 4.0, 28.0):
        assert v in B.nodes
    assert B.n == 3 * len(x) - 2 + sum(q - 5 for q in B.p)
    S = RadialBasis.from_layout("doc80_small")
    assert len(S.elems) == 29 and S.nodes == B.nodes and max(S.p) <= 8
    if verbose:
        print(f"  doc80: E={len(B.elems)} n={B.n}  small: n={S.n}")


if __name__ == "__main__":
    t = time.time()
    test_c2_continuity(); print("C2 ok")
    test_bc_and_traces(); print("BC/trace ok")
    test_quadrature_exact(); print("quadrature ok")
    test_conditioning_table(True); print("conditioning ok")
    test_spectral_approximation(True); print("approximation ok")
    test_derivative_consistency(); print("derivatives ok")
    test_lift_structure(); print("lift structure ok")
    test_lift_continuity_and_bc(); print("lift continuity/BC ok")
    test_lift_quadrature_and_conditioning(True); print("lift quad/cond ok")
    test_doc80_layout(True); print("doc80 layout ok")
    print(f"ALL PASS {time.time()-t:.1f}s")
