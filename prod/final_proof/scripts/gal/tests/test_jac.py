"""tests for gal_jac.py  --  python3 tests/test_jac.py   (~1 min)"""
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
import numpy as np
import gal_fourier as gf, gal_core as gc, gal_jac as J

SIZE = "3,6,3,2"          # E, p, M, K


def rand_c(C, rng, amp=0.3):
    sh = (2 * C.K + 1, 2 * C.M + 1, C.n)
    dec = np.exp(-0.5 * np.abs(gf.kvec(C.K)))[:, None, None] * np.exp(-0.3 * np.abs(gf.mvec(C.M)))[None, :, None]
    return gf.P_S(gf.make_real(amp * dec * (rng.standard_normal(sh) + 1j * rng.standard_normal(sh))))


def setup(seed=0):
    rng = np.random.default_rng(seed)
    C = gc._core_for(SIZE)
    c = rand_c(C, rng)
    gc.set_phase_ref(SIZE, rand_c(C, rng))
    x = gc.pack_x(c, 0.83)
    v = gc.pack_x(rand_c(C, rng), -0.4)
    return C, c, x, v, rng


def test_fd():
    C, c, x, v, _ = setup()
    for h in (1e-2, 1e-4):
        e = J.fd_check(x, v, SIZE, h=h)
        print(f"FD central h={h:g}: rel err {e:.1e}")
        assert e < 1e-8
    vO = np.zeros_like(v); vO[-1] = 1.0            # pure dOmega column (incl. Omega-dependent trace rows)
    e = J.fd_check(x, vO, SIZE, h=1e-4)
    print(f"FD dOmega column: rel err {e:.1e}"); assert e < 1e-8
    v0 = v.copy(); v0[-1] = 0.0   # R is quadratic in c only: the far-field rows depend on Omega non-polynomially
    e = J.quad_check(x, v0, SIZE)
    print(f"quadratic Taylor remainder t-independence: {e:.1e}")
    assert e < 1e-8


def test_linearity():
    C, c, x, v, rng = setup(1)
    w = gc.pack_x(rand_c(C, rng), 0.7)
    a, b = 1.7, -0.3
    lhs = J.jac_action(x, a * v + b * w, SIZE)
    rhs = a * J.jac_action(x, v, SIZE) + b * J.jac_action(x, w, SIZE)
    e = np.linalg.norm(lhs - rhs) / np.linalg.norm(lhs)
    print(f"linearity: {e:.1e}"); assert e < 1e-13


def test_fixS():
    C, c, x, v, rng = setup(2)
    sh = c.shape
    g = lambda: gf.make_real(rng.standard_normal(sh) + 1j * rng.standard_normal(sh))
    c1, d1 = 0.3 * g(), g()   # NOT in Fix(S)
    lhs = J.jac_array(C, gf.S_apply(c1), 0.9, gf.S_apply(d1), 0.2)
    rhs = gf.S_apply(J.jac_array(C, c1, 0.9, d1, 0.2))
    e = np.abs(lhs - rhs).max() / np.abs(rhs).max()
    print(f"S-equivariance J(Sc)[Sd] = S J(c)[d]: {e:.1e}"); assert e < 1e-12
    dR = J.jac_array(C, c, 0.9, gf.P_S(d1), 0.2)
    e2 = gf.S_defect(dR) / np.abs(dR).max()
    print(f"Fix(S) -> Fix(S): {e2:.1e}"); assert e2 < 1e-12


def test_real_vs_complex_ext():
    C, c, x, v, rng = setup(3)
    d = rand_c(C, rng)
    a = J.jac_array(C, c, 0.8, d, 0.1, real=True)
    b = J.jac_array(C, c, 0.8, d, 0.1, real=False)
    e = np.abs(a - b).max() / np.abs(a).max()
    print(f"real vs complex-extension products: {e:.1e}"); assert e < 1e-12


def test_border_and_lemmaB():
    C, c, x, v, rng = setup(4)
    u, phi = J.border(x, SIZE)
    Jv = J.jac_action(x, v, SIZE)
    Av = J.field_action(x, v[:-1], SIZE)
    e1 = np.linalg.norm(Jv[:-1] - (Av + u * v[-1])) / np.linalg.norm(Jv)
    e2 = abs(Jv[-1] - phi @ v[:-1]) / max(abs(Jv[-1]), 1e-300)
    print(f"border: column {e1:.1e}, phase row {e2:.1e}"); assert e1 < 1e-12 and e2 < 1e-12
    # pack_adjoint brute force
    a = rand_c(C, rng) * 1j + rng.standard_normal(c.shape)
    y = rng.standard_normal(gf.pack(c).shape)
    lhs = np.real(np.vdot(a, gf.unpack(y, C.K, C.M)))
    rhs = float(np.sum(J.pack_adjoint(a) * y))
    print(f"pack_adjoint: {abs(lhs-rhs)/abs(lhs):.1e}"); assert abs(lhs - rhs) < 1e-10 * abs(lhs)
    # dense bordered matrix, Lemma B exact inverse
    N = len(v) - 1
    A = np.column_stack([J.field_action(x, e, SIZE) for e in np.eye(N)])
    Ah = A + np.outer(u, phi)
    Ah2 = np.column_stack([J.filled_action(x, e, SIZE, u, phi) for e in np.eye(N)])
    assert np.allclose(Ah, Ah2, rtol=0, atol=1e-12 * np.abs(Ah).max())
    M = np.block([[A, u[:, None]], [phi[None, :], np.zeros((1, 1))]])
    Mj = np.column_stack([J.jac_action(x, e, SIZE) for e in np.eye(N + 1)])
    assert np.allclose(M, Mj, atol=1e-12 * np.abs(M).max())
    P = lambda f: np.linalg.solve(Ah, f)
    W, S = J.lemmaB_parts(P, u, phi)
    rhs = rng.standard_normal(N + 1)
    xs = J.lemmaB_apply(P, u, phi, rhs, (W, S))
    e = np.linalg.norm(M @ xs - rhs) / np.linalg.norm(rhs)
    print(f"Lemma B calA(Ahat^-1) = M^-1: {e:.1e}  (S_hat = {S:.3g}, cond M {np.linalg.cond(M):.1e})")
    assert e < 1e-8
    # exact-orbit identity: if A t = 0 and phi.t = 1 then S_hat = -1 (synthetic A with kernel t)
    t = rng.standard_normal(N); Q = A - np.outer(A @ t, t) / (t @ t)       # Q t = 0
    ph = phi + (1 - phi @ t) * t / (t @ t)                                  # ph.t = 1
    _, S2 = J.lemmaB_parts(lambda f: np.linalg.solve(Q + np.outer(u, ph), f), u, ph)
    print(f"exact-orbit S_hat = {S2:.15f}"); assert abs(S2 + 1) < 1e-9


def test_blocks():
    C, c, x, v, rng = setup(5)
    Om = 0.83
    cm = J.time_mean_c(c)
    blocks = J.time_mean_blocks(C, c, Om)
    nm, n = 2 * C.M + 1, C.n
    for k in range(C.K + 1):
        d = np.zeros_like(c)
        d[C.K + k] = rng.standard_normal((nm, n)) + 1j * rng.standard_normal((nm, n))
        ref = J.jac_array(C, cm, Om, d, 0.0, real=False)
        got = (blocks[k] @ d[C.K + k].ravel()).reshape(nm, n)
        e = np.abs(got - ref[C.K + k]).max() / np.abs(ref[C.K + k]).max()
        off = max(np.abs(ref[C.K + kk]).max() for kk in range(-C.K, C.K + 1) if kk != k)
        print(f"time-mean block k={k}: rel err {e:.1e}, off-k leak {off:.1e}")
        assert e < 1e-12 and off < 1e-12 * np.abs(ref).max()
    # full coupling blocks reproduce the state-layout action
    st = J.State(core=C, c=c, Omega=Om)
    vv = rng.standard_normal(st.nk * nm * n + 1) + 1j * rng.standard_normal(st.nk * nm * n + 1)
    y = J.jac_action(st, vv)
    vk = vv[:-1].reshape(st.nk, nm * n)
    b, p = J.border(st)
    y2 = np.concatenate([sum(J.coupling_block(st, k, kp) @ vk[kp] for kp in range(st.nk)) for k in range(st.nk)])
    y2 = y2 + b * vv[-1]
    e = np.linalg.norm(y[:-1] - y2) / np.linalg.norm(y2)
    print(f"sum of coupling blocks = state action: {e:.1e}"); assert e < 1e-12
    Bt = J.time_mean_block(st, 1, bm=1)
    print(f"banded bm=1 nnz {Bt.nnz} vs full {blocks[1].nnz}")


if __name__ == "__main__":
    t0 = time.time()
    for f in [test_fd, test_linearity, test_fixS, test_real_vs_complex_ext, test_border_and_lemmaB, test_blocks]:
        f()
    print(f"ALL OK  {time.time()-t0:.1f}s")
