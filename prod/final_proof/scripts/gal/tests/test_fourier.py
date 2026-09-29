"""Tests for gal_fourier.py.  Run: python3 tests/test_fourier.py [--no-big]"""
import os, sys, time, resource
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
import numpy as np
import gal_fourier as gf

rng = np.random.default_rng(1)
FAIL = []


def check(name, err, tol):
    ok = err <= tol
    print(f"  {'OK ' if ok else 'BAD'} {name}: {err:.2e} (tol {tol:.0e})")
    if not ok:
        FAIL.append(name)


def rand(K, M, rest=(3,), real=True):
    c = rng.standard_normal((2*K+1, 2*M+1) + rest) + 1j*rng.standard_normal((2*K+1, 2*M+1) + rest)
    return gf.make_real(c) if real else c


def rand_fix(K, M, rest=(3,), parity=-1):
    return gf.P_S(rand(K, M, rest), parity)


def test_grid():
    print("grid conversions")
    K, M = 4, 7
    c = rand(K, M)
    for Nt, Nth in [(9, 15), (16, 32), (13, 40)]:
        f = gf.to_grid(c, Nt, Nth)
        check(f"real roundtrip {Nt}x{Nth}", np.max(abs(gf.from_grid(f, K, M) - c)), 1e-13)
        fc = gf.to_grid(c, Nt, Nth, real=False)
        check("imag part of real field", np.max(abs(fc.imag)), 1e-13)
        check("real vs complex path", np.max(abs(fc.real - f)), 1e-13)
    # pointwise evaluation vs direct sum
    t = 2*np.pi*np.arange(16)/16; th = 2*np.pi*np.arange(32)/32
    E = np.exp(1j*(gf.kvec(K)[:, None, None, None]*t[None, None, :, None]
                   + gf.mvec(M)[None, :, None, None]*th[None, None, None, :]))
    ref = np.einsum('kmr,kmab->abr', c, E)
    check("to_grid vs direct sum", np.max(abs(gf.to_grid(c, 16, 32) - ref)), 1e-12)
    cc = rand(K, M, real=False)
    check("complex roundtrip", np.max(abs(gf.from_grid(gf.to_grid(cc, 11, 20, real=False), K, M) - cc)), 1e-13)


def test_products():
    print("products (exactness vs direct convolution)")
    for (K1, M1, K2, M2, Ko, Mo) in [(3, 5, 3, 5, 3, 5), (3, 5, 2, 4, 5, 9), (4, 6, 4, 6, 8, 12), (2, 9, 3, 2, 1, 3)]:
        a, b = rand(K1, M1), rand(K2, M2)
        ref = gf.product_direct(a, b, Ko, Mo)
        p = gf.product(a, b, Ko, Mo)
        check(f"real {K1},{M1}x{K2},{M2}->{Ko},{Mo}", np.max(abs(p - ref))/np.max(abs(ref)), 1e-13)
        check("  realness of product", gf.realness_defect(p), 1e-13)
        p2 = gf.product(a, b, Ko, Mo, chunk=2)
        check("  chunked == unchunked", np.max(abs(p2 - p)), 1e-14)
        ac, bc = rand(K1, M1, real=False), rand(K2, M2, real=False)
        check("  complex path", np.max(abs(gf.product(ac, bc, Ko, Mo, real=False)
                                          - gf.product_direct(ac, bc, Ko, Mo))), 1e-12)
    # full (untruncated) product: band K1+K2 is exact => associativity/commutativity
    a, b, c = rand(2, 3), rand(2, 3), rand(2, 3)
    ab = gf.product(a, b, 4, 6)
    check("commutative", np.max(abs(ab - gf.product(b, a, 4, 6))), 1e-13)
    abc1 = gf.product(ab, c, 6, 9)
    abc2 = gf.product(a, gf.product(b, c, 4, 6), 6, 9)
    check("associative (full bands)", np.max(abs(abc1 - abc2))/np.max(abs(abc1)), 1e-13)
    # derivatives
    K, M = 3, 4
    a = rand(K, M)
    Nt, Nth = 64, 64
    t = 2*np.pi*np.arange(Nt)/Nt
    f = gf.to_grid(a, Nt, Nth)
    h = 1e-6
    shifted = gf.to_grid(a * np.exp(1j*gf.kvec(K)*h)[:, None, None], Nt, Nth)
    check("d_tau vs FD", np.max(abs((shifted - f)/h - gf.to_grid(gf.d_tau(a), Nt, Nth)))/np.max(abs(f)), 1e-4)
    shifted = gf.to_grid(a * np.exp(1j*gf.mvec(M)*h)[None, :, None], Nt, Nth)
    check("d_theta vs FD", np.max(abs((shifted - f)/h - gf.to_grid(gf.d_theta(a), Nt, Nth)))/np.max(abs(f)), 1e-4)


def test_symmetry():
    print("Fix(S)")
    K, M = 5, 6
    for par in (-1, 1):
        c = rand(K, M)
        check(f"S^2 = I (s={par})", np.max(abs(gf.S_apply(gf.S_apply(c, par), par) - c)), 0)
        # physical meaning: S f(tau,theta) = s f(tau+pi, -theta)
        Nt, Nth = 2*(2*K+1), 2*M+2
        f = gf.to_grid(c, Nt, Nth); fs = gf.to_grid(gf.S_apply(c, par), Nt, Nth)
        ref = par*np.roll(f, -Nt//2, axis=0)[:, (-np.arange(Nth)) % Nth]
        check(f"S physical (s={par})", np.max(abs(fs - ref)), 1e-12)
        p = gf.P_S(c, par)
        check("P_S idempotent", np.max(abs(gf.P_S(p, par) - p)), 1e-15)
        check("P_S keeps realness", gf.realness_defect(p), 1e-15)
        # pack / unpack
        lay = gf.fixS_layout(K, M, par)
        x = gf.pack(p, par)
        check(f"pack size n={lay['n']} == dim Fix(S)", abs(x.shape[0] - lay['n']), 0)
        check("unpack(pack(c)) = c", np.max(abs(gf.unpack(x, K, M, par) - p)), 1e-15)
        y = rng.standard_normal((lay['n'], 3))
        u = gf.unpack(y, K, M, par)
        check("pack(unpack(x)) = x", np.max(abs(gf.pack(u, par) - y)), 0)
        check("unpack is real", gf.realness_defect(u), 0)
        check("unpack is S-inv", gf.S_defect(u, par), 0)
        # minimality: dim of real Fix(S) as real vector space via rank of unpack map
        n = lay['n']
        cols = np.stack([np.concatenate([gf.unpack(e, K, M, par).real.ravel(),
                                         gf.unpack(e, K, M, par).imag.ravel()])
                         for e in np.eye(n)[:, :, None]], 1)
        # rank of the projector R-linear map on the full real space
        full = (2*K+1)*(2*M+1)
        Pm = []
        for i in range(2*full):
            e = np.zeros(2*full); e[i] = 1
            z = (e[:full] + 1j*e[full:]).reshape(2*K+1, 2*M+1)
            w = gf.P_S(gf.make_real(z), par)
            Pm.append(np.concatenate([w.real.ravel(), w.imag.ravel()]))
        rk = np.linalg.matrix_rank(np.array(Pm))
        check("n == rank(P_S o Herm) (minimal)", abs(rk - n) + abs(np.linalg.matrix_rank(cols) - n), 0)
    print("  sizes: psi/omega parity -1, K=25, M=600: n per radial dof =", gf.fixS_dim(25, 600),
          f"(full real {(51*1201)})")
    # products and nonlinearity
    for s1 in (-1, 1):
        for s2 in (-1, 1):
            a, b = rand_fix(4, 5, parity=s1), rand_fix(3, 7, parity=s2)
            p = gf.product(a, b, 4, 6)
            check(f"product parity {s1}*{s2}", gf.S_defect(p, s1*s2), 1e-14)
    check("d_theta flips parity", gf.S_defect(gf.d_theta(rand_fix(3, 4)), +1), 1e-15)
    check("d_tau keeps parity", gf.S_defect(gf.d_tau(rand_fix(3, 4)), -1), 1e-15)
    nr = 6
    Dr = rng.standard_normal((nr, nr)); rinv = 1/np.linspace(1, 3, nr)
    psi, om = rand_fix(4, 6, (nr,)), rand_fix(4, 6, (nr,))
    J = gf.jacobian_polar(psi, om, Dr, rinv)
    check("NS nonlinearity J(psi,omega) in Fix(S)", gf.S_defect(J, -1)/np.max(abs(J)), 1e-14)
    check("J real", gf.realness_defect(J)/np.max(abs(J)), 1e-14)
    # a non-invariant input gives a non-invariant J (sanity: test is not vacuous)
    J2 = gf.jacobian_polar(rand(4, 6, (nr,)), om, Dr, rinv)
    check("non-Fix input detected", float(gf.S_defect(J2, -1) < 1e-3), 0)


def test_timing(K=25, M=600, nr=200):
    print(f"timing at K={K}, M={M}, nr={nr}")
    a, b = rand(K, M, (nr,)), rand(K, M, (nr,))
    print("  input array %.0f MB each" % (a.nbytes/2**20))
    Nt, Nth = gf.dealias_sizes(K, M, K, M, K, M)
    print(f"  dealiased grid {Nt} x {Nth}")
    for ch in (None, 50):
        t0 = time.time()
        p = gf.product(a, b, chunk=ch)
        dt = time.time() - t0
        print(f"  product (chunk={ch}): {dt:.2f} s")
    # spot-check exactness on a few output modes via direct sums
    Ks, Ms = 3, 4
    ks = [0, 7, -25]; ms = [0, 311, -600]
    err = 0
    for k in ks:
        for m in ms:
            k1 = np.arange(max(-K, k-K), min(K, k+K)+1)
            m1 = np.arange(max(-M, m-M), min(M, m+M)+1)
            v = np.einsum('ijr,ijr->r', a[np.ix_(k1+K, m1+M)], b[np.ix_(k-k1+K, m-m1+M)])
            err = max(err, np.max(abs(v - p[k+K, m+M]))/np.max(abs(v)))
    check("production-size spot check vs direct sum", err, 1e-11)
    x = gf.pack(gf.P_S(a[..., :4]))
    check("pack/unpack at production size", np.max(abs(gf.unpack(x, K, M) - gf.P_S(a[..., :4]))), 1e-15)
    print("  peak RSS %.2f GB" % (resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/2**20))


if __name__ == '__main__':
    t0 = time.time()
    test_grid(); test_products(); test_symmetry()
    if '--no-big' not in sys.argv:
        test_timing()
    print(f"total {time.time()-t0:.1f} s;", "ALL PASS" if not FAIL else f"FAILED: {FAIL}")
    sys.exit(1 if FAIL else 0)
