#!/usr/bin/env python3
"""dd_bounds.py -- a-priori rounding bounds for the double-double defect evaluation (doc 92).

Read-only w.r.t. defect_dd.py (imports its primitives; never edits it).  Sections:
  prim     dd_add / dd_mul / complex-mul / dd_recip / dd_const: measured err/u^2 vs arb
  tw       FFT twiddles: |w_dd - w| vs arb (200 bits), canonical-form check
  gauss    numpy leggauss + float affine map vs arb Gauss nodes/weights; dd-rounded rule
  nodepert first-order effect of float64 nodes/weights/tables on R (moderate core)
  ozaki    admissible slice width rho(n); exactness vs int64 oracle; dd-GEMM vs arb
  fft      FFT/convolution a-priori bound vs measured (dd FFT vs arb DFT)
  prod     combined bound formula evaluated at production size (INDICATIVE T_R; the certificate uses `runtime`)
  runtime  run-time T_R (|.|-evaluated residual, all rows) + combined a-priori bound vs arb, at a test size
  tables   arb->dd table rounding errors (dd_tables) at a test size
Run-time API: runtime_bound(DDDefect, c_dd, Omega_dd, ref) -> per-row bound (92 §6.4).
Usage: python3 dd_bounds.py [all|prim|tw|gauss|nodepert|ozaki|fft|prod|runtime|tables]
       python3 dd_bounds.py runtime-prod SEED.npz E p M K   (pod: T_R and the bound at a real x-bar)
All bounds are evaluated in arb (upper()), not in float.
"""
import sys, os, time, math
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import flint                                   # noqa: E402
from flint import arb, acb                     # noqa: E402

# v62b: outer radius of the r-domain, same env as gal_core.RDOM (GAL_R, default 100 = unchanged behaviour).
# Every r-range in this file (dd_recip sample range, the test meshes of gauss/nodepert/tables/runtime) uses RDOM;
# runtime-prod already takes the mesh from gal_core._core_for (GAL_R).  prod_bound's b2 = 100 is a
# coefficient-norm parameter, not a radius.
RDOM = float(os.environ.get("GAL_R", "100"))
U = 2.0 ** -53
U2 = 2.0 ** -106
# per-operation constants (relative, real double-word ops), JMP 2017 (Joldes-Muller-Popescu, TOMS 44(2)):
C_ADD = 3.0 / (1 - 4 * U)          # AccurateDWPlusDW (Alg. 6): 3u^2/(1-4u)       [defect_dd.dd_add == Alg. 6]
C_MUL = 7.0                        # DWTimesDW1 (Alg. 10, no FMA-free change: TwoProd via Dekker is EFT)  [dd_mul == Alg. 10]
# complex dd mult (4 dd_mul + 2 dd_add), modulus: |err| <= sqrt2*(C_MUL + C_ADD(1+C_MUL u^2)) u^2 |x||y|
C_CMUL = math.sqrt(2) * (C_MUL + C_ADD * (1 + C_MUL * U2)) * (1 + 1e-15)
C_CADD = C_ADD                     # componentwise relative => modulus relative


def A(x):
    return arb(float(x))


def up(x):
    return float(arb(x).upper()) if not isinstance(x, float) else x


# ---------------------------------------------------------------- prim
def sec_prim():
    import defect_dd as D
    flint.ctx.prec = 300
    rng = np.random.default_rng(11)
    N = 4000

    def rdd(n):
        h = rng.standard_normal(n) * 2.0 ** rng.integers(-30, 30, n)
        # adversarial: hi at powers of two, lo = +-ulp/2-ish
        h[: n // 8] = 2.0 ** rng.integers(-20, 20, n // 8)
        l = h * U * rng.uniform(-1, 1, n)
        l[: n // 16] = h[: n // 16] * U * np.sign(rng.standard_normal(n // 16))
        hh, ll = D.fast_two_sum(h, l)
        return hh, ll
    xh, xl = rdd(N)
    yh, yl = rdd(N)
    ah, al = D.dd_add(xh, xl, yh, yl)
    mh, ml = D.dd_mul(xh, xl, yh, yl)
    ra = rm = 0.0
    for i in range(N):
        x = A(xh[i]) + A(xl[i]); y = A(yh[i]) + A(yl[i])
        s = x + y
        if s != 0:
            ra = max(ra, float((abs(A(ah[i]) + A(al[i]) - s) / abs(s)).upper()))
        p = x * y
        rm = max(rm, float((abs(A(mh[i]) + A(ml[i]) - p) / abs(p)).upper()))
    print(f"[prim] dd_add  max rel err = {ra/U2:.3f} u^2   (bound {C_ADD:.3f})")
    print(f"[prim] dd_mul  max rel err = {rm/U2:.3f} u^2   (bound {C_MUL:.3f})")
    assert ra / U2 <= C_ADD and rm / U2 <= C_MUL
    # complex mult, modulus
    zh = [rdd(N // 4) for _ in range(4)]
    wh = [rdd(N // 4) for _ in range(4)]
    X = D.CD(zh[0][0], zh[0][1], zh[1][0], zh[1][1])
    Y = D.CD(wh[0][0], wh[0][1], wh[1][0], wh[1][1])
    Z = X * Y
    rc = 0.0
    for i in range(N // 4):
        x = acb(A(X.rh[i]) + A(X.rl[i]), A(X.ih[i]) + A(X.il[i]))
        y = acb(A(Y.rh[i]) + A(Y.rl[i]), A(Y.ih[i]) + A(Y.il[i]))
        z = acb(A(Z.rh[i]) + A(Z.rl[i]), A(Z.ih[i]) + A(Z.il[i]))
        rc = max(rc, float((abs(z - x * y) / (abs(x) * abs(y))).upper()))
    print(f"[prim] complex dd mul max |err|/(|x||y|) = {rc/U2:.3f} u^2   (bound {C_CMUL:.3f})")
    assert rc / U2 <= C_CMUL
    # dd_recip on float r in [1, RDOM] (all production nodes are there; RDOM = GAL_R, v62b)
    r = np.concatenate([rng.uniform(1, RDOM, 20000), 1 + np.arange(1, 2000) * U,
                        np.nextafter(RDOM, 0) - np.arange(200) * RDOM * 1e-16, [RDOM]])
    qh, ql = D.dd_recip(r)
    rr = 0.0
    for i in range(0, len(r), 7):
        e = abs((A(qh[i]) + A(ql[i])) * A(r[i]) - 1)
        rr = max(rr, float(e.upper()))
    print(f"[prim] dd_recip max rel err = {rr/U2:.3f} u^2   (proved bound 2u^2(1+2u)/(1-2u) ~ 2.000 u^2, Lemma R)")
    assert rr / U2 <= 2.0 + 1e-10
    # dd_const
    import mpmath as mp
    mp.mp.prec = 140
    for name, xm, xa in (("nu=2/65", mp.mpf(2) / 65, arb(2) / 65), ("2pi", 2 * mp.pi, 2 * arb.pi())):
        h, l = D.dd_const(xm)
        e = abs(A(h) + A(l) - xa) / xa
        canon = (h + l == h) and abs(l) <= 0.5 * math.ulp(h)
        print(f"[prim] dd_const {name}: rel err {float(e.upper())/U2:.3e} u^2, canonical={canon}")
        assert float(e.upper()) <= U2 * (1 + 2 ** -30) and canon
    print("[prim] mpmath float() rounding mode:", mp.mp._prec_rounding[1], "(must be 'n'; asserted)")
    assert mp.mp._prec_rounding[1] == "n"


# ---------------------------------------------------------------- tw
def twiddle_err(N, prec=200):
    """max_j |w_dd(j) - e^{-2pi i j/N}| (modulus, arb upper) and canonical check."""
    import defect_dd as D
    tw = D._twiddles(N)
    flint.ctx.prec = prec
    e = 0.0
    canon = True
    for j in range(N // 2):
        c = arb.cos_pi(arb(2 * j) / N)
        s = -arb.sin_pi(arb(2 * j) / N)
        er = A(tw.rh[j]) + A(tw.rl[j]) - c
        ei = A(tw.ih[j]) + A(tw.il[j]) - s
        e = max(e, float((er * er + ei * ei).sqrt().upper()))
        for h, l in ((tw.rh[j], tw.rl[j]), (tw.ih[j], tw.il[j])):
            if h != 0 and not (h + l == h and abs(l) <= 0.5 * math.ulp(h)):
                canon = False
    return e, canon


def sec_tw():
    worst = 0.0
    for N in (2, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048, 4096):
        e, ok = twiddle_err(N)
        worst = max(worst, e)
        print(f"[tw] N={N:5d} max|w_dd - w| = {e/U2:.4f} u^2  canonical={ok}")
        assert ok and e <= math.sqrt(2) * U2 * (1 + 2 ** -30)
    print(f"[tw] eps_tw := max = {worst/U2:.4f} u^2  (<= sqrt2 u^2 (1+2^-30): per-component RN of 140-bit value, Lemma T)")
    return worst


# ---------------------------------------------------------------- gauss
def gauss_arb(n, prec=200):
    flint.ctx.prec = prec
    out = [arb.legendre_p_root(n, k, weight=True) for k in range(n)]
    return [x for x, _ in out][::-1], [w for _, w in out][::-1]


def to_dd(x):
    """RN(x) then RN(x - hi): |hi+lo - x| <= u^2|x| + rad."""
    h = float(x.mid())
    l = float((x - A(h)).mid())
    return h, l


def sec_gauss(ps=(6, 8, 10, 12), elems=None):
    from gal_basis import uniform_geometric
    elems = elems or uniform_geometric(26, R=RDOM)
    res = {}
    for p in ps:
        n = 2 * p + 6
        xs, ws = gauss_arb(n)
        xf, wf = np.polynomial.legendre.leggauss(n)
        dx = max(float(abs(A(xf[i]) - xs[i]).upper()) for i in range(n))
        dw = max(float((abs(A(wf[i]) - ws[i]) / ws[i]).upper()) for i in range(n))
        # mapped nodes r = (a+b)/2 + (b-a)/2 x and weights (b-a)/2 w, then W = w r (as gal_core does)
        drr = dWr = 0.0
        ddr = 0.0
        for a, b in elems:
            rf = (a + b) / 2 + (b - a) / 2 * xf
            wq = (b - a) / 2 * wf
            Wf = wq * rf
            for i in range(n):
                re = (A(a) + A(b)) / 2 + (A(b) - A(a)) / 2 * xs[i]
                we = (A(b) - A(a)) / 2 * ws[i] * re
                drr = max(drr, float((abs(A(rf[i]) - re) / re).upper()))
                dWr = max(dWr, float((abs(A(Wf[i]) - we) / we).upper()))
                h, l = to_dd(re)
                ddr = max(ddr, float((abs(A(h) + A(l) - re) / re).upper()))
        res[p] = (dx, dw, drr, dWr, ddr)
        print(f"[gauss] p={p:2d} n={n}: numpy |dx| {dx:.1e}, rel dw {dw:.1e}; mapped float r rel {drr:.1e} (= {drr/U:.2f} u), "
              f"W=w r rel {dWr:.1e} (= {dWr/U:.2f} u);  dd-rounded arb r rel {ddr:.1e} (= {ddr/U2:.3f} u^2)")
    return res


# ---------------------------------------------------------------- nodepert
def sec_nodepert(K=2, M=12, E=8, p=8, seed=1):
    """First-order effect on R of (i) float64 nodes/weights vs exact Gauss, (ii) float64 tables.
    dR_node = 2pi sum_q [ (W^_q - W_q) H(x_q) + W_q H'(x_q) (x^_q - x_q) ],  H = F.conj(Ay) per (k,m,j).
    H' by central difference (step 1e-5 h_e): an estimate of SIZE, not a bound."""
    from gal_basis import RadialBasis, uniform_geometric
    from gal_core import Core
    import gal_fourier as gf
    import defect_dd as D
    core = Core(RadialBasis(uniform_geometric(E, R=RDOM), p), K, M, use_bc_rows=False)
    ch, _ = D.make_state(core, seed=seed)
    Om = 0.42
    n = 2 * p + 6
    xs, ws = gauss_arb(n)
    rq = core.rq.copy()
    wq = core.wq.copy()
    dx = np.zeros_like(rq); dW = np.zeros_like(rq)
    elems = core.basis.elems
    q = 0
    for a, b in elems:
        for i in range(n):
            re = (A(a) + A(b)) / 2 + (A(b) - A(a)) / 2 * xs[i]
            we = (A(b) - A(a)) / 2 * ws[i] * re
            dx[q] = float((A(rq[q]) - re).mid())
            dW[q] = float((A(wq[q] * rq[q]) - we).mid())
            q += 1

    def H(r):
        Fr, Ft = core.momentum(ch, Om, r)
        Ar, At = core.test_fields(r)
        return np.einsum("kmq,mqj->kmjq", Fr, Ar.conj()) + np.einsum("kmq,mqj->kmjq", Ft, At.conj())
    h = np.array([(b - a) for a, b in elems]).repeat(n) * 1e-5
    H0 = H(rq)
    Hp = (H(rq + h) - H(rq - h)) / (2 * h)
    dR = 2 * np.pi * (np.einsum("q,kmjq->kmj", dW, H0) + np.einsum("q,kmjq->kmj", wq * rq * dx, Hp))
    dRw = 2 * np.pi * np.einsum("q,kmjq->kmj", dW, H0)
    dRx = 2 * np.pi * np.einsum("q,kmjq->kmj", wq * rq * dx, Hp)
    print(f"[nodepert] split: weights part {np.abs(dRw).max():.2e}, nodes part {np.abs(dRx).max():.2e}")
    R = core.residual(ch, Om)
    # abs-evaluation T_R (float64 surrogate)
    T = 2 * np.pi * np.einsum("q,kmjq->kmj", wq * rq, np.abs(H0))
    print(f"[nodepert] K={K} M={M} E={E} p={p} n={core.n}: max|R| {np.abs(R).max():.2e}; "
          f"max|dR_node| {np.abs(dR).max():.2e}; max T_R(|.|-pairing) {T.max():.2e}; ratio dR/(u T) {np.abs(dR).max()/(U*T.max()):.2f}")
    return np.abs(dR).max(), T.max()


# ---------------------------------------------------------------- ozaki
def ozaki_rho(n, extra_terms=1):
    """largest slice width rho (bits incl. none for sign) s.t. every partial sum of n*extra_terms
    products of rho-bit x rho-bit integers is < 2^53: 2 rho + ceil(log2(n*extra)) <= 53."""
    return (53 - math.ceil(math.log2(n * extra_terms))) // 2


def ozaki_split1(X, rho, tol_bits=112, axis=1):
    """Rump ExtractVector, row-wise shared exponent: X = sum_t S_t + Rem exactly, where
    S_t in unit_t * Z, |S_t/unit_t| <= 2^rho, unit_t = 2^(e_i - t rho), |X_i.| < 2^e_i.
    sigma_t = 1.5 * 2^52 * unit_t: (sigma+x)-sigma rounds x to the unit_t grid exactly when |x| <= 2^51 unit_t."""
    R = X.copy()
    mu = np.max(np.abs(X), axis=axis, keepdims=True)
    mu[mu == 0] = 2.0 ** -1000
    e = np.floor(np.log2(mu)) + 1
    slices = []
    t = 1
    while t * rho <= tol_bits and np.any(R != 0):
        unit = 2.0 ** (e - t * rho)
        sig = 1.5 * 2.0 ** 52 * unit
        s = (R + sig) - sig
        R = R - s                                      # exact (Rump 2008 Lemma 3.3)
        assert np.all(np.abs(s) <= 2.0 ** rho * unit)
        assert np.all(np.mod(s / unit, 1) == 0)
        slices.append(s)
        t += 1
    return slices, R, e


def ozaki_split(Ah, Al, rho, tol_bits=112, axis=1):
    """dd matrix: split hi and lo separately (each row-wise); Ah+Al = sum slices + Rh + Rl exactly."""
    sh, Rh, e = ozaki_split1(Ah, rho, tol_bits, axis)
    sl, Rl, _ = ozaki_split1(Al, rho, tol_bits - 53, axis)
    return sh + sl, Rh, Rl, e


def gemm_exact_check(nc, rho, trials=3, seed=5):
    """int64 oracle: slices are 2^f * int with |int| < 2^rho; BLAS float GEMM must equal int GEMM exactly."""
    rng = np.random.default_rng(seed)
    ok = True
    for t in range(trials):
        m, p = 40, 30
        Ai = rng.integers(-(2 ** rho) + 1, 2 ** rho, (m, nc))
        Bi = rng.integers(-(2 ** rho) + 1, 2 ** rho, (nc, p))
        if t == 0:                                      # worst case magnitudes
            Ai[:] = 2 ** rho - 1; Bi[:] = 2 ** rho - 1
            Ai[:, -1] = 2 ** rho - 3                    # odd tail bits
        Af = Ai.astype(float) * 2.0 ** -17; Bf = Bi.astype(float) * 2.0 ** 9
        Cf = Af @ Bf
        Ci = (Ai @ Bi)                                  # exact in int64 (< 2^63)
        ok &= np.array_equal(Cf, Ci.astype(float) * 2.0 ** -8) and np.all(np.abs(Ci) < 2 ** 53)
    return ok


def sec_ozaki():
    import defect_dd as D
    print("[ozaki] admissible slice width rho(n) = floor((53 - ceil(log2 n))/2), REAL GEMMs (complex = 4 real GEMMs):")
    for name, n in (("fields  j-contraction (n=200 dofs)", 200), ("pairing q-contraction (n_q=520)", 520),
                    ("pairing Fr,Ft stacked (2 n_q=1040)", 1040), ("tail run n_q=1040", 1040),
                    ("zgemm-style (2n real terms), n=520", 1040)):
        r = ozaki_rho(n)
        good = gemm_exact_check(n, r)
        bad = gemm_exact_check(n, r + 1, trials=1)
        print(f"   {name:40s} rho <= {r}  exact@rho {good}   exact@rho+1 (worst case) {bad}")
        assert good and not bad
    # dd-matrix x dd-matrix via slices summed in dd, vs arb
    flint.ctx.prec = 300
    rng = np.random.default_rng(2)
    m, nc, p = 12, 200, 9
    Ah = rng.standard_normal((m, nc)) * np.exp(-0.05 * np.arange(nc))
    Al = Ah * U * rng.uniform(-1, 1, (m, nc))
    Ah, Al = D.fast_two_sum(Ah, Al)
    Bh = rng.standard_normal((nc, p)); Bl = Bh * U * rng.uniform(-1, 1, (nc, p))
    Bh, Bl = D.fast_two_sum(Bh, Bl)
    rho = ozaki_rho(nc)
    SA, RAh, RAl, _ = ozaki_split(Ah, Al, rho, axis=1)
    SB, RBh, RBl, _ = ozaki_split(Bh.T.copy(), Bl.T.copy(), rho, axis=1)
    SB = [s.T for s in SB]
    # check each slice is on its grid with rho bits (the exactness hypothesis)
    Ch = np.zeros((m, p)); Cl = np.zeros((m, p))
    nprod = 0
    for sa in SA:
        for sb in SB:
            P = sa @ sb                                   # exact (hypothesis verified above)
            Ch, Cl = D.dd_add(Ch, Cl, P, np.zeros_like(P))
            nprod += 1
    # a-priori bound: remainder + dd summation of nprod exact terms (recursive: gamma_{nprod} with C_ADD u^2)
    absA = np.abs(Ah) + np.abs(Al); absB = np.abs(Bh) + np.abs(Bl)
    rem = (np.abs(RAh) + np.abs(RAl)) @ absB + absA @ (np.abs(RBh) + np.abs(RBl)).T
    Sabs = sum(np.abs(sa) for sa in SA) @ sum(np.abs(sb) for sb in SB)
    g = nprod * C_ADD * U2 / (1 - nprod * C_ADD * U2)
    bound = rem * (1 + 1e-12) + g * Sabs * (1 + 1e-12)
    worst = 0.0
    for i in range(m):
        for k in range(p):
            ex = sum((A(Ah[i, j]) + A(Al[i, j])) * (A(Bh[j, k]) + A(Bl[j, k])) for j in range(nc))
            err = float(abs(A(Ch[i, k]) + A(Cl[i, k]) - ex).upper())
            worst = max(worst, err / bound[i, k])
    print(f"[ozaki] dd x dd GEMM {m}x{nc}x{p}: {len(SA)}x{len(SB)} slices (rho={rho}), max err/bound = {worst:.2e}; "
          f"rel bound {np.max(bound/Sabs):.1e}")
    assert worst <= 1


# ---------------------------------------------------------------- fft
def eta_stage(eps_tw):
    """per-butterfly-stage relative 2-norm error (DIF, dd): top = a+b, bot = (a-b)w^."""
    return C_CADD * U2 + (1 + C_CADD * U2) * (eps_tw + C_CMUL * U2 * (1 + eps_tw))


def fft_bound(N, eps_tw):
    """||fft_dd(x) - DFT x||_2 <= E_N sqrt(N) ||x||_2,  E_N = (1+eta)^t - 1, t = log2 N  (Higham ASNA Thm 24.2 form)."""
    t = int(round(math.log2(N)))
    flint.ctx.prec = 200
    eta = arb(eta_stage(eps_tw))
    return float(((1 + eta) ** t - 1).upper())


def conv_bound(N, eps_tw, a1, a2, b1, b2):
    """alias-free product via FFT on N = Nt*Nm points (two 1-D passes = one 2-D DFT, t = log2 N stages),
    inputs with l1 norms a1,b1 and l2 norms a2,b2 (coefficient space). Returns bound on ||c^ - c||_2 (>= max-norm).
    c = N^-1 F*(F a . F b); scaling by 2^-log2N exact."""
    E = arb(fft_bound(N, eps_tw))
    flint.ctx.prec = 200
    sN = arb(N).sqrt()
    a1, a2, b1, b2 = map(arb, (a1, a2, b1, b2))
    dA = E * sN * a2; dB = E * sN * b2                   # ||A^-A||_2
    Ainf = a1 + dA; Binf = b1 + dB                       # ||A^||_inf
    dP = dA * Binf + a1 * dB + arb(C_CMUL * U2) * Ainf * (sN * b2 + dB)
    P2 = a1 * sN * b2 + dP
    out = (E * sN * P2 + sN * dP) / N
    return float(out.upper())


def sec_fft():
    import defect_dd as D
    eps = sec_tw() if False else math.sqrt(2) * U2
    flint.ctx.prec = 250
    rng = np.random.default_rng(4)
    for N in (64, 256):
        x = rng.standard_normal(N) + 1j * rng.standard_normal(N)
        X = D.fft_dd(D.CD.of(x))
        e2 = arb(0)
        for k in range(N):
            s = acb(0)
            for j in range(N):
                s += acb(A(x[j].real), A(x[j].imag)) * acb(arb.cos_pi(arb(-2 * j * k) / N), arb.sin_pi(arb(-2 * j * k) / N))
            d = acb(A(X.rh[k]) + A(X.rl[k]), A(X.ih[k]) + A(X.il[k])) - s
            e2 += abs(d) ** 2
        meas = float(e2.sqrt().upper())
        bnd = fft_bound(N, eps) * math.sqrt(N) * np.linalg.norm(x)
        print(f"[fft] N={N}: ||err||_2 = {meas:.2e}, a-priori {bnd:.2e} (ratio {meas/bnd:.2f})")
        assert meas <= bnd
    # conv: dd FFT product vs arb direct at small (K,M)
    K, M, nq = 3, 9, 2
    a = (rng.standard_normal((2 * K + 1, 2 * M + 1, nq)) + 1j * rng.standard_normal((2 * K + 1, 2 * M + 1, nq)))
    b = (rng.standard_normal((2 * K + 1, 2 * M + 1, nq)) + 1j * rng.standard_normal((2 * K + 1, 2 * M + 1, nq)))
    C = D.conv_fft_dd(D.CD.of(a), D.CD.of(b), K, M)
    Nt = 1 << int(np.ceil(np.log2(3 * K + 2))); Nm = 1 << int(np.ceil(np.log2(3 * M + 2)))
    for q in range(nq):
        e2 = arb(0)
        for k in range(-K, K + 1):
            for m in range(-M, M + 1):
                s = acb(0)
                for k1 in range(-K, K + 1):
                    k2 = k - k1
                    if abs(k2) > K:
                        continue
                    for m1 in range(-M, M + 1):
                        m2 = m - m1
                        if abs(m2) > M:
                            continue
                        u, v = a[k1 + K, m1 + M, q], b[k2 + K, m2 + M, q]
                        s += acb(float(u.real), float(u.imag)) * acb(float(v.real), float(v.imag))
                i = (k + K, m + M, q)
                d = acb(A(C.rh[i]) + A(C.rl[i]), A(C.ih[i]) + A(C.il[i])) - s
                e2 += abs(d) ** 2
        meas = float(e2.sqrt().upper())
        aa, bb = a[..., q], b[..., q]
        bnd = conv_bound(Nt * Nm, eps, np.abs(aa).sum(), np.linalg.norm(aa), np.abs(bb).sum(), np.linalg.norm(bb))
        print(f"[fft] conv K={K} M={M} grid {Nt}x{Nm}, q={q}: ||err||_2 {meas:.2e}, a-priori {bnd:.2e} (ratio {meas/bnd:.2f})")
        assert meas <= bnd


def sec_nodepert_all():
    """all three rows of 92 §4's table (the v21 log had only the first; REFEREE v21-92)."""
    for args in ((2, 12, 8, 8), (2, 24, 12, 10), (3, 32, 16, 12)):
        sec_nodepert(*args)


# ---------------------------------------------------------------- prod
L_DEPTH = 64   # longest dd-operation chain input->R, counted in 92 §5 (Ozaki sum 15 + fields 8 + F 6 + W 1 + pairing sum 16 + Ay 8 + slack)


def gamma(L, c=C_CMUL):
    g = arb(L) * c * U2
    return float((g / (1 - g)).upper())


def prod_bound(T_R, a1=30.0, a2=10.0, b1=300.0, b2=100.0, TAy=None, nq=520, grids=((128, 2048), (256, 4096)),
               ozaki_trunc_rel=2.0 ** -110, eps_tw=math.sqrt(2) * U2):
    """Combined a-priori bound on |R^_dd - R_Galerkin(exact Gauss)| per row:
       gamma_L * T_R  +  sum_q 2pi W_q E_conv(q) |Ay|  +  ozaki truncation  +  (tables/nodes rounded to dd: in gamma_L).
    T_R: |.|-evaluated residual (max over rows).  a*, b*: per-radial-point l1/l2 coefficient norms of Z and U.
    TAy: max_row 2pi sum_q W_q (|Ar|+|At|); default T_R / a1 / b1 (i.e. F_abs ~ a1 b1)."""
    TAy = TAy if TAy is not None else T_R / (a1 * b1)
    out = {}
    out["arith"] = gamma(L_DEPTH) * T_R
    ec = max(conv_bound(nt * nm, eps_tw, a1, a2, b1, b2) for nt, nm in grids)
    out["conv"] = 2 * ec * TAy * (1 + gamma(L_DEPTH))   # two products (Nr, Nt)
    out["ozaki_trunc"] = 2 * ozaki_trunc_rel * T_R        # two slice-truncated contractions
    out["total"] = sum(out.values())
    return out


def sec_prod():
    print("[prod] K=25 M=600 n=200 n_q=520; products on 128x2048 (G2) and 256x4096 (tail, full band)")
    print(f"[prod] constants: C_ADD {C_ADD:.4f}, C_MUL {C_MUL}, C_CMUL {C_CMUL:.3f}; eta_stage(eps_tw=sqrt2 u^2) = {eta_stage(math.sqrt(2)*U2)/U2:.2f} u^2")
    for N in (128 * 2048, 256 * 4096):
        print(f"[prod] FFT N={N}: E_N = {fft_bound(N, math.sqrt(2)*U2):.2e} (= {fft_bound(N, math.sqrt(2)*U2)/U2:.0f} u^2)")
    print(f"[prod] gamma_L (L={L_DEPTH}) = {gamma(L_DEPTH):.2e}")
    # T_R calibration: float64 Newton floor ||R|| ~ 1e-9 ~ (float rounding) >= u * T_R  => T_R <= 1e-9/u (heuristic, 92 §6)
    for label, TR in (("calibrated T_R = 1e-9/u = 9.0e6", 1e-9 / U), ("pessimistic T_R = 1e10", 1e10)):
        b = prod_bound(TR)
        print(f"[prod] {label}: " + ", ".join(f"{k} {v:.1e}" for k, v in b.items()))
    for c in (40, 230):
        print(f"[prod] float64 nodes/weights (nodepert ratio {c} u T_R, measured at small sizes): {c*U*1e-9/U:.1e} at calibrated T_R")
    b = prod_bound(1e-9 / U)
    print(f"[prod] VERDICT: arithmetic-only bound {b['total']:.1e} vs rho_stop 1e-16 and exterior slot 2.6e-12 "
          f"(margin x{1e-16/b['total']:.0e})  -- VALID ONLY with dd nodes/weights/tables (92 §4); "
          f"float64 nodes/tables contribute ~u*T_R*(r H'/H) (see nodepert).")


# ---------------------------------------------------------------- run-time bound (v22)
def conv_bound_gen(N, eta, cm, a1, a2, b1, b2):
    """Lemma F' with per-stage FFT error eta and pointwise complex-product constant cm (both absolute numbers)."""
    flint.ctx.prec = 200
    t = int(round(math.log2(N)))
    E = (1 + arb(eta)) ** t - 1
    sN = arb(N).sqrt()
    a1, a2, b1, b2 = map(arb, (float(a1), float(a2), float(b1), float(b2)))
    dA = E * sN * a2; dB = E * sN * b2
    Ainf = a1 + dA; Binf = b1 + dB
    dP = dA * Binf + a1 * dB + arb(cm) * Ainf * (sN * b2 + dB)
    P2 = a1 * sN * b2 + dP
    return float(((E * sN * P2 + sN * dP) / N).upper())


def conv_bound_f64(N, a1, a2, b1, b2):
    """float64 radix-2 FFT (defect_dd.fft_f64, twiddles = hi of dd twiddles, |w^ - w| <= u(1+3u)):
    butterfly add modulus-relative u; complex product sqrt2*gamma_2 (Higham Lemma 3.5)."""
    g2 = 2 * U / (1 - 2 * U)
    cm = math.sqrt(2) * g2 * (1 + 1e-12)
    etw = U * (1 + 3 * U) * (1 + 1e-12)
    eta = U + (1 + U) * (etw + cm * (1 + etw))
    return conv_bound_gen(N, eta * (1 + 1e-12), cm, a1, a2, b1, b2) * (1 + 1e-12)


def depth_count(n, nq, N, K, M, conv="fft"):
    """longest dd-op chain (multiplications add the depths of both factors), counted on defect_dd's pipeline
    (92 §6.4 table).  Table rounding counts as 1 op; exact inputs (c, Omega, m, k, ref, ssrc) as 0."""
    Ln, Lq, LN = (math.ceil(math.log2(max(x, 1))) for x in (n, nq, N))
    Lc = 0 if conv == "fft" else (2 * K + 1) * (2 * M + 1)
    L_gal = 22 + 2 * Ln + Lq + Lc
    L_cl = 21 + Ln + 2 * LN          # v27: +1, ssrc is now an arb-rounded dd table (1 op), not an exact input
    L_ph = 1 + Ln + LN
    return {"gal": L_gal, "closure": L_cl, "phase": L_ph, "L": max(L_gal, L_cl, L_ph) + 4}


LINEAR_FLUSH = ("Q1", "Q2", "pa", "pb", "E", "Einv", "q2", "tsin", "rs", "Rm", "ssrc", "X0")   # each enters every monomial at most once


def runtime_bound(Dd, c, Om, ref=None, mchunk=None):
    """Rigorous per-row bound on |R_dd - R_exact| (R_exact = the exact-Gauss-rule discrete residual in exact
    arithmetic, from the exact tables), 92 §6.4:
        bound = infl * [ gamma_L T + (1 + gamma_L) T_conv + T_flush ]
      T      = |.|-evaluation of the same graph (ABS backend) with |table| + flush error;
      T_conv = dd-FFT product error (Lemma F', per radial point, from the run-time l1/l2 norms of Z, U)
               propagated through W and |Ay| (fft mode only);
      T_flush= sum over flushed tables t (each enters every monomial at most once) of eps_t * (ABS graph with
               t := 1, all other tables |.| + eps): P affine in t => P(t+d) - P(t) <= |d|_max P(t:=1);
      infl   = 1/(1 - L_f u) covers float64 rounding in the ABS evaluation (all ABS ops are monotone and
               each loses at most a factor (1-u); L_f bounds the longest float op chain incl. sums)."""
    import defect_dd as DD
    core = Dd.core
    K, M, n, nq = core.K, core.M, core.n, len(Dd.D["W"]["c"][0])
    N = 2 * M + 1
    dc = depth_count(n, nq, N, K, M, Dd.conv)
    if getattr(Dd, "contract", "dd") == "ozaki":
        # v27 (147 §3.2): an Ozaki contraction has relative error <= coef u^2 of its ABS value (defect_dd.OzStats);
        # the gamma_L model charges C_CMUL u^2 per op, so it counts as ceil(coef / C_CMUL) ops.  At most 4
        # contractions lie on any chain (closure: trace, ring E, E^-1 / UrT; Galerkin: fields, pairing).
        assert Dd.oz.calls > 0, "ozaki mode: run Dd.residual(...) at this state before runtime_bound"
        dL = math.ceil(Dd.oz.coef_u2(C_ADD) / C_CMUL)
        dc = dict(dc, ozaki_dL=4 * dL, ozaki=(Dd.oz.ns_x, Dd.oz.ns_y, Dd.oz.nterms), L=dc["L"] + 4 * dL)
    gL = gamma(dc["L"])
    CT = Dd.closure_dd(Om)
    eps = {}
    for name, t in list(Dd.D.items()) + list(CT.items()):
        if isinstance(t, dict) and t.get("abs", 0) > 0:
            if name not in LINEAR_FLUSH:
                raise ValueError(f"flushed entries in non-multilinear table {name}")
            eps[name] = t["abs"]
        if isinstance(t, dict) and "rel" in t:
            assert t["rel"] <= 1.5, f"table {name}: rounding {t['rel']} u^2 > 1.5 u^2"
    T, Tph, Babs = Dd.abs_residual(c, Om, ref, eps=eps, mchunk=mchunk)
    Lf = 4 * (n + nq + N + (2 * K + 1) * (2 * M + 1)) + 1000
    assert Lf * U < 1e-6
    infl = 1.0 / (1.0 - Lf * U) * (1 + 1e-15)
    # dd-FFT error term
    Tconv = np.zeros_like(T)
    if Dd.conv == "fft":
        Nt = 1 << int(np.ceil(np.log2(3 * K + 2)))
        Nm = 1 << int(np.ceil(np.log2(3 * M + 2)))
        eps_tw = math.sqrt(2) * U2
        e = []
        for (a1, a2, b1, b2) in Babs.conv_in:
            e.append(np.array([conv_bound(Nt * Nm, eps_tw, a1[q], a2[q], b1[q], b2[q]) for q in range(nq)]))
        B = DD.ABS(eps=eps, mchunk=mchunk)
        Tb = DD.backend_tables(B, Dd.D)
        W = Tb["W"]
        shp = (2 * K + 1, 2 * M + 1, nq)
        Tconv = DD.pairing_chunked(B, Tb, M, np.broadcast_to(e[0] * W, shp), np.broadcast_to(e[1] * W, shp))
    Tfl = np.zeros_like(T)
    for name, ea in eps.items():
        # P is affine in t (t enters each monomial at most once): P(t + d) - P(t) = L(d) <= |d|_max * P(t := 1)
        Tx, _, _ = Dd.abs_residual(c, Om, ref, eps=eps, replace=(name, 1.0), mchunk=mchunk)
        Tfl = Tfl + ea * Tx
    zone = DD.zone_of(core)                                  # ZONE_SPEC §8: inactive rows are not equations
    if zone is not None:
        DD.assert_inactive_zero(c, zone)
        Tconv = DD.zone_mask_rows(Tconv, zone)
    Rb = infl * (gL * T + (1 + gL) * Tconv + Tfl)
    out = {"R": Rb, "T": T * infl, "Tconv": Tconv * infl, "Tflush": Tfl * infl, "gammaL": gL, "depth": dc,
           "infl": infl, "eps_flush": eps}
    if zone is not None:
        out["zone"] = dict(r_d=float(zone.r_d), M_in=int(zone.M_in), M_out=int(zone.M_out),
                           elem_M=[int(v) for v in zone.elem_M], n_out=int(zone.n_out))
    if ref is not None:
        out["ph"] = infl * gL * float(Tph)
        out["Tph"] = infl * float(Tph)
    return out


def sec_tables(E=3, p=8, M=6):
    import dd_tables as DT
    from gal_core import Core
    from gal_basis import RadialBasis, uniform_geometric
    core = Core(RadialBasis(uniform_geometric(E, R=RDOM), p), 1, M)
    D = DT.load_or_build(core, cache=False)
    DT.report(D)


def sec_runtime(K=2, M=4, E=2, p=6):
    """dd vs arb vs float gal_core, and the run-time bound, at a test size (both conv paths)."""
    import defect_dd as DD
    import gal_fourier as gf
    from gal_core import Core
    from gal_basis import RadialBasis, uniform_geometric
    core = Core(RadialBasis(uniform_geometric(E, R=RDOM), p), K, M)
    ch, cl = DD.make_state(core)
    Om = (0.42, 0.42 * 2.0 ** -55)
    t = gf.d_tau(ch)
    ref = 1j * t / np.vdot(t, t).real
    c = DD.CD(ch.real, cl.real, ch.imag, cl.imag)
    Ra, pha = DD.arb_reference(core, ch, cl, Om, ref)
    for conv in ("direct", "fft"):
        Dd = DD.DDDefect(core, conv=conv)
        R, ph = Dd.residual(c, Om, ref)
        e, _, rad, mx, Ee = DD.compare(Ra, R)
        b = runtime_bound(Dd, c, Om, ref)
        eph = float(abs(arb(float(ph.rh)) + arb(float(ph.rl)) - flint.acb(np.asarray(pha, dtype=object).item()).real).upper())
        print(f"[runtime] conv={conv}: L={b['depth']['L']} gamma_L={b['gammaL']:.2e}  max T_R {b['T'].max():.3e} "
              f"(max|R| {mx:.2e}); max|dd-arb| {e:.2e}; max bound {b['R'].max():.2e}; "
              f"max (dd-arb)/bound {np.max(Ee / b['R']):.2e}; T_conv {b['Tconv'].max():.1e}; T_flush {b['Tflush'].max():.1e}; "
              f"phase err {eph:.1e} <= {b['ph']:.1e}")
        assert np.all(Ee <= b["R"]) and eph <= b["ph"]


def runtime_prod(seed, E, p, M, K):
    """POD: T_R + bound at a converged x-bar (gal_newton checkpoint npz with x, or c + Omega)."""
    import defect_dd as DD
    import gal_core
    E, p, M, K = int(E), int(p), int(M), int(K)
    core = gal_core._core_for(f"{E},{p},{M},{K}")
    cc, Om, meta = DD.load_xbar(seed, f"{E},{p},{M},{K}")      # also freezes meta['dtn_anchor'] (REVIEW2 M4)
    print(f"[runtime-prod] DtN anchor: {meta.get('dtn_anchor')}")
    c = DD.CD(cc.real, None, cc.imag, None)
    Dd = DD.DDDefect(core, conv="fft")
    t = time.time()
    b = runtime_bound(Dd, c, (Om, 0.0), mchunk=8)
    print(f"[runtime-prod] {E},{p},{M},{K}: L={b['depth']['L']} max T_R {b['T'].max():.3e}; bound max {b['R'].max():.3e} "
          f"(arith {b['gammaL']*b['T'].max():.1e}, conv {b['Tconv'].max():.1e}, flush {b['Tflush'].max():.1e}); {time.time()-t:.0f}s")



# ---------------------------------------------------------------- continuum residual norm (v28, 167)
def fft2_E_f64(N):
    """relative 2-norm error E of defect_dd.fft_f64 applied along both axes of an Nt x Nm grid (N = Nt*Nm,
    t = log2 N radix-2 stages in total): ||fl(DFT x) - DFT x||_2 <= E sqrt(N) ||x||_2 (Higham ASNA Thm 24.2
    form, same per-stage eta as conv_bound_f64: modulus-relative butterfly add u, twiddle |w^-w| <= u(1+3u),
    complex product sqrt2 gamma_2)."""
    flint.ctx.prec = 200
    g2 = 2 * U / (1 - 2 * U)
    cm = math.sqrt(2) * g2 * (1 + 1e-12)
    etw = U * (1 + 3 * U) * (1 + 1e-12)
    eta = (U + (1 + U) * (etw + cm * (1 + etw))) * (1 + 1e-12)
    t = int(round(math.log2(N)))
    assert 2 ** t == N
    return float(((1 + arb(eta)) ** t - 1).upper()) * (1 + 1e-12)


def weight_interp_err(a, b, n, power=7):
    """eps with  sup_[a,b] |r^-power - I_n r^-power| <= eps,  I_n = Lagrange interpolant at the n Gauss-Legendre
    nodes of [a,b] (1 <= a < b):  |w^(n)|/n! <= C(n+power-1, n) a^(-power-n),  |omega_n| <= h^n 2^n n!^2/(2n)!,
    h = (b-a)/2 (monic Legendre, |P_n| <= 1).  Evaluated in arb, returned rounded up."""
    flint.ctx.prec = 200
    a_, b_ = arb(float(a)), arb(float(b))
    h = (b_ - a_) / 2
    binom = arb(math.comb(n + power - 1, n))
    om = h ** n * arb(2) ** n * arb(n + 1).gamma() ** 2 / arb(2 * n + 1).gamma()
    return float((binom * a_ ** (-power - n) * om).upper()) * (1 + 1e-12)

def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    if which == "runtime-prod":
        return runtime_prod(*sys.argv[2:])
    t0 = time.time()
    secs = {"prim": sec_prim, "tw": sec_tw, "gauss": sec_gauss, "nodepert": sec_nodepert_all,
            "ozaki": sec_ozaki, "fft": sec_fft, "prod": sec_prod, "runtime": sec_runtime, "tables": sec_tables}
    for k, f in secs.items():
        if which in ("all", k):
            t = time.time()
            f()
            print(f"  ({k}: {time.time()-t:.1f}s)")
    print(f"DONE ({time.time()-t0:.1f}s)")


# ------------------------------------------------------------------ v90 enrichment sup bounds (ENRICH_SPEC §3 P10)
def _bubble_dsup(n, j):
    """rigorous sup_{|xi|<=1} |B_n^{(j)}(xi)|: B_n^{(j)} is a polynomial of degree n+6-j; its Chebyshev
    coefficients are computed in mpmath (exact interpolation at deg+1 Chebyshev points, 60 digits) and
    sup <= sum |c_i| (|T_i| <= 1).  Float bubble values feed mpmath only through the exact polynomial below."""
    import mpmath as mp
    from math import comb
    mp.mp.dps = 60
    deg = n + 6 - j
    if deg < 0:
        return 0.0
    # exact B_n = (1-xi^2)^3 * Phat_n, Phat_n normalised Jacobi P^{(3,3)} (as gal_basis._dP)
    lognorm = 7 * mp.log(2) - mp.log(2 * n + 7) + 2 * mp.loggamma(n + 4) - mp.loggamma(n + 7) - mp.loggamma(n + 1)
    s = mp.exp(-lognorm / 2)
    def B(x):
        return (1 - x ** 2) ** 3 * s * mp.jacobi(n, 3, 3, x)
    N = deg + 1
    xs = [mp.cos(mp.pi * (i + mp.mpf(1) / 2) / N) for i in range(N)]
    vals = [mp.diff(B, x, j) for x in xs]
    tot = mp.mpf(0)
    for i in range(N):
        ci = mp.fsum(vals[q] * mp.cos(i * mp.pi * (q + mp.mpf(1) / 2) / N) for q in range(N)) * (2 if i else 1) / N
        tot += abs(ci)
    return float(tot) * (1 + 1e-12) + 1e-300


_BSUP = {}


def bubble_dsup(n, j):
    if (n, j) not in _BSUP:
        _BSUP[(n, j)] = _bubble_dsup(n, j)
    return _BSUP[(n, j)]


def _poly_dsup(cf, j):
    """rigorous sup_{|xi|<=1} |L^{(j)}(xi)| for a float monomial-coefficient polynomial L (v91 Hermite pieces):
    exact mpmath arithmetic on the float coefficients, sup <= sum |c_i| of the Chebyshev expansion."""
    import mpmath as mp
    mp.mp.dps = 60
    c = [mp.mpf(float(v)) for v in cf]
    for _ in range(j):
        c = [c[i] * i for i in range(1, len(c))]
    if not c:
        return 0.0
    N = len(c)
    xs = [mp.cos(mp.pi * (i + mp.mpf(1) / 2) / N) for i in range(N)]
    vals = [mp.fsum(c[q] * x ** q for q in range(N)) for x in xs]
    tot = mp.fsum(abs(mp.fsum(vals[q] * mp.cos(i * mp.pi * (q + mp.mpf(1) / 2) / N) for q in range(N)) * (2 if i else 1) / N)
                  for i in range(N))
    return float(tot) * (1 + 1e-12) + 1e-300


def _spec_dsup(spec, j):
    if isinstance(spec, (int, np.integer)):
        return bubble_dsup(int(spec), j)
    if spec[0] == 'B':
        return bubble_dsup(int(spec[1]), j)
    return _poly_dsup(spec[1], j)


def enrich_sup(a, b, n, kappa, d, r0=None):
    """sup_{a<=r<=b} |d^d/dr^d [exp(i kappa (r-r0)) L(xi)]|  (Leibniz, triangle inequality); L = bubble n (int or
    ('B', n)) or a v91 Hermite piece ('H', coeffs); r0 default a (v90 per-element phase), v91 global r0 = r_e."""
    from math import comb
    h = b - a
    r0 = a if r0 is None else r0
    g = max(1.0 if a <= r0 <= b else 0.0, math.exp(-np.imag(kappa) * (a - r0)), math.exp(-np.imag(kappa) * (b - r0)))
    ak = abs(kappa)
    if not isinstance(n, (int, np.integer)) and n[0] == 'R':
        # v91 ramp: G = g - T2_ri[g], ri an endpoint of [a, b]; |G^{(m)}| <= sup|g| |kappa|^3 t^{3-m}/(3-m)! (m <= 2,
        # Taylor remainder), = |kappa|^m sup|g| (m >= 3); t = max |r - ri| = h.
        Gm = [g * ak ** 3 * h ** (3 - m) / math.factorial(3 - m) if m <= 2 else g * ak ** m for m in range(d + 1)]
        tot = sum(comb(d, k) * Gm[k] * (2.0 / h) ** (d - k) * _spec_dsup(('H', n[1]), d - k) for k in range(d + 1))
        return tot * (1 + 1e-12)
    tot = sum(comb(d, k) * ak ** k * (2.0 / h) ** (d - k) * _spec_dsup(n, d - k) for k in range(d + 1))
    return g * tot * (1 + 1e-12)


def _enr_layout(basis):
    """(elems, kap_dict) from a v90 basis (enr_elems + enrich=(r_e, kap_dict, minw))."""
    ee = getattr(basis, "enr_elems", None)
    if ee is None:
        ee = sorted({key[0] for key in basis.enrich_idx})
    kd = basis.enrich[1]
    if not isinstance(kd, dict):                               # v89 legacy tuple
        kd = {q + 1: complex(v) for q, v in enumerate(kd)}
    return list(ee), {int(k): complex(v) for k, v in kd.items()}


def _enr_specs(basis, e):
    """[(spec, r0)] local enrichment shape functions on element e: v91 PU layout (basis.enr_local, global r0) or the
    v90 bubble-only layout (bubbles n, per-element phase r0 = a_e)."""
    loc = getattr(basis, "enr_local", None)
    if loc is not None:
        return [(spec, basis.enr_r0) for _, spec in loc[e]]
    return [(n, basis.elems[e][0]) for n in range(basis.p[e] - 5)]


def cert_enrich_bounds(basis, per_k=False):
    """hook (ENRICH_SPEC §3 P10): dict e -> (sup|W^{(d)}| for d = 0..4), max over the element's enrichment functions
    and over harmonics k (|W_{-k}| = |W_k|).  per_k=True: dict e -> {k: tuple}."""
    if getattr(basis, "enrich", None) is None:
        return {}
    ee, kd = _enr_layout(basis)
    out = {}
    for e in ee:
        a, b = basis.elems[e]
        sp_ = _enr_specs(basis, e)
        pk = {}
        for k, kap in kd.items():
            pk[k] = tuple(max(enrich_sup(a, b, n, kap, d, r0) for n, r0 in sp_) for d in range(5))
        out[e] = pk if per_k else tuple(max(v[d] for v in pk.values()) for d in range(5))
    return out


def sec_enrich(basis=None, nsamp=10000):
    """check: bounds dominate sampled |W^{(d)}| (ENRICH_SPEC §5 test 13)."""
    from defect_dd import dd_enrich_W
    if basis is None:
        return "sec_enrich: no enriched basis"
    ee, kd = _enr_layout(basis)
    B = cert_enrich_bounds(basis, per_k=True); worst = 0.0
    for e in ee:
        a, b = basis.elems[e]
        r = np.linspace(a, b, nsamp)
        for k, kap in kd.items():
            for n, r0 in _enr_specs(basis, e):
                for d in range(5):
                    W = dd_enrich_W(r, a, b, n, kap, d, r0=r0)
                    v = np.max(np.hypot(W.rh, W.ih))
                    worst = max(worst, v / B[e][k][d]); assert v <= B[e][k][d], (e, k, n, d, v, B[e][k][d])
    return "sec_enrich: max sampled/bound = %.3f" % worst



if __name__ == "__main__":
    main()


def elem_bands(core):
    """ZONE_SPEC §8 (P10): per-element angular band M_e for tail/Hardy bounds (E,) int.  Single zone: core.M
    everywhere.  Tail bounds on element e use |m| > M_e; the interior band edge is M_e < |m| <= 2 M_e."""
    z = getattr(core, "zone", None)
    E = len(core.basis.elems)
    return np.full(E, int(core.M)) if z is None else np.asarray(z.elem_M, int)


def zone_tail_bounds(core, c, decay=None):
    """(E,) per-element l1 mass of the coefficients in modes |m| > M_e on dofs supported on element e (callers scale
    by sup_e|phi_j^(d)|).  For a zone xbar the inactive entries are exactly 0, so this is 0 on every element; a
    nonzero value flags a violated interface condition."""
    Me = elem_bands(core)
    M = core.M
    ms = np.abs(np.arange(-M, M + 1))
    sup = [[] for _ in Me]
    for e, pcs in enumerate(core.basis._pieces):
        for j, _ in pcs:
            sup[e].append(j)
    out = np.zeros(len(Me))
    for e, js in enumerate(sup):
        if not js:
            continue
        sel = ms > Me[e]
        out[e] = float(np.abs(np.asarray(c)[:, sel][:, :, js]).sum())
    return out
