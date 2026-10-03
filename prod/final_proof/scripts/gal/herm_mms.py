"""herm_mms.py -- v97 step 2: Hermite outer zone on an EXACT Oseen far-field solution (k = 0).

chi = e^{2 kap x} erfc(sqrt(kap (r + x))),  kap = 1/(2 nu):  (Lap - 2 kap d_x) chi = 0  (classical exact solution; in
parabolic coordinates it is the j = 0 separated Weber solution of doc 370 Lemma 2, i.e. the Gaussian heat-kernel wake).
Velocity u = (1/2kap) grad chi - chi e_x (Lamb/Oseen decomposition; div u = 0), vorticity zeta = chi_y (odd in y: Fix(S),
k = 0).  It solves the steady linear Oseen equation about U = e_x, so in velocity form F = nu curl(zeta z^) + zeta z^ x e_x
is a pure gradient and every Galerkin row <F, A y> with A y = curl(zeta_y z^) (strictly-outer, non-trace dofs: compactly
supported in (r_d, R)) VANISHES.  (chi has a kink on the upstream axis of amplitude e^{-2 kap r} ~ e^{-1000}: invisible.)

Tests (outer elements only, mode 'oseen' of HermSpace.momentum_grid):
  floor : exact fields plugged into the outer quadrature            -> rows = quadrature floor
  fit   : least-squares velocity fit of chi's flow into the discrete space (Fourier |m| <= M_in on the r_d node dofs,
          outer dofs Fourier |m| <= m0 [+ Hermite + erf]), rows of the fitted field, tested against (i) the space's own
          test functions, (ii) a rich Fourier test space |m| <= Mbig on the same dofs (common yardstick).
All rows are relative to the rows of the viscous term alone on the exact field (|<nu curl zeta, A y>|).
usage:  GAL_R=100 python3 herm_mms.py [size=12,6,24,2] [r_d=~31.7]
"""
import sys, os, time, math
import numpy as np
import sympy as sp
from scipy.special import erfcx

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gal_core as gc, gal_fourier as gf, gal_herm as gh

TWO_PI = 2 * np.pi


class Erfcx(sp.Function):
    def fdiff(self, argindex=1):
        w = self.args[0]
        return 2 * w * Erfcx(w) - 2 / sp.sqrt(sp.pi)


def exact_fns(nu):
    x, y = sp.symbols("x y", real=True)
    kap = sp.Rational(1) / (2 * sp.nsimplify(nu))
    r = sp.sqrt(x * x + y * y)
    chi = sp.exp(kap * (x - r)) * Erfcx(sp.sqrt(kap * (r + x)))
    ex = {"chi": chi, "cx": sp.diff(chi, x), "cy": sp.diff(chi, y), "cxy": sp.diff(chi, x, y), "cyy": sp.diff(chi, y, 2)}
    return {k: sp.lambdify((x, y), v, modules=[{"Erfcx": erfcx}, "numpy"]) for k, v in ex.items()}, float(kap)


def exact_fields(fn, kap, r, th):
    rr = r[:, None]
    X, Y = rr * np.cos(th), rr * np.sin(th)
    with np.errstate(all="ignore"):
        v = {k: np.nan_to_num(np.asarray(f(X, Y), float) * np.ones_like(X), nan=0.0, posinf=0.0, neginf=0.0)
             for k, f in fn.items()}
    ux = v["cx"] / (2 * kap) - v["chi"]
    uy = v["cy"] / (2 * kap)
    zx, zy = v["cxy"], v["cyy"]
    c, s = np.cos(th), np.sin(th)
    # + potential source flow (2 nu)/(2 pi r) e_r: the chi flow has net flux -2 nu (measured -6.1538e-02 = -2 nu at
    #   r = 31.7/50/100); the source makes psi single-valued (an irrotational Oseen solution: rows unchanged)
    return dict(ur=ux * c + uy * s + nu_of(kap) / (np.pi * rr), ut=-ux * s + uy * c, z=v["cy"], zr=zx * c + zy * s,
                zt=rr * (-zx * s + zy * c))


def nu_of(kap):
    return 1.0 / (2 * kap)


def rows_outer(H, Fd_fn, Mbig=None, visc_only=False):
    """rows on strictly-outer non-trace dofs: (own Fourier rows |m|<=M_in, own Hermite rows, rich Fourier rows)."""
    K = H.K
    Rc = np.zeros((2 * K + 1, 2 * H.Mi + 1, H.n_b), complex)
    Rd = np.zeros((2 * K + 1, H.na, H.no), complex)
    Cb = gc.Core(H.b, K, Mbig, nu=H.nu, use_bc_rows=False) if Mbig else None
    Rb = np.zeros((2 * K + 1, 2 * Mbig + 1, H.n_b), complex) if Mbig else None
    for s_, e_ in H.out_chunks:
        ch = H._chunk(s_, e_)
        Fd = Fd_fn(ch)
        if visc_only:
            rr = ch["r"][None, :, None]
            Fr, Ft = H.nu * Fd["zt"] / rr, -H.nu * Fd["zr"]
        else:
            Fr, Ft = H.momentum_grid(Fd, ch, 0.0, mode="oseen")
        H.test_outer(Rc, Rd, Fr, Ft, ch)
        if Mbig:
            Eb = np.exp(-1j * gf.mvec(Mbig)[None, :, None] * ch["th"][:, None, :]) / TWO_PI
            fh = lambda X: np.einsum("kqt,qmt->kmq", X * ch["wth"][None], Eb, optimize=True)
            Cb._accum(Rb, fh(Fr), fh(Ft), ch["r"], ch["w"])
    ti = set(H.ti.tolist())
    js = np.array([j for j in H.out_idx if j not in ti])
    jo = np.searchsorted(H.out_idx, js)
    own = np.concatenate([Rc[:, :, js][:, H.actc[:, js]].ravel(), (Rd[:, :, jo] * H.actd[:, :, None]).ravel()])
    rich = Rb[..., js].ravel() if Mbig else None
    return own, rich


def fit_fourier(H, fn, kap, k=0):
    """Fourier-only space: per-m velocity LSQ (exact L2 projection by Parseval) on the dofs touching the outer elements."""
    K, Mi, nb = H.K, H.Mi, H.n_b
    jt = np.flatnonzero(H.outer | np.array([np.any(abs(H.b.eval(np.array([0.5 * (H.r_d + H.b.nodes[H.i_d + 1])]), 0)[0, j]) > 0)
                                            for j in range(nb)]))
    mF = gf.mvec(Mi)
    rows_r, rows_t, P0, P1, W = [], [], [], [], []
    for s_, e_ in H.out_chunks:
        ch = H._chunk(s_, e_)
        r, th = ch["r"], ch["th"]
        ex = exact_fields(fn, kap, r, th)
        Em = np.exp(-1j * mF[None, :, None] * th[:, None, :]) / TWO_PI
        rows_r.append(np.einsum("qt,qmt->mq", ex["ur"] * ch["wth"], Em)); rows_t.append(np.einsum("qt,qmt->mq", ex["ut"] * ch["wth"], Em))
        P0.append(H.b.eval(r, 0)[:, jt]); P1.append(H.b.eval(r, 1)[:, jt]); W.append(ch["w"] * r)
    ur, ut = np.concatenate(rows_r, 1), np.concatenate(rows_t, 1)
    P0, P1, W = np.concatenate(P0), np.concatenate(P1), np.sqrt(np.concatenate(W))
    r_all = np.concatenate([H._chunk(s_, e_)["r"] for s_, e_ in H.out_chunks])
    c = np.zeros((2 * K + 1, 2 * Mi + 1, nb), complex)
    for i, m in enumerate(mF):
        A = np.concatenate([(1j * m / r_all)[:, None] * P0, -P1]) * np.concatenate([W, W])[:, None]
        y = np.concatenate([ur[i], ut[i]]) * np.concatenate([W, W])
        c[K + k, i, jt] = np.linalg.lstsq(A, y, rcond=1e-14)[0]
    c[K] = 0.5 * (c[K] + np.conj(c[K][::-1]))
    return c, np.zeros((2 * K + 1, 0, H.no), complex)


def fit(H, fn, kap, k=0):
    """LSQ velocity fit of the exact field (harmonic k) into the dofs touching the outer elements."""
    if not H.na:
        return fit_fourier(H, fn, kap, k)
    K, Mi, no = H.K, H.Mi, H.no
    nb = H.n_b
    jrd = np.array([j for j in range(nb) if not H.outer[j] and
                    np.any(abs(H.b.eval(np.array([0.5 * (H.r_d + H.b.nodes[H.i_d + 1])]), 0)[0, j]) > 0)])
    mF = gf.mvec(Mi)
    m0v = np.arange(-H.m0, H.m0 + 1)
    ak = H.ak[k]
    nc1, nc2 = len(mF) * len(jrd), len(m0v) * no
    ncol = nc1 + nc2 + len(ak) * no
    ls = gh.TSQR(ncol)
    for s_, e_ in H.out_chunks:
        ch = H._chunk(s_, e_)
        r, th = ch["r"], ch["th"]
        ex = exact_fields(fn, kap, r, th)
        phr = np.stack([H.b.eval(r, d)[:, jrd] for d in range(2)])
        for q in range(len(r)):
            e1 = np.exp(1j * np.outer(th[q], mF)); e0 = np.exp(1j * np.outer(th[q], m0v))
            ph = ch["phi"][:, q]
            cols_r = [((1j * mF / r[q])[None, :, None] * e1[:, :, None] * phr[0, q][None, None, :]).reshape(len(th[q]), -1),
                      ((1j * m0v / r[q])[None, :, None] * e0[:, :, None] * ph[0][None, None, :]).reshape(len(th[q]), -1)]
            cols_t = [(-e1[:, :, None] * phr[1, q][None, None, :]).reshape(len(th[q]), -1),
                      (-e0[:, :, None] * ph[1][None, None, :]).reshape(len(th[q]), -1)]
            if H.na:
                A_ = ch["coef"]
                cols_r.append(np.einsum("adt,dj->taj", A_["ur"][ak][:, :, q], ph).reshape(len(th[q]), -1))
                cols_t.append(np.einsum("adt,dj->taj", A_["ut"][ak][:, :, q], ph).reshape(len(th[q]), -1))
            A = np.concatenate([np.concatenate(cols_r, 1), np.concatenate(cols_t, 1)], 0)
            y = np.concatenate([ex["ur"][q], ex["ut"][q]])
            wv = np.concatenate([ch["wth"][q]] * 2) * ch["w"][q] * r[q]
            ls.add(A, y, wv)
    sol = ls.solve()
    c = np.zeros((2 * K + 1, 2 * Mi + 1, nb), complex)
    d = np.zeros((2 * K + 1, H.na, no), complex)
    c[K + k][:, jrd] = sol[:nc1].reshape(len(mF), len(jrd))
    c[K + k][np.ix_(Mi + m0v, H.out_idx)] += sol[nc1:nc1 + nc2].reshape(len(m0v), no)
    d[K + k, ak] = sol[nc1 + nc2:].reshape(len(ak), no)
    c[K] = 0.5 * (c[K] + np.conj(c[K][::-1]))
    d[K] = d[K].real
    return c, d


def run(size, r_d, cfgs, Mbig=400, Nth=1024):
    nu = 2.0 / gc.RE
    fn, kap = exact_fns(nu)
    print(f"[mms] size {size} R {gc.RDOM} r_d {r_d} nu {nu:.5f} kap {kap:.3f}  Mbig {Mbig} Nth {Nth}", flush=True)
    for label, Msz, n, m0, erfc_ in cfgs:
        S = ",".join([size.split(",")[0], size.split(",")[1], str(Msz), size.split(",")[3]])
        t0 = time.time()
        H = gh.HermSpace(S, r_d, n, float(os.environ.get("MMS_S", "0.8")), m0, Nth=Nth, erfcol=erfc_, Mb=Msz)
        exf = lambda ch: {k: np.concatenate([np.zeros((H.K,) + v.shape), v[None], np.zeros((H.K,) + v.shape)])
                          for k, v in exact_fields(fn, kap, ch["r"], ch["th"]).items()}
        vo, vr = rows_outer(H, exf, Mbig, visc_only=True)
        eo, er = rows_outer(H, exf, Mbig)
        c, d = fit(H, fn, kap)
        fo, fr = rows_outer(H, lambda ch: H.outer_fields(c, d, ch), Mbig)
        nunk = (2 * m0 + 1) * H.no + (len(H.ak[0]) * H.no if H.na else 0)
        print(f"[mms] {label:18s} outer unknowns/harmonic {nunk:5d} (ang {2*m0+1+len(H.ak[0]) if H.na else 2*m0+1:4d}) | "
              f"floor own {np.linalg.norm(eo)/np.linalg.norm(vo):.1e} rich {np.linalg.norm(er)/np.linalg.norm(vr):.1e} | "
              f"fit own {np.linalg.norm(fo)/np.linalg.norm(vo):.1e} rich {np.linalg.norm(fr)/np.linalg.norm(vr):.1e}  "
              f"({time.time()-t0:.0f}s)", flush=True)


if __name__ == "__main__":
    size = sys.argv[1] if len(sys.argv) > 1 else "12,6,24,2"
    r_d = sys.argv[2] if len(sys.argv) > 2 else "~31.7"
    gc.set_re(float(os.environ.get("GAL_RE", "65")))
    Mi = int(os.environ.get("MMS_MIN", "200"))     # inner band of the r_d-node dofs (they carry the wake AT r_d)
    cfgs = [("Fourier M=%d" % Mi, Mi, 0, Mi, False), ("Fourier M=%d" % (2 * Mi), 2 * Mi, 0, 2 * Mi, False),
            ("F8+H20+erf", Mi, 20, 8, True), ("F8+H30+erf", Mi, 30, 8, True), ("F8+H40+erf", Mi, 40, 8, True)]
    sel = os.environ.get("MMS_CFG")
    if sel:
        cfgs = [c for c in cfgs if c[0] in sel.split(";")]
    run(size, r_d, cfgs, Mbig=int(os.environ.get("MMS_MBIG", "400")), Nth=int(os.environ.get("MMS_NTH", "1024")))
