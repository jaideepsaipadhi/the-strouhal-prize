"""gal_seed_hopf.py -- Galerkin seed from the steady flow + the unstable (Hopf) eigenmode.

Added by the integration pass (77_GALERKIN_PIPELINE.md sec.3): a seed that lives in THIS
discretisation (same residual, same closure), for when no external orbit is in the Newton basin
(the sandbox spec orbit orbit65_N24_Np25_K2.npy is not: psi reaches 5x the free stream).

  1. steady symmetric flow: Newton on the k = 0 Fix(S) block (exact Jacobian = gal_jac.block(0,0)).
  2. k = 1 time-mean block A(Om) = A0 + Om*B1 (affine in Om up to the far-field row symbol, which is
     evaluated at the current Om guess and iterated twice): generalised eigenproblem A0 v = -s B1 v,
     s = Om - i g; pick the S-compatible mode with the largest growth g > 0.
  3. c = c_st + eps (v e^{i tau} + cc), eps from a 1-D scan minimising |R| (then Om from s).
Output npz {c (2K+1, 2M+1, n), Omega, Cd_steady, growth} -> `gal_bc.py seed2x` as usual.

CLI:  GAL_RE=50 python3 gal_seed_hopf.py --size 6,8,16,2 --out seed.npz
"""
import argparse, sys, os, time
import numpy as np
import scipy.linalg as sla
import scipy.sparse.linalg as spla

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import gal_core as gc, gal_jac as J, gal_fourier as gf, gal_bc


def steady(E, p, M, tol=1e-11, maxit=30, log=print):
    s = f"{E},{p},{M},0"
    C = gc._core_for(s)
    c = np.zeros((1, 2 * M + 1, C.n), complex)
    for it in range(maxit):
        R = C.residual(c, 0.0)
        nr = np.linalg.norm(gf.pack(R, -1))
        log(f"[hopf] steady it {it} |R|={nr:.3e}")
        if nr < tol:
            break
        d = spla.splu(J.block(C, c, 0.0, 0, 0).tocsc()).solve(-R[0].ravel()).reshape(2 * M + 1, C.n)
        c = c + gf.P_S(gf.make_real(d[None]), -1)
    Cd = float(np.real(gal_bc.drag_functional(C.basis, c, C.nu)[0][0]))
    return c[0], Cd


def hopf_mode(E, p, M, K, c0, Om=0.8, log=print):
    s = f"{E},{p},{M},{K}"
    C = gc._core_for(s)
    c = np.zeros((2 * K + 1, 2 * M + 1, C.n), complex)
    c[K] = c0
    wprev = None
    for _ in range(3):
        # A(Om) is affine in Om except the far-field rows: difference quotient at the current guess
        Aa = J.block(C, c, Om, 1, 1).toarray()
        Ab = J.block(C, c, Om + 1e-3, 1, 1).toarray()
        B1 = (Ab - Aa) / 1e-3
        A0 = Aa - Om * B1
        w, V = sla.eig(A0, -B1)
        ok = np.isfinite(w) & (np.abs(w) < 5) & (w.real > 0.05)
        best, bi = -1e9, None
        for i in np.nonzero(ok)[0]:
            v = V[:, i].reshape(2 * M + 1, C.n)
            # S-compatibility at k = 1 (psi parity -1): c[1,-m] = +c[1,m]
            sym = np.linalg.norm(v - v[::-1]) / np.linalg.norm(v)
            g = -w[i].imag
            # first pass: most unstable S-mode with Om < 2; later passes: track the previous eigenvalue
            score = g if wprev is None else -abs(w[i] - wprev)
            if sym < 1e-6 and (wprev is not None or w[i].real < 2.0) and score > best:
                best, bi = score, i
        wprev = w[bi]
        best = -w[bi].imag
        if bi is None:
            raise RuntimeError("no S-compatible eigenmode found")
        Om = float(w[bi].real)
        log(f"[hopf] mode: Om={Om:.6f} growth={best:.3e}")
    v = V[:, bi].reshape(2 * M + 1, C.n)
    return v / np.abs(v).max(), Om, best


def build(size, eps_list=None, log=print):
    E, p, M, K = [int(t) for t in size.split(",")]
    cache = os.environ.get("GAL_HOPF_CACHE")
    if cache and os.path.exists(cache):
        z = np.load(cache); c0, Cd, v, Om, g = z["c0"], float(z["Cd"]), z["v"], float(z["Om"]), float(z["g"])
    else:
        c0, Cd = steady(E, p, M, log=log)
        log(f"[hopf] steady Cd={Cd:.8f}")
        v, Om, g = hopf_mode(E, p, M, K, c0, log=log)
        if cache:
            np.savez(cache, c0=c0, Cd=Cd, v=v, Om=Om, g=g)
    C = gc._core_for(size)
    best = None
    # eps = 0 is the steady solution (trivial branch): minimise |R(eps)|/eps instead, i.e. the eps at which
    # the nonlinear saturation best cancels the linear growth term (Landau balance, crude)
    for eps in (eps_list or list(np.geomspace(1e-3, 3.0, 25))):
        c = np.zeros((2 * K + 1, 2 * M + 1, C.n), complex)
        c[K] = c0
        c[K + 1] = eps * v
        c[K - 1] = eps * np.conj(v[::-1])
        c = gf.P_S(gf.make_real(c), -1)
        nr = np.linalg.norm(gf.pack(C.residual(c, Om), -1)) / eps
        if best is None or nr < best[0]:
            best = (nr, eps, c)
    log(f"[hopf] eps scan: best eps={best[1]:.3e} |R|/eps={best[0]:.3e}")
    return best[2], Om, Cd, g


def _zone_refuse(argv=None):
    """ZONE_SPEC sec.6/7 (v93): seeds are built single-zone and prolonged by gal_newton.prolong_gal.
    GAL_ZONE set (not '', '0') or a Z token (not Z0) in argv -> exit 6."""
    import os as _os, re as _re, sys as _sys
    z = _os.environ.get("GAL_ZONE", "").strip()
    args = _sys.argv[1:] if argv is None else list(argv)
    tok = any(_re.fullmatch(r"Z(?!0$).+", t) for a in args for t in str(a).replace(" ", "").split(","))
    if z not in ("", "0") or tok:
        print("zone: seed builders are single-zone only; build at M_out without GAL_ZONE and prolong with gal_newton",
              file=_sys.stderr)
        _sys.exit(6)

def main(argv=None):
    _zone_refuse(argv)
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--size", required=True, help="E,p,M,K (K >= 1)")
    ap.add_argument("--out", required=True)
    ap.add_argument("--eps", type=float, default=None, help="mode amplitude (default: scan)")
    a = ap.parse_args(argv)
    t = time.time()
    c, Om, Cd, g = build(a.size, None if a.eps is None else [a.eps])
    np.savez(a.out, c=c, Omega=Om, Cd_steady=Cd, growth=g, Re=gc.RE)
    print(f"[hopf] wrote {a.out}: Omega={Om:.8f} St={Om/np.pi:.6f} steady Cd={Cd:.6f} Re={gc.RE:g} ({time.time()-t:.0f}s)")


if __name__ == "__main__":
    main()
