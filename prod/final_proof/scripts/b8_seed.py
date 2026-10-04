"""b8_seed.py -- small steady k = 0 seed for the B8 bordered-block test (90 sec.3b).

Damped Newton on the k = 0 Fix(S) Galerkin block (gal_core residual, gal_bc closure incl. drag elimination),
with Re continuation Re0 -> Re (the undamped gal_seed_hopf.steady diverges at Re = 65 on coarse sizes).
The result is only a SEED (a state about which the time-mean block is formed); nothing here is rigorous.

  python3 b8_seed.py --size 6,8,8 --re 65 --out seed.npz
"""
import argparse, os, sys, time
import numpy as np
import scipy.sparse.linalg as spla
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'gal'))
import gal_core as gc, gal_jac as J, gal_fourier as gf, gal_bc


def steady_cont(E, p, M, Re, Re0=10.0, nstep=16, tol=1e-10, maxit=15, log=print, save=None):
    c = c_ok = None; Re_ok = None
    for Rei in np.geomspace(Re0, Re, nstep):
        C = gc.Core(gc.make_basis(E, p), 0, M, nu=2.0 / Rei)
        c = np.zeros((1, 2 * M + 1, C.n), complex) if c_ok is None else c_ok.copy()
        for it in range(maxit):
            R = C.residual(c, 0.0); nr = np.linalg.norm(gf.pack(R, -1))
            log(f"[b8_seed]   Re={Rei:7.3f} it={it:2d} |R|={nr:.3e}")
            if nr < tol:
                break
            d = spla.splu(J.block(C, c, 0.0, 0, 0).tocsc()).solve(-R[0].ravel()).reshape(2 * M + 1, C.n)
            d = gf.P_S(gf.make_real(d[None]), -1)
            lam = 1.0
            while lam > 1e-3:                             # backtracking on |R|
                ct = c + lam * d
                if np.linalg.norm(gf.pack(C.residual(ct, 0.0), -1)) < (1 - 1e-4 * lam) * nr:
                    break
                lam /= 2
            c = ct
        if nr > 1e-8:
            log(f"[b8_seed] continuation stalled at Re={Rei:.3f}; keeping Re={Re_ok}"); break
        c_ok, Re_ok, nr_ok = c.copy(), Rei, nr
        log(f"[b8_seed] Re={Rei:7.3f} converged |R|={nr:.3e}")
        if save: np.savez(save, c0=c_ok[0], Re=Re_ok, res=nr_ok, size=f"{E},{p},{M}")
    C = gc.Core(gc.make_basis(E, p), 0, M, nu=2.0 / Re_ok)
    Cd = float(np.real(gal_bc.drag_functional(C.basis, c_ok, C.nu)[0][0]))
    return c_ok[0], Cd, nr_ok, C, Re_ok


if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--size', default='6,8,8'); ap.add_argument('--re', type=float, default=65.)
    ap.add_argument('--out', required=True); a = ap.parse_args()
    E, p, M = [int(s) for s in a.size.split(',')]
    t = time.time(); c0, Cd, nr, C, Rf = steady_cont(E, p, M, a.re, save=a.out)
    np.savez(a.out, c0=c0, Cd=Cd, res=nr, size=a.size, Re=Rf)
    print(f"[b8_seed] done Re={Rf:.3f} Cd={Cd:.8f} |R|={nr:.3e} n={C.n} t={time.time()-t:.1f}s")
