"""Re_c ACROSS GRIDS BY EIGENVECTOR INTERPOLATION, WITH A CONVERGENCE GATE.

WHAT §79 GOT WRONG AND THIS FIXES. find_Rec started EVERY configuration with prev=None, so the first
eigen-solve on each grid selected by PROXIMITY to the shift 0.02+0.45j. That is the §65 bug operating
across grids instead of across Re, and it is why Re_c scattered 23.10..59.47 and Om_c 0.385..0.570 --
different grids landed on different branches. Eigenvector continuation was fixed WITHIN a grid and
never across grids.

THE FIX: carry the converged mode from one configuration to the next by BILINEAR INTERPOLATION in
(xi, phi) -- xi = ln r uniform on [0, ln R_n], phi uniform and periodic, the wake map a held fixed so
the phi grids are directly comparable. The interpolant becomes `prev` on the new grid, so overlap
selection works across grids exactly as it does across Re.

SECOND DEFECT, ALSO MINE: find_Rec printed whatever the secant last held, gated on nothing. It reported
"Re_c = 59.4656" where sigma = 4.6e-02 and Om = 0 (a REAL mode -- not a Hopf point at all), plus two
more at |s| ~ 1e-06. landau2.py has had an explicit gate all along; this adds the same one here.

AND THE PART I REFUSE TO HIDE: the anchor grid still needs a FIRST selection, and that is exactly where
the §65 bug lives. So stage 1 does not pick silently -- it PRINTS THE WHOLE SPECTRUM at the anchor at
three Reynolds numbers, so which mode is being followed is visible and checkable rather than asserted.
Upstream is already cleared: conv.py got C_D = 2.057 at Re=20 and 1.548 at Re=40 against literature
2.05/1.55, so nu = 2/Re is diameter-based and the BASE FLOW IS RIGHT. Any remaining error is linear.
"""
import sys, math, numpy as np
import steadyom, hopfom

AM = 0.75
GATE = 1e-7


def interp_mode(a_old, vec, a_new):
    """Move an eigenvector between grids: bilinear in (xi, phi), periodic in phi, clamped in xi."""
    no, nn = a_old.n, a_new.n
    out = np.zeros(2*nn + 1, complex)
    xo, po = a_old.xi, a_old.phi
    for blk in (0, 1):
        f = vec[blk*no:(blk+1)*no].reshape(a_old.Nr, a_old.Nt)
        g = np.zeros((a_new.Nr, a_new.Nt), complex)
        for i, x in enumerate(np.clip(a_new.xi, xo[0], xo[-1])):
            k = min(int((x - xo[0])/a_old.dxi), a_old.Nr - 2)
            t = (x - xo[k])/a_old.dxi
            for j, p in enumerate(a_new.phi):
                m = int(p/a_old.dphi) % a_old.Nt
                s = (p - m*a_old.dphi)/a_old.dphi
                m2 = (m + 1) % a_old.Nt
                g[i, j] = ((1-t)*((1-s)*f[k, m] + s*f[k, m2])
                           + t*((1-s)*f[k+1, m] + s*f[k+1, m2]))
        out[blk*nn:(blk+1)*nn] = g.ravel()
    out[-1] = vec[-1]
    return out


def mode_at(Nr, Nt, Rn, Re, prev=None, itmax=10, relax=0.6, tol=1e-11, nev=10, dump=False):
    a, psi, om, D0, _ = steadyom.solve(Nr, Nt, Rn, Re, verbose=False, amap=AM)
    if dump:
        import scipy.sparse.linalg as spla
        R = a.r[:, None]
        U1 = (steadyom.dth(psi, a)/R)*np.cos(a.T) - (-steadyom.dxi(psi, a.dxi)/R)*np.sin(a.T)
        U2 = (steadyom.dth(psi, a)/R)*np.sin(a.T) + (-steadyom.dxi(psi, a.dxi)/R)*np.cos(a.T)
        a.lam_e = 0.0; a.symbol()
        J = a.assemble(U1, U2, steadyom.dxi(om, a.dxi)/R, steadyom.dth(om, a)).tocsc()
        B = hopfom.Bmat(a)
        vals, _ = spla.eigs(J.tocsc(), k=nev, M=B, sigma=0.02+0.45j, which='LM')
        o = np.argsort(-vals.real)
        print("      spectrum at Re=%.1f : " % Re + " ".join(
            "%+.4f%+.4fi(St %.3f)" % (vals[q].real, vals[q].imag, abs(vals[q].imag)/np.pi)
            for q in o[:6]), flush=True)
    le, vec, _ = hopfom.modes(a, psi, om, 0.0, nev, 0.02+0.45j, prev=prev)
    for _ in range(itmax):
        new, vec, _ = hopfom.modes(a, psi, om, le, nev, 0.02+0.45j, prev=vec)
        st = abs(new - le); le = le + relax*(new - le)
        if st < tol: break
    return a, le, vec


def find_Rec(Nr, Nt, Rn, guess, seed, tag, half=8.0):
    """seed = (a_old, vec) carried from the previous configuration, or None at the anchor."""
    def M(Re, prev):
        a, le, v = mode_at(Nr, Nt, Rn, Re, prev)
        return a, le, v

    prev = None
    if seed is not None:
        a0, v0 = seed
        a_probe = steadyom.solve(Nr, Nt, Rn, guess, verbose=False, amap=AM)[0]
        prev = interp_mode(a0, v0, a_probe)

    lo, hi = max(guess - half, 6.0), guess + half
    a, slo, prev = M(lo, prev)
    a, shi, prev = M(hi, prev)
    n = 0
    while slo.real*shi.real > 0 and n < 3:
        n += 1
        if slo.real > 0: lo = max(lo - 14.0, 5.0); a, slo, prev = M(lo, prev)
        else:            hi = hi + 18.0;           a, shi, prev = M(hi, prev)
    if slo.real*shi.real > 0:
        print("   %-28s NO BRACKET  s(%.1f)=%+.5f  s(%.1f)=%+.5f" % (tag, lo, slo.real, hi, shi.real), flush=True)
        return None
    x0, y0, x1, y1 = lo, slo.real, hi, shi.real; le = shi
    for it in range(8):
        xm = x1 - y1*(x1 - x0)/(y1 - y0)
        a, le, prev = M(xm, prev); ym = le.real
        x0, y0, x1, y1 = x1, y1, xm, ym
        if abs(ym) < 1e-10: break
    if abs(y1) > GATE or abs(le.imag) < 1e-6:
        print("   %-28s *** GATE FAILED *** Re=%.4f |sigma|=%.2e Om=%.6f  -- NOT REPORTED"
              % (tag, x1, abs(y1), le.imag), flush=True)
        return None
    print("   %-28s Re_c = %9.4f   Om_c = %.6f   St = %.5f   |s| = %.1e"
          % (tag, x1, le.imag, le.imag/np.pi, abs(y1)), flush=True)
    return (x1, le.imag, a, prev)


print("=== STAGE 1: THE ANCHOR SPECTRUM (nothing is picked silently) ===", flush=True)
ANR, ANT, ARN = 53, 32, 32.0
for Re in (30.0, 45.0, 60.0):
    mode_at(ANR, ANT, ARN, Re, None, itmax=0, dump=True)

print("\n=== STAGE 2: ANCHOR Re_c  (Nr=%d Nt=%d R_n=%.0f) ===" % (ANR, ANT, ARN), flush=True)
anchor = find_Rec(ANR, ANT, ARN, 46.0, None, "ANCHOR")
if anchor is None:
    print("\nanchor failed the gate; nothing downstream is meaningful."); sys.exit()
rc0, om0, a0, v0 = anchor

print("\n=== STAGE 3: CARRY THE MODE ACROSS GRIDS ===", flush=True)
seed = (a0, v0); g = rc0; res = [(ANR, ANT, ARN, rc0, om0)]
for (nr, nt, rn) in ((66, 32, 32.0), (66, 40, 32.0), (80, 40, 48.0), (92, 40, 64.0)):
    out = find_Rec(nr, nt, rn, g, seed, "Nr=%3d Nt=%3d R_n=%4.1f" % (nr, nt, rn))
    if out is None: continue
    rc, omc, aN, vN = out
    res.append((nr, nt, rn, rc, omc)); seed = (aN, vN); g = rc

print("\n=== VERDICT ===", flush=True)
for nr, nt, rn, rc, omc in res:
    print("   %3dx%3d R_n=%4.1f   Re_c = %8.4f   St = %.5f" % (nr, nt, rn, rc, omc/np.pi), flush=True)
if len(res) >= 2:
    v = [r[3] for r in res]
    print("\n   spread = %.4f   over [%.4f, %.4f]   (literature Re_c ~ 46-47, St ~ 0.12)"
          % (max(v) - min(v), min(v), max(v)), flush=True)
    print("   §79 (no cross-grid continuation) spread was 36.37 over [23.10, 59.47].", flush=True)
