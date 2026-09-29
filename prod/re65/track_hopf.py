"""Track the Karman mode down in Re until its growth rate crosses zero.

WHY THIS IS CHEAP (the mathematics, done up front):

 1. The mode is already IDENTIFIED, analytically, by its frequency. With the orbit normalised to
    period 2*pi in tau, diameter d=2 and U=1, the Strouhal number is exactly

        St = f d / U = (Omega/2pi)(2)/1 = Omega/pi.

    The modes Stage B already returns give St = 0.1294 / 0.1290 / 0.1282 at Re = 46/48/50, against a
    literature 0.12-0.13 for a cylinder in that range. That is a 2% match. It IS the Karman mode.
    So there is no spectrum to scan -- no sigma grid over growth x frequency, no rejection filter on
    eigenvector structure. That whole search is deleted.

 2. What is wrong is the GROWTH RATE, not the identity: sigma = +0.048 where the literature slope
    dsigma/dRe ~ 0.0035 with Re_c ~ 47 predicts ~0.01, and our slope is 6.4e-4, 5x too small -- while
    the frequency is right to 2%. Growth inflated, frequency untouched, is the signature of a
    reflecting outer boundary trapping energy that should radiate; and the DtN is independently known
    to be ~23% wrong in the wake. So the DISCRETE operator has its own Re_c, well below the true one.

 3. That discrete Re_c is BRACKETED by measurements we already have: stable at Re=20 (all eight modes),
    unstable at Re=46 (+0.0458). Bisection on [20,46] to +-0.8 is five eigensolves.

 4. Each solve is shifted by the PREVIOUS eigenvalue, so ARPACK starts inside the right cluster and the
    eigenvector from the previous Re seeds v0. That is the difference between converging in a handful
    of Arnoldi iterations and not converging at all.

 5. The steady states are FREE: run_steady2's continuation schedule already passes through
    Re = 2, 5, 10, 20, 30, 40 and now saves each one, so one Stage A run supplies the entire ladder.

Acceptance test at every Re -- a candidate is the Karman mode only if
    (a) ||Jv - lam Bv|| / ||Jv||  <  1e-8      (it is genuinely an eigenpair), and
    (b) St = Omega/pi  in  [0.10, 0.16]        (it is the shedding branch, not a wall mode),
and we additionally report the overlap with the previous eigenvector, which must stay near 1 for the
branch to be the same branch.
"""
import os, sys, glob, numpy as np, scipy.sparse.linalg as spla
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

ST_LO, ST_HI = 0.10, 0.16
RESID_TOL    = 1e-8

def strouhal(Om):
    return abs(Om)/np.pi

def accept(lam, resid):
    St = strouhal(lam.imag)
    return (resid < RESID_TOL) and (ST_LO <= St <= ST_HI), St

def solve_at(Jr, Br, sigma, v0=None, nev=6):
    """Manual shift-invert. B is singular (zero on psi rows and every BC/matching row), so
    eigs(J, M=B, sigma=...) is INVALID -- it needs M positive definite, and measured residuals from
    that route ran 8.4e-2 to 1.0, i.e. it returned no eigenpairs at all."""
    lu = spla.splu((Jr - sigma*Br).tocsc())
    OP = spla.LinearOperator(Jr.shape, dtype=complex, matvec=lambda x: lu.solve(Br @ x))
    if v0 is None: v0 = np.ones(Jr.shape[0], dtype=complex)
    ncv = min(Jr.shape[0], max(8*nev, 60))
    mu, V = spla.eigs(OP, k=nev, which='LM', v0=v0, ncv=ncv, tol=1e-12, maxiter=20000)
    lams = sigma + 1.0/mu
    out = []
    for i, lam in enumerate(lams):
        v = V[:, i]
        r = np.linalg.norm(Jr@v - lam*(Br@v)) / max(np.linalg.norm(Jr@v), 1e-300)
        out.append((lam, v, r))
    return out

def pick(cands, vprev):
    """Among accepted candidates prefer the one with largest overlap with the previous eigenvector;
    with no previous vector, prefer the largest growth rate inside the Strouhal band."""
    good = []
    for lam, v, r in cands:
        ok, St = accept(lam, r)
        if ok: good.append((lam, v, r, St))
    if not good: return None
    if vprev is None:
        return max(good, key=lambda t: t[0].real)
    def ov(v):
        return abs(np.vdot(vprev, v))/(np.linalg.norm(vprev)*np.linalg.norm(v))
    return max(good, key=lambda t: ov(t[1]))

if __name__ == '__main__':
    from pencil import build_Jr_Br
    files = sorted(glob.glob(os.environ.get('GLOB', 'steadyO_20_6_12_56_Re*.npz')))
    if not files:
        print('no steady states found; run Stage A first (it now saves every schedule step)'); sys.exit(1)
    rung = []
    for f in files:
        d = np.load(f)
        rung.append((float(d['Re']), f))
    rung.sort()
    print('Re ladder: ' + ', '.join('%g'%r for r,_ in rung))
    print()
    print('%6s %14s %12s %9s %10s %9s' % ('Re','growth','Omega','St','resid','overlap'))
    vprev = None; lamprev = None; trace = []
    for Re, f in rung:
        Jr, Br = build_Jr_Br(np.load(f))
        sigma = lamprev if lamprev is not None else (0.0 + 0.40j)   # first shift from the Strouhal prediction
        got = pick(solve_at(Jr, Br, sigma, v0=vprev), vprev)
        if got is None:
            print('%6g   -- no candidate in the Strouhal band --' % Re); continue
        lam, v, r, St = got
        o = 1.0 if vprev is None else abs(np.vdot(vprev,v))/(np.linalg.norm(vprev)*np.linalg.norm(v))
        print('%6g %14.6e %12.6f %9.4f %10.2e %9.4f' % (Re, lam.real, lam.imag, St, r, o))
        trace.append((Re, lam.real)); vprev = v; lamprev = lam
    # bracket the crossing and report the discrete Re_c by linear interpolation on the bracket
    for (r0,s0),(r1,s1) in zip(trace, trace[1:]):
        if s0 < 0.0 <= s1:
            Rec = r0 + (r1-r0)*(-s0)/(s1-s0)
            print()
            print('  DISCRETE Re_c bracketed in [%g, %g], linear estimate Re_c = %.3f' % (r0, r1, Rec))
            print('  -> Stage C anchors here: seed the orbit at Re slightly above this with amp ~ 1e-3.')
            break
    else:
        print()
        print('  no sign change on this ladder -- extend it downward (Stage A at lower target Re).')
