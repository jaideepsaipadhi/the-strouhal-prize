"""Compute the Landau coefficient at the discrete Hopf point and predict the branch.

Usage:  python3 run_landau.py steadyO_<Rn>_<E>_<J>_<M>_Re<NN>.npz [more states ...]

Run it on a state at or just above the discrete Re_c (the ladder brackets it in [20,30]).

OUTPUT, and what each line is for:
  * sign of Re(ell)  -- SUPERCRITICAL vs SUBCRITICAL. This is a GO/NO-GO for the whole Stage C plan:
    everything we have designed assumes a small stable orbit exists just above Re_c. If the discrete
    operator is subcritical there is no such orbit and Stage C must be anchored at a FOLD instead.
  * A(Re)   -- the saturation amplitude, so Newton is seeded at the right SIZE instead of discovering it.
  * Om(Re)  -- the nonlinear frequency, so it is seeded with the right PERIOD.

AMPLITUDE CONVENTION: V is normalised to max|V_om| = 1, so the reported A is the peak vorticity amplitude
of the fundamental harmonic. Feed that number to run_orbit as its seed amplitude.

CAVEAT STATED UP FRONT: Stuart-Landau is an expansion about onset. At Re = 50 the discrete operator sits at
(Re - Re_c)/Re_c ~ 1.06, far outside the asymptotic regime, so A(50) is a SCALE, not a prediction. Its job
is to put Newton in the right basin; pseudo-arclength continuation, not this formula, carries the branch.
"""
import numpy as np, scipy.sparse as sp, scipy.sparse.linalg as spla, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grid import Grid, WA
from symmetry import embed
import oseen_rows, nf3
from pencil import build_Jr_Br
from nf_seed import second_order

ST_LO, ST_HI = 0.10, 0.16

def leading_mode(Jr, Br, sigma=0.0+0.42j, nev=6, v_ref=None):
    lu = spla.splu((Jr - sigma*Br).tocsc())
    OP = spla.LinearOperator(Jr.shape, dtype=complex, matvec=lambda x: lu.solve(Br @ x))
    mu, V = spla.eigs(OP, k=nev, which='LM', v0=np.ones(Jr.shape[0], complex),
                      ncv=min(Jr.shape[0], 60), tol=1e-12, maxiter=20000)
    lams = sigma + 1.0/mu
    best = None
    for i, lam in enumerate(lams):
        St = abs(lam.imag)/np.pi
        if not (ST_LO <= St <= ST_HI): continue
        r = np.linalg.norm(Jr@V[:,i] - lam*(Br@V[:,i]))/max(np.linalg.norm(Jr@V[:,i]),1e-300)
        if r > 1e-8: continue
        if v_ref is not None:
            # track the BRANCH by eigenvector overlap, not by largest growth: selecting on growth lets
            # the mode jump, which is what made the first mean-flow table non-monotonic.
            ov = abs(np.vdot(v_ref, V[:,i]))/(np.linalg.norm(v_ref)*np.linalg.norm(V[:,i]))
            if best is None or ov > best[4]: best = (lam, V[:,i], r, St, ov)
        else:
            if best is None or lam.real > best[0].real: best = (lam, V[:,i], r, St, 0.0)
    return best

def main(fn):
    f = np.load(fn)
    Rn=float(f['Rn']); E=int(f['E']); J=int(f['J']); M=int(f['M']); Re=float(f['Re']); nu=2.0/Re
    g = Grid(Rn=Rn, E=E, J=J, Nphi=4*M+2, a=WA); nm=2*M+1; NR=g.NR; n=NR*nm
    PSI0, OM0 = f['psi'], f['om']
    Jr, Br = build_Jr_Br(f)
    got = leading_mode(Jr, Br)
    if got is None: print('%s: no Strouhal-band eigenpair' % fn); return
    lam, v, res, St = got[0], got[1], got[2], got[3]
    Om0 = lam.imag; sigma = lam.real
    # reduced -> full fields
    Se, nr1 = embed(1, M, NR); S2 = sp.block_diag([Se, Se]).tocsr()
    full = S2 @ v[:-1]
    V_ps = full[:n].reshape(NR, nm); V_om = full[n:2*n].reshape(NR, nm)
    s = np.max(np.abs(V_om));  V_ps, V_om = V_ps/s, V_om/s          # max|V_om| = 1
    W, lamW, resW = nf3.adjoint_eigvec(Jr, Br, lam)
    from symmetry import project
    Pe, _ = project(1, M, NR); P2 = sp.block_diag([Pe, Pe]).tocsr()
    OS = oseen_rows.build(g, M, nu)
    p20, o20, p22, o22, d20 = second_order(g, M, PSI0, OM0, V_ps, V_om, Om0, nu, OS, W=M)   # FULL bandwidth: W=16 truncation
                                              # left an O(eps^2) residue that masked the sign test
    ell, num, den = nf3.landau(g, M, V_ps, V_om, p20, o20, p22, o22, W, v, P2, Br)
    print('=== %s ===' % os.path.basename(fn))
    print('  Re=%g  M=%d  Rn=%g   lam = %+.6e %+.6ej   St=%.4f  (eig res %.1e, adj res %.1e)'
          % (Re, M, Rn, sigma, Om0, St, res, resW))
    print('  |<W,Br v>| = %.3e  (reduced-space pairing; ~0 would mean a defective mode)' % abs(den))
    print('  |u20|max / |V|max = %.3e   (nf_seed measured ~173 on the toy grid)'
          % (np.max(np.abs(o20))/np.max(np.abs(V_om))))
    print('  ell = %+.6e %+.6ej' % (ell.real, ell.imag))
    print('  --- both sign conventions (residual.py carries the quadratic with a MINUS) ---')
    for tag, e in (('+R1 (as computed)', ell), ('-R1 (residual convention)', -ell)):
        A_, Om_, verdict_ = nf3.predict(e, sigma, Om0)
        extra = ('   A = %.5e  Omega = %.6f' % (A_, Om_)) if A_ else ''
        print('    %-26s ell = %+.4e %+.4ej   %s%s' % (tag, e.real, e.imag, verdict_, extra))
    # CONVENTION-FREE arbiter: does the mean-flow distortion stabilise or destabilise?
    slope, tbl, spread = nf3.meanflow_shift(build_Jr_Br, f, p20, o20, leading_mode, v_ref=v)
    print('  --- mean-flow eigenvalue shift (bypasses all sign conventions) ---')
    print('      %8s %10s %14s %14s %14s %8s' % ('rel','delta','sigma(+)','sigma(-)','slope','overlap'))
    for r, d, sp_, sm_, sl_, ov_ in tbl:
        print('      %8.1e %10.2e %+14.6e %+14.6e %+14.6e %8.4f' % (r, d, sp_, sm_, sl_, ov_))
    print('    slope spread across deltas = %.2f  %s' % (spread,
          '(consistent -> linear response)' if spread < 0.2 else '(INCONSISTENT -> not linear, distrust)'))
    print('    d sigma/d delta = %+.6e  ->  %s' % (slope,
          'STABILISING: SUPERCRITICAL, so Re(ell) < 0' if slope < 0 else
          'DESTABILISING: SUBCRITICAL' if slope > 0 else 'inconclusive'))
    if slope < 0 and sigma > 0:
        A_mf = np.sqrt(-sigma/slope)
        print('    independent amplitude estimate A ~ sqrt(-sigma/slope) = %.5e' % A_mf)
        for tag, e in (('+R1', ell), ('-R1', -ell)):
            A_, _, _ = nf3.predict(e, sigma, Om0)
            if A_: print('      vs Landau[%s] A = %.5e   ratio %.3f' % (tag, A_, A_/A_mf))
    om_scale = float(np.max(np.abs(OM0)))
    for tag, e in (('+R1', ell), ('-R1', -ell)):
        A_, _, _ = nf3.predict(e, sigma, Om0)
        if A_:
            r_ = A_/om_scale
            print('  plausibility[%s]: A/|om0|max = %.2e  %s' % (tag, r_,
                  'OK' if 1e-2 < r_ < 1e2 else 'IMPLAUSIBLE -- coefficient suspect'))
    print('  NOTE: run this AT the Hopf point (Re_c bracket) and on a RESOLVED grid. At Re far above onset'
          '\n        the Stuart-Landau expansion is invalid, and M=28 is known bad (drag 3.22 vs 1.42).')
    return ell, Om0, sigma, Re

if __name__ == '__main__':
    for fn in sys.argv[1:]:
        try: main(fn)
        except Exception as e: print('%s: FAILED %s' % (fn, e))
