"""EPSILON-SCALING ARBITER for the sign of u20 (hence of the Landau coefficient ell).

WHY THIS EXISTS. nf_seed.second_order solves A u2k = +N_k. That sign is the one nf_seed itself records
getting wrong once ("an earlier hand attempt used -N_0 ... the sign was wrong"), and every downstream
conclusion -- supercritical vs subcritical, the saturation amplitude, the Stage C seed -- flips with it.
The mean-flow eigenvalue-shift test cannot arbitrate because it INHERITS u20's sign.

THE TEST. Build the two-term expansion and measure how the TRUE orbit residual scales:
    PSI[0] = PSI0 + s eps^2 p20,  OM[0] = OM0 + s eps^2 o20,  D = D0 + s eps^2 d20
    PSI[1] = eps V_ps,            OM[1] = eps V_om
    PSI[2] = s eps^2 p22,         OM[2] = s eps^2 o22,         Omega = Om0
With the CORRECT sign s=+1 the O(eps^2) terms cancel at harmonics 0 and 2 and the residual there is
O(eps^4); with s=-1 they double and it stays O(eps^2). Harmonic 1 carries an O(eps) term proportional to
the growth rate sigma (nonzero away from the exact Hopf point), so k=0 and k=2 are the diagnostic blocks.

WHY THE FIRST ATTEMPT WAS INVALID. It called residual.resid with outer_data=None and NOTHING ELSE, but
nf_seed._bordered builds u20 against an operator that has the OSEEN OUTER ROWS patched in plus the drag
bordering. Different operator => u20 did not cancel anything, both signs gave exponent ~2.0, and a
constant baseline |R| ~ 13.7 swamped the measurement. Here the assembly is copied from run_orbit.F:
resid(), then the outer rows OVERWRITTEN by oseen_rows.apply_outer_k for every k, plus the drag row.
"""
import numpy as np, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def residual_blocks(g, M, PSI, OM, Om, K, nu, OS, D):
    """run_orbit.F's residual, without the phase condition: PDE blocks with Oseen outer rows, + drag row."""
    from residual import resid
    import oseen_rows
    oidx = OS['outer']
    R = resid(g, M, PSI, OM, Om, K, nu, None, None)
    blocks = []
    for k in range(K+1):
        Rp = R[k][0].copy(); Ro = R[k][1].copy()
        Rp[oidx], Ro[oidx] = oseen_rows.apply_outer_k(g, M, PSI[k], OM[k], OS, D, k)
        blocks.append((Rp, Ro))
    drag = oseen_rows.drag_row(g, M, OM[0], OS, D, nu)
    return blocks, drag


def scan(g, M, nu, PSI0, OM0, D0, V_ps, V_om, p20, o20, d20, p22, o22, Om0, OS,
         eps=(5e-4, 1e-3, 2e-3, 4e-3)):
    Z = np.zeros_like(OM0)
    def blocks(e, s):
        PSI = [PSI0 + s*e*e*p20, e*V_ps, s*e*e*p22]
        OM  = [OM0  + s*e*e*o20, e*V_om, s*e*e*o22]
        D   = D0 + s*e*e*d20
        return residual_blocks(g, M, PSI, OM, Om0, 2, nu, OS, D)
    base, dbase = residual_blocks(g, M, [PSI0, Z, Z], [OM0, Z, Z], Om0, 2, nu, OS, D0)
    out = {}
    for s in (+1.0, -1.0):
        rows = []
        for e in eps:
            B, dr = blocks(e, s)
            n0 = np.linalg.norm(np.concatenate([(B[0][0]-base[0][0]).ravel(),
                                                (B[0][1]-base[0][1]).ravel(), [dr-dbase]]))
            n2 = np.linalg.norm(np.concatenate([(B[2][0]-base[2][0]).ravel(),
                                                (B[2][1]-base[2][1]).ravel()]))
            rows.append((e, n0, n2))
        out[s] = rows
    return out, float(np.linalg.norm(np.concatenate([base[0][0].ravel(), base[0][1].ravel()])))
