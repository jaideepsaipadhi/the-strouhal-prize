#!/usr/bin/env python3
"""59 -- energy-norm time tail GP-E: thresholds K_E, inverse constants, gluing constants.
Float, INDICATIVE (sups ASSUMED, as in 46/47). Run: python3 scripts/ttail_KE.py > scripts/ttail_KE.log  (~1-3 min)

Quadratic-form method (59 §2): unknown magnitudes v = (x, y, z) = (||Δv||, ||∇v||, ||v||) of the
(time-weighted, w_k = |k|^alpha) block {|k| >= K}.  The pairing identities of 59 §2 give
    Q(v) := sum good_i v_i^2 - sum bad_ij v_i v_j  <=  ||w f|| * (l . v),
with Q >= v^T M v (bad coefficients >= 0, v >= 0).  q := 1 - lambda_min(D^-1/2 M D^-1/2),
D = diag(good).  Solution bounds: max e.v over the ellipsoid v^T M v <= l.v.
"""
import numpy as np, itertools, sys

nu, Om = 2/65, 0.42

def form_E(K, G, Gs, CU, Cosc, Gosc, lam, s0, s2, alpha=0.5, lvl2=True):
    """levels 0 (+2 if lvl2) combined: lam*(Re2 + s2 Im2) + (Re0 + s0 Im0)."""
    d = (1+25/K)**alpha - 1 if alpha > 0 else 0.0          # weight commutator factor (59 §2.3)
    # indices x=0,y=1,z=2
    good = np.zeros(3); bad = np.zeros((3,3))
    # level 0, Re:  nu y^2 - Gs z^2 - d(Cosc y z + Gosc z^2)
    good[1] += nu
    bad[2,2] += Gs + d*Gosc; bad[1,2] += d*Cosc
    # level 0, Im (x s0): Om K z^2 - CU y z - G z^2 - d(Cosc y z + Gosc z^2)
    good[2] += s0*Om*K
    bad[1,2] += s0*(CU + d*Cosc); bad[2,2] += s0*(G + d*Gosc)
    if lvl2:
        # level 2, Re (x lam): nu x^2 - G y^2 - G z x - d(Cosc x y + Gosc z x)
        good[0] += lam*nu
        bad[1,1] += lam*G; bad[0,2] += lam*(G + d*Gosc); bad[0,1] += lam*d*Cosc
        # level 2, Im (x lam s2): Om K y^2 - CU (x+2y) y - G y^2 - G z x - d(...)
        good[1] += lam*s2*Om*K
        bad[0,1] += lam*s2*(CU + d*Cosc); bad[1,1] += lam*s2*(2*CU + G)
        bad[0,2] += lam*s2*(G + d*Gosc)
        l = np.array([lam*np.hypot(1,s2), 0.0, np.hypot(1,s0)])
        idx = [0,1,2]
    else:
        l = np.array([0.0, 0.0, np.hypot(1,s0)]); idx = [1,2]
    M = np.diag(good) - np.diag(np.diag(bad))
    for i,j in [(0,1),(0,2),(1,2)]:
        M[i,j] -= bad[i,j]/2; M[j,i] -= bad[i,j]/2
    M = M[np.ix_(idx,idx)]; Dg = good[idx]; l = l[idx]
    return M, Dg, l, idx

def qval(M, Dg):
    S = M/np.sqrt(np.outer(Dg,Dg))
    return 1 - np.linalg.eigvalsh(S)[0]

def bounds(M, l):
    Mi = np.linalg.inv(M); c = Mi@l/2; r = np.sqrt(l@Mi@l)/2
    return np.array([c[i] + r*np.sqrt(Mi[i,i]) for i in range(len(l))])

grid_l = np.logspace(-4, 0, 7); grid_s = np.logspace(-2.5, 1, 10)
from scipy.optimize import minimize

def best_q(K, P, lvl2=True, alpha=0.5):
    bq, bp = 9, None
    for lam in (grid_l if lvl2 else [0]):
        for s0 in grid_s:
            for s2 in (grid_s if lvl2 else [0]):
                M, Dg, l, _ = form_E(K, *P, lam, s0, s2, alpha, lvl2)
                q = qval(M, Dg)
                if q < bq: bq, bp = q, (lam, s0, s2)
    if lvl2:
        f = lambda p: qval(*form_E(K, *P, *np.exp(p), alpha, lvl2)[:2])
        r = minimize(f, np.log(bp), method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-5, maxiter=400))
        if r.fun < bq: bq, bp = r.fun, tuple(np.exp(r.x))
    return bq, bp

def K_of_q(P, qt, lvl2=True, alpha=0.5):
    lo, hi = 14, 4000
    if best_q(hi, P, lvl2, alpha)[0] > qt: return None
    while hi - lo > 1:
        m = (lo+hi)//2
        if best_q(m, P, lvl2, alpha)[0] <= qt: hi = m
        else: lo = m
    return hi

def consts_E(K, P, lvl2=True, alpha=0.5):
    """best (smallest) y and z bounds per unit ||wf|| at K, over parameters with q<1"""
    best = {}
    for lam in (grid_l if lvl2 else [0]):
        for s0 in grid_s:
            for s2 in (grid_s if lvl2 else [0]):
                M, Dg, l, idx = form_E(K, *P, lam, s0, s2, alpha, lvl2)
                if np.linalg.eigvalsh(M)[0] <= 0: continue
                b = bounds(M, l)
                for n, i in zip(idx, range(len(idx))):
                    key = 'xyz'[n]
                    if b[i] < best.get(key, 1e99): best[key] = b[i]
    return best

def consts_T(K, Lam, G, CU):
    """spatial tail T at harmonic >= K (level 2, element Poincare Lam), per unit ||f||.
    pess: 47's 1/(nu(1-q2)); kOm: Re2 + s Im2 combined (59 §4.2)."""
    q2 = G*(1/Lam**2 + 1/Lam**2)/nu
    D = 1/(nu*(1-q2)) if q2 < 1 else np.inf
    pess = dict(x=D, y=D/Lam, z=D/Lam**2, q2=q2)
    by, bz = np.inf, np.inf
    for s in grid_s:
        for th in [0.3,0.5,0.7,0.9]:
            # Re: nu x^2 - G y^2 - G x y/Lam ; Im*s: Om K y^2 - CU(x+2y)y - G y^2 - G x y/Lam
            A11 = nu; A22 = s*Om*K - G - s*(2*CU + G); A12 = -(G/Lam + s*(CU + G/Lam))/2
            M = np.array([[A11,A12],[A12,A22]])
            if np.linalg.eigvalsh(M)[0] <= 0: continue
            b = bounds(M, np.array([np.hypot(1,s), 0.0]))
            by = min(by, b[1], b[0]/Lam); bz = min(bz, min(b[1], b[0]/Lam)/Lam)
    return pess, dict(y=by, z=bz)

if __name__ == '__main__':
    print(f"nu={nu:.5f} Omega={Om}  (59 ttail_KE.py; INDICATIVE, sups ASSUMED)")
    # --- 1. level-0 closed form (alpha = 0): q0(K) = (G + CU sqrt(Gs/nu))/(Om K)
    print("\n[1] level-0 closed form, alpha=0: K0(q) = (G + CU*sqrt(Gs/nu))/(q*Om)")
    for G in [2.5, 5.5, 11.22, 15, 20]:
        for Gs, CU in [(G, 1.75), (G/2, 1.75), (G, 2.1)]:
            c = G + CU*np.sqrt(Gs/nu)
            print(f"  G={G:6.2f} Gs={Gs:6.2f} CU={CU:4.2f}:  K0(1)={c/Om:6.1f}  K0(1/2)={2*c/Om:6.1f}")
    # --- 2. combined level 0+2, alpha = 1/2 (design)
    print("\n[2] level 0+2, alpha=1/2, optimised (lam,s0,s2): K_E(q<=1/2), K_E(q<=3/4)")
    rows = []
    for G in [2.5, 5.5, 11.22, 15, 20]:
        for Gs, CU, Cosc in [(G, 1.75, 0.25), (G/2, 1.75, 0.25), (G, 2.1, 0.5)]:
            P = (G, Gs, CU, Cosc, G/2)
            K2 = K_of_q(P, 0.5); K34 = K_of_q(P, 0.75)
            K2a0 = K_of_q(P, 0.5, alpha=0.0)
            rows.append((G, Gs, CU, Cosc, K2, K34, K2a0))
            print(f"  G={G:6.2f} Gs={Gs:6.2f} CU={CU:4.2f} Cosc={Cosc:4.2f}:  K_E(1/2)={K2}  K_E(3/4)={K34}   [alpha=0: K_E(1/2)={K2a0}]")
    # --- 3. constants at the design point, and gluing
    print("\n[3] inverse constants and gluing at K_E(1/2) (design rows)")
    for G, Gs, CU, Cosc in [(5.5, 5.5, 1.75, 0.25), (5.5, 2.75, 1.75, 0.25), (11.22, 11.22, 1.75, 0.25), (5.5, 5.5, 2.1, 0.5), (11.22, 11.22, 2.1, 0.5)]:
        P = (G, Gs, CU, Cosc, G/2)
        KE = K_of_q(P, 0.5)
        cE = consts_E(KE, P)
        Cp, Gp = Cosc/2, G/4           # one-sided band sums (59 §4.1): C+ = Cosc/2, G+ = Gosc/2
        eE = Cp*cE['y'] + Gp*cE['z']
        print(f"  G={G} Gs={Gs} CU={CU} Cosc={Cosc}: K_E={KE}  x_E={cE['x']:.3g} y_E={cE['y']:.3g} z_E={cE['z']:.3g}  (per ||wf||);  E-side band factor e_E=C+ y+G+ z={eE:.3g}")
        for q2t in [0.3, 0.5]:
            Lam = np.sqrt(2*G/(nu*q2t))   # element-local wall element, 47 q2 = 2G/(nu Lam^2)
            pe, kt = consts_T(KE-25, Lam, G, CU)
            eTp = Cp*pe['y'] + Gp*pe['z']; eTk = Cp*kt['y'] + Gp*kt['z']
            print(f"     T band (K_T={KE-25}, Lam={Lam:5.1f}, q2={pe['q2']:.2f}): pess y={pe['y']:.3g} -> loop={eTp*eE:.3g} | kOm y={kt['y']:.3g} z={kt['z']:.3g} -> loop={eTk*eE:.3g}")
        # core loop per unit kappa'_c * kappa_grad
        print(f"     core<->E Schur per unit (kappa'_c*kappa_grad): z_E*C+ = {cE['z']*Cp:.3g};  per unit (kappa'_c*kappa_0): z_E*G+ = {cE['z']*Gp:.3g}")
        # Z2 E x E (alpha=1/2) constants
        S = 2*sum(k**-1.5 for k in range(KE, 200000))
        cL4 = 2**-0.25*(Om*nu)**-0.25*np.sqrt(S)
        print(f"     Z2 ingredients: sum_{{|k|>=K_E}}|k|^-3/2 = {S:.4g};  l1 L4 factor c_L4 = {cL4:.3g}")
        # overlap decay rate (INDICATIVE): nu b^2 + CU b <= Om K/4
        b = (-CU + np.sqrt(CU**2 + nu*Om*KE))/(2*nu)
        print(f"     overlap decay rate beta_E = {b:.3g}  (e^(-beta*delta): delta=1 -> {np.exp(-b):.2e}, delta=2 -> {np.exp(-2*b):.2e})")
