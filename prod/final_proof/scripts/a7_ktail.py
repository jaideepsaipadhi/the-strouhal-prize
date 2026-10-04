#!/usr/bin/env python3
"""A7 (doc 72 §4) -- time tail GP-E re-derived in the ONE pairing <L v, A w> (A = -P Delta, Stokes operator).
Float, INDICATIVE (sups ASSUMED as in 59).  Run: python3 scripts/a7_ktail.py > scripts/a7_ktail.log   (~3-5 min)

Unknowns (x, y, z) = (||w A v||, ||w grad v||, ||w v||)   [59 used x = ||w Delta v||].
Level 0 (tests w^2 v, -w^2 H v in V): unchanged from 59 §2.1 (pressure exact).
Level 2 (tests w^2 A v and w^2 H A v; both in H, so the equation's pressure drops EXACTLY):
  Re:  nu x^2 - G y^2 - (G + sigma) z x - d(Cosc x y + Gosc z x)
       [Re<(U.grad)v,-Delta v> >= -G y^2 (59); pressure-transport <(U.grad)v, grad pi_v> = -<v,(U.grad)grad pi_v>
        <= sigma z x  (72 Lemma P2), sigma = sup_m sigma_m tau_m from a7_pressure]
  Im:  s2 [Om K y^2 - C_U y x - G z x - d(Cosc x y + Gosc z x)]
       [direct Cauchy-Schwarz against A v: no D^2 lemma, no G y^2, no 2 C_U y^2]
Also run: variant '59+P' = 59's form with the pressure term sigma z x added to Re2 (isolates the two changes).
"""
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(__file__))
import ttail_KE as T
from a7_pressure import sigma as _sigma, gamma2 as _gamma2
from functools import lru_cache
gamma2 = lru_cache(None)(lambda m: float(_gamma2(m)))
sigma = lru_cache(None)(lambda m, G, CU: float(_sigma(m, G, CU)))
import mpmath as mp
nu, Om = T.nu, T.Om

def sig_sup(G, CU, ms=(1, 2, 3, 4, 5, 6, 8, 10, 15, 20, 30, 52, 100, 264)):
    best = 0
    for m in ms:
        g2 = float(gamma2(m)); s = float(sigma(m, G, CU))
        best = max(best, s*np.sqrt(g2/(1-g2)))
    return best

def form_A(K, G, Gs, CU, Cosc, Gosc, sig, lam, s0, s2, alpha=0.5, variant='A'):
    d = (1+25/K)**alpha - 1 if alpha > 0 else 0.0
    good = np.zeros(3); bad = np.zeros((3, 3))
    # level 0 (unchanged)
    good[1] += nu
    bad[2, 2] += Gs + d*Gosc; bad[1, 2] += d*Cosc
    good[2] += s0*Om*K
    bad[1, 2] += s0*(CU + d*Cosc); bad[2, 2] += s0*(G + d*Gosc)
    # level 2
    good[0] += lam*nu
    bad[1, 1] += lam*G; bad[0, 2] += lam*(G + sig + d*Gosc); bad[0, 1] += lam*d*Cosc
    good[1] += lam*s2*Om*K
    if variant == 'A':
        bad[0, 1] += lam*s2*(CU + d*Cosc); bad[0, 2] += lam*s2*(G + d*Gosc)
    else:   # '59+P': 59's Im2 (D^2 lemma form)
        bad[0, 1] += lam*s2*(CU + d*Cosc); bad[1, 1] += lam*s2*(2*CU + G); bad[0, 2] += lam*s2*(G + d*Gosc)
    l = np.array([lam*np.hypot(1, s2), 0.0, np.hypot(1, s0)])
    M = np.diag(good) - np.diag(np.diag(bad))
    for i, j in [(0, 1), (0, 2), (1, 2)]:
        M[i, j] -= bad[i, j]/2; M[j, i] -= bad[i, j]/2
    return M, good, l, [0, 1, 2]

from scipy.optimize import minimize
def best_q(K, P, sig, variant):
    bq, bp = 9, None
    for lam in T.grid_l:
        for s0 in T.grid_s:
            for s2 in T.grid_s:
                M, Dg, l, _ = form_A(K, *P, sig, lam, s0, s2, variant=variant)
                q = T.qval(M, Dg)
                if q < bq: bq, bp = q, (lam, s0, s2)
    f = lambda p: T.qval(*form_A(K, *P, sig, *np.exp(p), variant=variant)[:2])
    r = minimize(f, np.log(bp), method='Nelder-Mead', options=dict(xatol=1e-3, fatol=1e-5, maxiter=400))
    if r.fun < bq: bq, bp = r.fun, tuple(np.exp(r.x))
    return bq, bp

def K_of_q(P, sig, qt, variant='A'):
    lo, hi = 14, 6000
    if best_q(hi, P, sig, variant)[0] > qt: return None
    while hi - lo > 1:
        m = (lo+hi)//2
        if best_q(m, P, sig, variant)[0] <= qt: hi = m
        else: lo = m
    return hi

def consts(K, P, sig):
    best = {}
    for lam in T.grid_l:
        for s0 in T.grid_s:
            for s2 in T.grid_s:
                M, Dg, l, idx = form_A(K, *P, sig, lam, s0, s2)
                if np.linalg.eigvalsh(M)[0] <= 0: continue
                b = T.bounds(M, l)
                for i, key in enumerate('xyz'):
                    if b[i] < best.get(key, 1e99): best[key] = b[i]
    return best

if __name__ == '__main__':
    g1 = float(gamma2(1)); g2 = float(gamma2(2)); gmax = max(g1, g2)
    print(f"nu={nu:.5f} Omega={Om}   (72 a7_ktail.py; INDICATIVE, sups ASSUMED)")
    print(f"gamma_1^2={g1:.6f} gamma_2^2={g2:.6f}  => ||Delta v|| <= ||A v||/sqrt(1-gmax^2) = {1/np.sqrt(1-gmax):.4f} ||A v|| (global, all m)")
    print("\n  G      Gs     CU   Cosc  sigma |  K_E(1/2): 59   A-pair  59+P |  K_E(3/4): 59   A-pair")
    old = {}
    for line in open(os.path.join(os.path.dirname(__file__), 'ttail_KE.log')):
        if line.strip().startswith('G=') and 'K_E(1/2)=' in line:
            t = line.replace('=', ' ').split()
            try:
                G, Gs, CU, Co = float(t[1]), float(t[3]), float(t[5]), float(t[7])
                k2 = t[t.index('K_E(1/2)')+1]; k34 = t[t.index('K_E(3/4)')+1]
                old[(G, Gs, CU, Co)] = (k2, k34)
            except Exception: pass
    for G in [2.5, 5.5, 11.22, 15]:
        for Gs, CU, Co in [(G, 1.75, 0.25), (G/2, 1.75, 0.25), (G, 2.1, 0.5)]:
            sig = sig_sup(G, CU)
            P = (G, Gs, CU, Co, G/2)
            kA = K_of_q(P, sig, 0.5); kA34 = K_of_q(P, sig, 0.75); kP = K_of_q(P, sig, 0.5, '59+P')
            o = old.get((G, round(Gs, 2), CU, Co), old.get((G, Gs, CU, Co), ('?', '?')))
            print(f"  {G:5.2f} {Gs:6.2f} {CU:4.2f} {Co:4.2f} {sig:6.3f} |        {o[0]:>4}   {kA}    {kP} |         {o[1]:>4}   {kA34}", flush=True)
    print("\n  inverse constants per unit ||w f|| at K_E(1/2) (A-pairing): x_A=||wAv||, y, z, and x_Delta <= x_A/sqrt(1-gmax^2)")
    for G, Gs, CU, Co in [(5.5, 5.5, 1.75, 0.25), (11.22, 11.22, 1.75, 0.25), (5.5, 5.5, 2.1, 0.5)]:
        sig = sig_sup(G, CU); P = (G, Gs, CU, Co, G/2)
        KE = K_of_q(P, sig, 0.5); c = consts(KE, P, sig)
        print(f"   G={G} Gs={Gs} CU={CU} Cosc={Co}: K_E={KE}  x_A={c['x']:.3g}  y={c['y']:.3g}  z={c['z']:.3g}  x_Delta<={c['x']/np.sqrt(1-gmax):.3g}", flush=True)
