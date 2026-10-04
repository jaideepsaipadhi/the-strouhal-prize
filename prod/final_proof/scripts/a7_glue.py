#!/usr/bin/env python3
"""A7 (doc 72 §2) -- 62's Lemma (a) in the Stokes pairing: size of the new terms.  Float, INDICATIVE.
Run: python3 scripts/a7_glue.py > scripts/a7_glue.log     (< 1 min)

Profile (54 headline, ASSUMED): Ubar(r) = min(G_w (r-1), C_U), G_w = 11 (= G_full wall), C_U = 1.75.
Element-local Lambda (54 §2.4 headline; element-local level 2 is CONDITIONAL on L-W, 61 P5):
   [1,1.5] 175.3 | [1.5,4] 36.0 | [4,28] 17.6 | [28,100] 6.03 ;  global Lambda_min = 6.03 (61 P4, PROVED)
Quantities (per unit ||grad pi_m||, pi_m wall-driven, omega(R)=0):
   sig_m      = ||Ubar |D^2 pi_m|_op||                      (global)
   sigL_m     = (sum_e ||Ubar |D^2 pi_m|_op||_e^2 / Lam_e^4)^(1/2)      (L-W conditional)
   sigL1_m    = (sum_e ||..||_e^2 / (Lam_e Lam_min)^2)^(1/2)             (PROVED: local L1 (61 P3) x global L2 (61 P4))
"""
import numpy as np
from scipy.integrate import quad
import sys, os
sys.path.insert(0, os.path.dirname(__file__))
from a7_pressure import gamma2
R = 100.0; nu = 2/65
Gw, CU = 11.0, 1.75
regions = [(1, 1.5, 175.3), (1.5, 4, 36.0), (4, 28, 17.6), (28, 100, 6.03)]
Lmin = 6.03
Ubar = lambda r: min(Gw*(r-1), CU)

def D2op2(m, r):
    e = R**(-2*m); al, be = e, 1.0
    g = al*r**m + be*r**-m
    g1 = m*(al*r**(m-1) - be*r**(-m-1))
    g2 = m*(m-1)*al*r**(m-2) + m*(m+1)*be*r**(-m-2)
    F2 = g2**2 + 2*m*m*(g1/r - g/r**2)**2 + (g1/r - m*m*g/r**2)**2
    return F2/2
def gradpi2(m):
    e = R**(-2*m); al, be = e, 1.0
    f = lambda r: ((m*(al*r**(m-1) - be*r**(-m-1)))**2 + m*m*(al*r**m + be*r**-m)**2/r**2)*r
    return quad(f, 1, R, points=[1.5, 4, 28], limit=400)[0]
def piece(m, a, b):
    rc = 1 + CU/Gw
    pts = [p for p in [rc] if a < p < b]
    return quad(lambda r: Ubar(r)**2*D2op2(m, r)*r, a, b, points=pts or None, limit=400)[0]

if __name__ == '__main__':
    print("72 a7_glue.py (INDICATIVE; 54 headline profile ASSUMED)")
    print("   m   gamma^2    sig_m    sigL_m     sigL1_m    [per unit ||grad pi_m||]")
    rows = []
    for m in [1, 2, 3, 4, 5, 8, 12, 20, 30, 45, 60]:
        N = gradpi2(m); P = [piece(m, a, b) for a, b, _ in regions]
        sg = np.sqrt(sum(P)/N)
        sL = np.sqrt(sum(p/L**4 for p, (_, _, L) in zip(P, regions))/N)
        sL1 = np.sqrt(sum(p/(L*Lmin)**2 for p, (_, _, L) in zip(P, regions))/N)
        g2 = float(gamma2(m)); rows.append((m, g2, sg, sL, sL1))
        print(f"  {m:3d}  {g2:.4f}   {sg:7.3f}   {sL:.3e}  {sL1:.3e}")
    sJ = max(r[2] for r in rows); sLJ = max(r[3] for r in rows); sL1J = max(r[4] for r in rows)
    print(f"  core modes (m <= M_w): sup sig = {sJ:.3f}, sup sigL = {sLJ:.3e}, sup sigL1 = {sL1J:.3e}  (sup over computed m; large m decays)")
    # tail modes m > M_w = 263: pressure lives in the wall element; tail gamma_T^2 = 0.3350
    gT = 0.335025**.5
    from a7_pressure import sigma
    sT = float(sigma(264, Gw, CU))
    print(f"\n  tail pressure term p_T = sig_T gamma_T / (nu Lam^2):  sig_264 = {sT:.3f}, gamma_T = {gT:.4f}")
    print(f"     L-W conditional (Lam_w^2 = {175.3**2:.0f}):   p_T = {sT*gT/(nu*175.3**2):.4f}")
    print(f"     PROVED form (Lam_w * Lam_min = {175.3*6.03:.0f}): p_T = {sT*gT/(nu*175.3*6.03):.4f}")
    print(f"     [54's q_pi first term, same conditionality: gamma G beta/(nu Lam_w) = {gT*11*0.00267/(nu*175.3):.4f}]")
    print("\n  core pressure term p_J = (sigL_J + kappa_0 sig_J) kappa_pi / nu ;  kappa_pi = ||grad pi(C L_ct .)||_{T->L2}")
    print("  kappa_2   kappa_0(=k2/Lmin^2)   p_J/kappa_pi (L-W)   p_J/kappa_pi (PROVED)   kappa_pi max for p_J<=0.05 (L-W / PROVED)   worst kappa_pi=gamma_J k2")
    gJ = rows[0][1]**.5
    for k2 in [0.6, 1.0, 2.0]:
        k0 = k2/Lmin**2
        a = (sLJ + k0*sJ)/nu; b = (sL1J + k0*sJ)/nu
        print(f"  {k2:5.2f}    {k0:.4f}               {a:8.3f}             {b:8.3f}              {0.05/a:.2e} / {0.05/b:.2e}                    {gJ*k2:.3f}")
    print("\n  obliqueness amplification (72 Lemma P1(c)):  c_A,m <= c_Delta,m / sqrt(1-gamma_m^2)")
    for m, g2, *_ in rows[:6]:
        print(f"     m={m:2d}: x{1/np.sqrt(1-g2):.3f}")
