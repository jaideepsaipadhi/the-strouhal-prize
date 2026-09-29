#!/usr/bin/env python3
"""91 (A13 v2) -- f_c and kappa_P^B in 78's joint (T (+) E-hat) Schur block.  Float, INDICATIVE.
Run: python3 scripts/a13b_fc_kp.py > scripts/a13b_fc_kp.log      (< 5 s; reads a4b_ttail.json, no design re-optimisation)

[1] f_c = C+ kappa_grad + G+ kappa_0 (Lemma 69-G, PROVED crude) over K_E rows and sup rows; vs 82's 1e-3.
[2] Stokes-scale band core response r1 = c/sqrt(nu k Om), r0 = c/(k Om) (the 78 c_nn heuristic; c = 1 is the exact
    energy bound for the pure Stokes resolvent) -> the composite f_c^B = C+ r1 + G+ r0; floor vs 1e-3.
[3] Lemma 91-T: 78-T with the Schur term unfolded, kappa_P^B X <= lam_tcB [(C_U + G/Lam) Y_{n+2} + sigma_ct X].
    Y_n, effective kappa_P^B, m_gt, rho^ over (lam_tcB, sigma_ct, c_nn); thresholds for rho^ < 1.
[4] Pure T<->E-hat loop m_gt * ell^Y_tg (the per-band replacement of 82's g f_t e_t), vs 82's global-Lambda_P value.
"""
import json, math, os
HERE = os.path.dirname(os.path.abspath(__file__))
J = json.load(open(os.path.join(HERE, 'a4b_ttail.json')))
g, resp = J['g'], J['resp']

nu, Om = 2/65, 0.42
W_INV_L2 = 8.52
MAIN = (12.0, 12.0, 1.75, 0.25, 2.0)            # G, G_s, C_U, C_osc, G_osc (78 main row)
PESS = (12.0, 12.0, 2.10, 0.50, 6.0)
Lam, gT, M_e, alpha = 6.025, 73.1/0.85, 390, 0.5
K = 290

def lemma69G(Kx, Me=M_e):
    Kb = Kx - 25
    return W_INV_L2/Kb, W_INV_L2/math.sqrt(Kb) + math.sqrt(math.pi*Me)/Kb

def fc_crude(Kx, P):
    k0, kg = lemma69G(Kx); Cp, Gp = P[3]/2, P[4]/2
    return Cp*kg + Gp*k0, k0, kg

def fc_stokes(Kx, P, c=1.0):
    kb = Kx - 25; Cp, Gp = P[3]/2, P[4]/2
    r1, r0 = c/math.sqrt(nu*kb*Om), c/(kb*Om)
    return Cp*r1 + Gp*r0, r1, r0

def bandY(P, lam_tcB, sigma, kPB_old=None, nb=8, X=gT):
    """Lemma 91-T recursion (kPB_old given -> 78-T with constant kappa_P^B for comparison)."""
    G, Gs, CU = P[0], P[1], P[2]
    c = CU + G/Lam
    Y = [0.0]*(nb+1); Y[nb] = X/Lam; kp = [0.0]*(nb+1)
    for n in range(nb-1, -1, -1):
        kn = K - 25*(n+1)
        if kPB_old is None:
            y2 = Y[min(n+2, nb)]
            kp[n] = lam_tcB*(c*y2/X + sigma)
        else:
            kp[n] = kPB_old
        Y[n] = min(X/Lam, math.sqrt((X/(kn*Om))*(1 + c*Y[n+1] + kp[n]*X)))
    return Y, max(kp[:nb])

def loop(P, Y0, Y1, lam_tcB, c_nn, X=gT):
    G, CU, Cp, Gp = P[0], P[2], P[3]/2, P[4]/2
    wp, wm = (K+24)**alpha, K**alpha
    ell_tg_Y = (Cp*resp['y'] + Gp*resp['z'])/wm
    m_gt = wp*(Cp*Y0 + Gp*Y0/Lam)
    kb = K - 25
    band_c = wp*(Cp*c_nn/math.sqrt(nu*kb*Om) + Gp*c_nn/(kb*Om))     # ||w L_gc C|| band L2 -> Y_E  (= lambda_gc)
    kgct = band_c*(CU + G/Lam)*Y1
    s_gc = band_c*ell_tg_Y
    if s_gc >= 1: return dict(rho=math.inf)
    lY = ell_tg_Y*(1 + lam_tcB)/(1 - s_gc)
    rho = (m_gt + kgct)*lY
    return dict(m_gt=m_gt, band_c=band_c, kgct=kgct, s_gc=s_gc, lY=lY, rho=rho, ell_tg_Y=ell_tg_Y, pure=m_gt*ell_tg_Y)

if __name__ == '__main__':
    print("[1] f_c crude (Lemma 69-G, PROVED given J no-slip, M_e = 390, 15's slots); w-free; 82 required <= 1e-3")
    for lab, P in (("main", MAIN), ("pess", PESS)):
        for Kx in (206, 285, 290, 296, 349):
            f, k0, kg = fc_crude(Kx, P)
            print(f"   {lab} K_E={Kx}: kappa_0={k0:.4f} kappa_grad={kg:.4f}  f_c={f:.4f}  (x{f/1e-3:.0f} over 1e-3);"
                  f" ell_gc^X = w+ f_c = {(Kx+24)**alpha*f:.3f}")
    print("\n[2] Stokes-scale composite (c = 1: exact energy bound for (ik Om + nu A)^-1 on L2 data; 78's c_nn)")
    for lab, P in (("main", MAIN), ("pess", PESS)):
        for Kx in (206, 290, 349):
            f, r1, r0 = fc_stokes(Kx, P)
            fs, _, _ = fc_stokes(Kx, P, 0.5)
            print(f"   {lab} K_E={Kx}: r1={r1:.4f} r0={r0:.5f}  f_c^B(c=1)={f:.4f}  f_c^B(c=1/2, whole-plane sup)={fs:.4f}"
                  f"  -> c needed for 1e-3: {1e-3/f:.3g}")
    print("   exact whole-plane symbol: sup_xi |xi|/|i k Om + nu xi^2| = 1/(2 sqrt(nu k Om)), sup 1/|...| = 1/(k Om)")

    print("\n[3] Lemma 91-T (Schur term unfolded) vs 78-T (constant kappa_P^B), main row, K = 290")
    Y78, _ = bandY(MAIN, 0, 0, kPB_old=0.1)
    L78 = loop(MAIN, Y78[0], Y78[1], 0.5, 1.0)
    print(f"   78-T, kappa_P^B = 0.1 (placeholder): Y0..3 = {', '.join(f'{y:.3g}' for y in Y78[:4])}; m_gt={L78['m_gt']:.3g} kgct={L78['kgct']:.3g}"
          f" s_gc={L78['s_gc']:.3g} rho^={L78['rho']:.3f}  (78: 0.519)")
    print("   lam_tcB sigma_ct c_nn | kappa_P^B(eff) Y0 Y1 | m_gt kgct lambda_gc s_gc | rho^")
    for lt in (0.0, 0.5, 1.0, 1.11, 1.5, 2.0):
        for sg in (0.0, 0.25, 0.5, 1.0, 3.39):
            for cn in (0.5, 1.0, 2.0):
                Y, kp = bandY(MAIN, lt, sg)
                L = loop(MAIN, Y[0], Y[1], lt, cn)
                if cn == 1.0 or (lt == 0.5 and sg == 0.0):
                    print(f"   {lt:4.2f} {sg:5.2f} {cn:3.1f} | {kp:6.3f} {Y[0]:5.2f} {Y[1]:5.2f} | {L.get('m_gt',0):5.1f} {L.get('kgct',0):5.1f}"
                          f" {L.get('band_c',0):5.2f} {L.get('s_gc',0):.4f} | {L['rho']:.3f}{'  FAIL' if L['rho'] >= 1 else ''}")
    print("\n   thresholds (rho^ < 1), c_nn = 1:")
    for sg in (0.0, 0.5, 1.0):
        lo, hi = 0.0, 5.0
        for _ in range(60):
            mid = (lo+hi)/2; Y, _ = bandY(MAIN, mid, sg)
            if loop(MAIN, Y[0], Y[1], mid, 1.0)['rho'] < 1: lo = mid
            else: hi = mid
        print(f"     sigma_ct={sg}: lam_tcB < {lo:.3f}")
    for lt in (0.5, 1.0, 1.11):
        lo, hi = 0.0, 20.0
        for _ in range(60):
            mid = (lo+hi)/2; Y, _ = bandY(MAIN, lt, mid)
            if loop(MAIN, Y[0], Y[1], lt, 1.0)['rho'] < 1: lo = mid
            else: hi = mid
        print(f"     lam_tcB={lt}: sigma_ct < {lo:.3f}")
    lo, hi = 0.0, 50.0
    for _ in range(60):
        mid = (lo+hi)/2; Y, _ = bandY(MAIN, 0.5, 0.0)
        if loop(MAIN, Y[0], Y[1], 0.5, mid)['rho'] < 1: lo = mid
        else: hi = mid
    print(f"     lam_tcB=0.5, sigma_ct=0: c_nn < {lo:.3f}")
    print("\n   heuristic lam_tcB (transport part only, Stokes scale at k = K_E - 50, c = 1): "
          f"{MAIN[2]/math.sqrt(nu*(K-50)*Om) + MAIN[0]/((K-50)*Om):.3f}")
    print(f"   crude sigma_ct <= K_E Om / Lam_P^2 + nu = {K*Om/Lam**2 + nu:.3f} (IBP: <grad u_t, grad y> = <u_t, A y>)")

    print("\n[4] per-band T<->E-hat loop (no composites) m_gt * ell^Y_tg")
    for lab, P in (("main", MAIN), ("pess", PESS)):
        Y, _ = bandY(P, 0.0, 0.0)
        L = loop(P, Y[0], Y[1], 0.0, 0.0)
        print(f"   {lab}: Y0 = {Y[0]:.3g}  m_gt = {L['m_gt']:.3g}  ell^Y_tg = {L['ell_tg_Y']:.4g}  loop = {L['pure']:.3f}"
              f"   (82 global-Lambda_P g f_t e_t: 0.96-2.6)   [pess uses main-row E-hat responses: IND]")
