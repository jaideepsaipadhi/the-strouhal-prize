#!/usr/bin/env python3
"""91 v3 -- rho^ of 78's joint block under Lemma 91-T' (split form), fed by the doc80 proxy composites.
Run: python3 scripts/a13b_rho_v3.py > scripts/a13b_rho_v3.log   (< 1 s; reads sigct_proxy_p*.json if present)

Lemma 91-T':  k_n Om Y_n^2 <= X [ ||f|| + c Y_{n+1} + kap_c X + lam_tcB c Y_{n+2} ],  c = C_U + G/Lam_P,
   kap_c  = kapS + C_U rho1 + G rho0          (Schur term through the Stokes cross datum of L_ct)
   lam_tcB = lamS + C_U r1 + G r0             (L_tc C on Y_S data; the old form is kap_c <= lam_tcB sigma_ct)
Composite band_c (lambda_gc, kappa_gct, s_gc) uses r1, r0 (c_nn_eff = r1 sqrt(nu k_B Om)).
"""
import json, math, os, glob
from a13b_fc_kp import bandY, loop, MAIN, PESS, nu, Om, K, Lam, gT

def bandY3(P, lam, kc, nb=8, X=gT):
    G, CU = P[0], P[2]; c = CU + G/Lam
    Y = [0.0]*(nb+1); Y[nb] = X/Lam; kp = 0.0
    for n in range(nb-1, -1, -1):
        kn = K - 25*(n+1)
        k_ = kc + lam*c*Y[min(n+2, nb)]/X
        kp = max(kp, k_)
        Y[n] = min(X/Lam, math.sqrt((X/(kn*Om))*(1 + c*Y[n+1] + k_*X)))
    return Y, kp

def rho(P, lam, kc, r1):
    Y, kp = bandY3(P, lam, kc)
    cnn = r1*math.sqrt(nu*(K-25)*Om)
    L = loop(P, Y[0], Y[1], lam, cnn)
    return L['rho'], kp, Y[0], L

if __name__ == '__main__':
    G, CU = MAIN[0], MAIN[2]
    print("[1] consistency: kap_c = lam*sigma reproduces 91 v2 table (lam 0.5, sigma 0 / 1): "
          f"{rho(MAIN, 0.5, 0.0, 1/math.sqrt(nu*(K-25)*Om))[0]:.3f} / {rho(MAIN, 0.5, 0.5, 1/math.sqrt(nu*(K-25)*Om))[0]:.3f}"
          "  (v2: 0.583 / 0.956)")
    print("\n[2] proxy composites (Stokes Galerkin core on doc80; sup over sampled k in {240,289}, m in {0,100,400,603})")
    here = os.path.dirname(os.path.abspath(__file__))
    keys = ('r1', 'r0', 'r2', 'sig', 'lamS', 'kapS', 'rho1', 'rho0')
    groups = {}
    for f in sorted(glob.glob(os.path.join(here, 'sigct_proxy_p*.log'))):
        pf = os.path.basename(f)[len('sigct_proxy_p'):].split('_')[0].replace('.log', '')
        for line in open(f):
            t = line.split()
            if len(t) > 12 and t[0].isdigit() and t[2] == '|':
                groups.setdefault(pf, []).append((int(t[0]), int(t[1]), dict(zip(keys, map(float, t[3:11])))))
    for pf, rows in sorted(groups.items()):
        s = {x: max(r[2][x] for r in rows) for x in keys}
        pts = sorted({(k, m) for k, m, _ in rows})
        lam = s['lamS'] + CU*s['r1'] + G*s['r0']
        kc = s['kapS'] + CU*s['rho1'] + G*s['rho0']
        r, kp, Y0, L = rho(MAIN, lam, kc, s['r1'])
        r_nS, _, _, _ = rho(MAIN, CU*s['r1'] + G*s['r0'], CU*s['rho1'] + G*s['rho0'], s['r1'])
        print(f"   pfar={pf} (k,m) points {pts}")
        print(f"      sup: sigma_ct={s['sig']:.3f} r1={s['r1']:.4f} r0={s['r0']:.4f} r2={s['r2']:.2f} lamS={s['lamS']:.3f}"
              f" kapS={s['kapS']:.3f} rho1={s['rho1']:.4f} rho0={s['rho0']:.4f}")
        print(f"      -> lam_tcB={lam:.3f} kap_c={kc:.3f} kappa_P^B(eff)={kp:.3f} Y0={Y0:.2f} m_gt={L['m_gt']:.1f} kgct={L['kgct']:.1f}"
              f" s_gc={L['s_gc']:.4f} rho^={r:.3f}{'  FAIL' if r >= 1 else '  pass (IND)'}")
        print(f"      [L_tc Stokes cross removed (lamS = kapS = 0): rho^ = {r_nS:.3f}]")
    print("\n[3] thresholds on (lam_tcB, kap_c) for rho^ < 1, main row, r1 at the energy bound")
    r1e = 1/math.sqrt(nu*(K-50)*Om)
    for kc in (0.0, 0.25, 0.5, 0.75, 1.0):
        lo, hi = 0.0, 5.0
        for _ in range(60):
            mid = (lo+hi)/2
            if rho(MAIN, mid, kc, r1e)[0] < 1: lo = mid
            else: hi = mid
        print(f"   kap_c={kc:.2f}: lam_tcB < {lo:.3f}")
