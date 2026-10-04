# a13_eii.py -- doc 82: (1) the E(ii) replacement terms for A13 (core <-> GP-E coupling in 75's
# Schur gluing, E attached block-Gauss-Seidel as in 59 §4.2); (2) 76's defect targets redone in
# 75's Schur gluing.  FLOAT, INDICATIVE (all sups ASSUMED as in 59; OPEN certinv outputs are
# scanned).  < 30 s.  Usage: python3 a13_eii.py > a13_eii.log
#
# Blocks (graph norm on E: ||x_E|| := theta_E ||L_EE x_E||_{Y_E}, so ||L_EE^-1|| = 1):
#   e_c = ||C L_cE L_EE^-1||   (E datum -> core slots)        ~ kappa'_c * z_E          [59 S_cE factor]
#   e_t = ||L_tE L_EE^-1||     (E datum -> Y_T)               ~ C+ y_E + G+ z_E  (phi_E) [59 table]
#   f_c = ||L_Ec||_{X_S->Y_E}  (core field -> E data)         ~ C+ kappa_grad + G+ kappa_0  OPEN
#   f_t = ||L_Et||_{T->Y_E}    (tail field -> E data)         ~ C+/Lam + G+/Lam^2  per ||Delta u_t||
# (weights w_k = |k|^1/2 cancel in every loop product to (1+25/K_E)^1/2 <= 1.07; single entries
#  absorb w into theta_E.)
# I - A L (A = [[A_D, 0], [-L_EE^-1 L_ED A_D, L_EE^-1]]):
#   c<-E: (1/th_E)[e_c(1 + kct g beta) + kct g e_t]      t<-E: (th_T/th_E) g (beta e_c + e_t)
#   E<-c: th_E eps [f_c(1 + kct g beta) + f_t g beta]    E<-t: 0
#   E<-E: f_c[e_c(1+kct g beta) + kct g e_t] + f_t g (beta e_c + e_t)          (theta-free loop)
# ||A|| rows E: th_E*[f_c a_SS + f_t g ltc] (<-S), th_E*[f_c kct g + f_t g] (<-T), th_E (<-E)
# Z2 row E: th_E*( [f_c a_SS + f_t g ltc] LipS + [f_c kct g + f_t g] LipT + Lip_E )
import numpy as np, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from b12_theta_window import model, base

nu = 2/65

def eii(p, th, thE, E):
    r = model(p, th)
    g = r['g']; kct, beta, eps, ltc = p['kct'], p['beta'], p['eps'], p['ltc']
    ec, et, fc, ft, LipE = E['e_c'], E['e_t'], E['f_c'], E['f_t'], E['LipE']
    rows = dict(r['rows'])
    rows['c'] += (ec*(1+kct*g*beta) + kct*g*et)/thE
    rows['t'] += th/thE*g*(beta*ec + et)
    loop = fc*(ec*(1+kct*g*beta) + kct*g*et) + ft*g*(beta*ec + et)
    rows['E'] = thE*eps*(fc*(1+kct*g*beta) + ft*g*beta) + loop + E.get('z_Eif', 0.0)
    AES = thE*(fc*r['aSS'] + ft*g*ltc); AET = thE*(fc*kct*g + ft*g)
    Z2E = AES*r['LipS'] + AET*r['LipT'] + thE*LipE
    Z0 = max(rows.values()); Z2 = max(r['Z2S'], r['Z2T'], Z2E)
    An = max(r['An'], AES, AET, thE)
    Ytgt = (1-Z0)**2/(2*Z2) if Z0 < 1 else 0.0
    return dict(rows=rows, loop=loop, Z0=Z0, Z2=Z2, Z2E=Z2E, An=An, Ytgt=Ytgt, tgt=Ytgt/An if An else 0,
                g=g, aSS=r['aSS'], Z2S=r['Z2S'], Z2T=r['Z2T'])

def best(p, E, key='tgt'):
    ths = np.logspace(-1, 3, 241); thEs = np.logspace(-2, 8, 301)
    bt = None
    for th in ths:
        for tE in thEs:
            q = eii(p, th, tE, E)
            if bt is None or q[key] > bt[2][key]:
                bt = (th, tE, q)
    return bt

def fmt(name, bt):
    th, tE, q = bt
    b = max(q['rows'], key=q['rows'].get)
    return (f"{name:44s} th_T*={th:6.3g} th_E*={tE:8.3g} Z0={q['Z0']:.3f}({b}) loop={q['loop']:.3g} "
            f"Z2={q['Z2']:.3g}{'(E)' if q['Z2E']>=q['Z2']*0.999 else ''} ||A||={q['An']:.3g} "
            f"Y_tgt={q['Ytgt']:.3g} target={q['tgt']:.3g}")

if __name__ == '__main__':
    print("== 82 / a13_eii: A13 replacement terms under E(ii), 75 Schur gluing (FLOAT, INDICATIVE) ==")
    # --- 59 inputs (per unit ||w f||, K_E(1/2)); C+ = C_osc/2, G+ = G_osc/2 = G/4
    rows59 = [  # label, G, C_U, C_osc, K_E, z_E, y_E, phi_E(=C+y+G+z, 59 table)
        ("G=5.5  C_U=1.75 C_osc=.25", 5.5, 1.75, .25, 193, .037, 1.08, .19),
        ("G=11.2 C_U=1.75 C_osc=.25", 11.22, 1.75, .25, 287, .020, 0.81, .16),
        ("G=5.5  C_U=2.1  C_osc=.5 ", 5.5, 2.1, .5, 230, .032, 1.07, .31),
        ("G=11.2 C_U=2.1  C_osc=.5 ", 11.22, 2.1, .5, 336, .019, 0.79, .25)]
    g75 = 69.82/0.85; g71 = 73.1/0.85
    print(f"g (75, ||T||=69.8) = {g75:.1f};  g (71 N71-3, ||T||=73.1) = {g71:.1f}")
    print("\n-- T-side factor f_t = C+/Lam + G+/Lam^2 and the T<->E loop g f_t e_t (ell_TE analogue) --")
    print(f"{'row':28s} {'Lam':>6s} {'f_t':>9s} {'e_t':>6s} {'g f_t e_t':>10s}  (59's ell_TE at q2=.3, 47 T-bound)")
    for lab, G, CU, Co, KE, zE, yE, ph in rows59:
        Cp, Gp = Co/2, G/4
        for Lam, tag in [(np.sqrt(2*G/(nu*0.3)), 'q2=.3 local'), (6.025, 'global min'), (4.0, 'collar')]:
            ft = Cp/Lam + Gp/Lam**2
            print(f"{lab:28s} {Lam:6.2f} {ft:9.3g} {ph:6.2f} {g71*ft*ph:10.3g}   [{tag}]"
                  + (f"  59: {ph*(Cp*(1/(nu*0.7))/Lam + Gp*(1/(nu*0.7))/Lam**2):.3g}" if tag.startswith('q2') else ''))
    print("\n-- E datum -> core factor e_c = kappa'_c z_E (59) and core -> E f_c (OPEN) --")
    for lab, G, CU, Co, KE, zE, yE, ph in rows59:
        print(f"{lab:28s} K_E={KE}: e_c = {zE:.3f} kappa'_c ; f_c = {Co/2:.3f} kappa_grad + {G/4:.3f} kappa_0")

    # --- scans
    p = dict(base); p.update(eps=1e-6, Tnorm=73.1)
    Ebase = dict(e_c=0.037, e_t=0.19, f_t=0.00478, f_c=1e-4, LipE=0.0)
    print("\n-- Z0/Z2/target with E attached (theta_T and theta_E optimised; eps=1e-6, g=86.0, kct=2, beta=1) --")
    print(fmt("75 baseline (no E; z_gg=.5)", best(p, dict(Ebase, e_c=0, e_t=0, f_c=0, f_t=0))))
    for fc in [0, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1]:
        print(fmt(f"f_c={fc:g} (Lam local)", best(p, dict(Ebase, f_c=fc))))
    for fc in [1e-4, 1e-2]:
        print(fmt(f"f_c={fc:g}, Lam=6.025 (f_t=.0586)", best(p, dict(Ebase, f_c=fc, f_t=0.0586))))
    print(fmt("f_c=1e-4, pessimistic row (e_t=.31,f_t C_osc .5)", best(p, dict(Ebase, e_t=0.31, f_t=.25/34.5+1.375/34.5**2))))
    print(fmt("f_c=1e-4, kappa'_c=10 (e_c=.37)", best(p, dict(Ebase, e_c=0.37))))
    print(fmt("f_c=1e-4, LipE = LipT", best(p, dict(Ebase, LipE=model(p, 12)['LipT']))))
    pz = dict(p, z_gg=0.1)
    print(fmt("z_gg=.1, no E", best(pz, dict(Ebase, e_c=0, e_t=0, f_c=0, f_t=0))))
    for fc in [1e-4, 1e-3, 1e-2]:
        print(fmt(f"z_gg=.1, f_c={fc:g}", best(pz, dict(Ebase, f_c=fc))))

    # --- (2) defect targets, Schur gluing
    print("\n== (2) 76's defect targets redone in 75's Schur gluing ==")
    print("Y0 rows (75 §1): row S = ||C F_c|| + A_SS0 ||F_rest|| + kct g ||F^_T||;  row T = th_T g ||F^_T||;"
          "  row E = th_E ||L_ED A_D F_D|| (F_E = 0 exactly: 2K_xbar < K_E)")
    print("shares: row T 0.9 (tail) + 0.1 enclosure; row S: 0.45 core, 0.35 ext+Gamma, 0.05 kct g F^_T, 0.05 E_coef, 0.10 encl.")
    hdr = f"{'scenario':40s} {'th_T':>6s} {'Z0':>6s} {'Z2':>9s} {'Y_tgt':>9s} {'||F^_T|| (row T)':>17s} {'(row S cap)':>11s} {'||CF_c||':>9s} {'||F_rest||':>10s} {'E_coef':>9s}"
    print(hdr)
    scen = [("z_gg=.5 (75 g=82.1)", dict(base, eps=1e-6), {}),
            ("z_gg=.5, g=86.0", dict(p), {}),
            ("z_gg=.1, g=86.0", dict(pz), {}),
            ("z_gg=.1, g=86.0, bridge off", dict(pz, bridge_on=0), {}),
            ("z_gg=.1, g=86.0, Lam=4 bridge", dict(pz, Lam=4.0), {}),
            ("z_gg=.5, g=86.0, Lam=4 bridge", dict(p, Lam=4.0), {}),
            ("z_gg=.1, g=86, E attached f_c=1e-4", dict(pz), dict(Ebase)),
            ("z_gg=.1, g=86, E attached f_c=1e-2", dict(pz), dict(Ebase, f_c=1e-2))]
    out = []
    for name, pp, E in scen:
        EE = dict(Ebase, e_c=0, e_t=0, f_c=0, f_t=0) if not E else E
        # maximise the tail budget min(0.9 Y/(th g), 0.05 Y/(kct g)) over th, thE
        bt = None
        for th in np.logspace(-1, 3, 401):
            for tE in (np.logspace(-2, 8, 101) if E else [1.0]):
                q = eii(pp, th, tE, EE)
                bud = min(0.9*q['Ytgt']/(th*q['g']), 0.05*q['Ytgt']/(pp['kct']*q['g']))
                if bt is None or bud > bt[0]:
                    bt = (bud, th, q)
        bud, th, q = bt
        Y = q['Ytgt']
        capS = 0.05*Y/(pp['kct']*q['g'])
        print(f"{name:40s} {th:6.3g} {q['Z0']:6.3f} {q['Z2']:9.3g} {Y:9.3g} {0.9*Y/(th*q['g']):17.3g} {capS:11.3g} "
              f"{0.45*Y:9.3g} {0.35*Y/pp['A_SS0']:10.3g} {0.05*Y/q['aSS']:9.3g}")
        out.append((name, th, q, bud))
    print("\n-- precision required for x-bar (76 §2.3 map: ||(I-Q)L delta|| ~ 8.2e4 eps (sandbox) x 20 (production), half budget) --")
    for name, th, q, bud in out:
        epsx = bud/2/(8.2e4*20)
        print(f"{name:40s} tail budget {bud:9.3g} -> coefficient noise eps <= {epsx:8.2g} = 2^{np.log2(epsx/16):6.1f} rel. to max|x|=16")
    print("\n76 (direct/parametrix gluing) for comparison: design tail 9.9e-12 (Y_tgt 7.2e-9, th_T 3.16), as-is 7.5e-14")
