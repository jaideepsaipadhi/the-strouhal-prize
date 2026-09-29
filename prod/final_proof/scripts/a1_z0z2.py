# 66_OUTER_EDGE §6: effect of the outer-edge options on Z0 / Z2, on top of 64's assembler (z0z2_assemble.py, unedited)
# and the referee's "consistent GP-E" baseline (REFEREE_LOG 2026-09-28, 64 reruns: Ep_X=eps_round=0, A_ext=3880,
# sup-wall blocks b_wall=W_blk=E_nw=0). FLOAT, every input INDICATIVE / plug-in. ~20 s.
# Usage: python3 a1_z0z2.py
import json, copy, math, os, subprocess, sys, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
nu, Om = 2/65, 0.42
# --- a1_weak.log / a1_weak_full.log (k=0 true kernel, float) ---
LR = 292.5                               # Lambda_R (66 Lemma 3'), sup at R=100, theta=1.41 (ring own-wake grazing)
C_grad = 10.0                            # 64 json plug-in for C_nabla
Lf, Lh, Lc, LG = 164.8, 33.34, 188.6, 1190.3   # superseded pressure-slot route (66 §3.2)
Lp_ring, Lp_inf = 693.0, 2.4e3          # Lp: 693 on the ring; grows to the Oseenlet/drag limit ~2.4e3 far downstream
Lp = Lp_inf
# --- plug-ins at r ~ 98-100 (INDICATIVE, 18 §5(a), 60, 64 json) ---
U_max, vbar, G_A = 1.25, 0.25, 0.15
K_T = 100

def CTA_w(Lam, k):
    f = Lf*(1 + 2*vbar + nu/98)/Lam**2
    c = Lc*2*math.sqrt(2)*nu/Lam**1.5
    h = Lh/Lam**2
    G = LG*(2*nu + 2*vbar)*2**(-1/6)/Lam**(5/3)
    p = Lp*(abs(k)*Om/Lam**2 + U_max/Lam + G_A/Lam**2 + nu)
    return dict(f=f, circ=c, h=h, G=G, p=p, tot=f + c + h + G + p)

def CTA_R(Lam, k):
    # tail T-row image = -E*(chi R_t);  ||R_t||_{L2(collar)} <= ||L_k u_t|| <= (|k|Om/L^2 + 1/L + nu + 2 vbar/L + G_A/L^2)||Delta u_t||
    return LR*(abs(k)*Om/Lam**2 + 1/Lam + nu + 2*vbar/Lam + G_A/Lam**2)

def R_lip(Lam):
    s99 = math.sqrt(99)
    jt = 2*LR*((1/Lam + C_grad/Lam**2) + (1/Lam + 1/Lam**2))/s99   # div(u_t (x) v_J) in R_t, plus weak P-row Lamb terms
    ct = 2*LR*K_T/Lam**2                                              # (c,t): i k h_Omega u_t in R_t
    tt = 2*math.sqrt(2*K_T)*LR*2**-0.5*Lam**-2*math.sqrt(1 + 3/Lam)  # (u_t.grad)u_t, L4 x L4
    return jt, ct, tt

def CTA_a(k, delta=1.0, c_sob=3.0, C_P=132.0, C_q=19.5):
    cd = 2/delta + U_max/nu + math.sqrt(abs(k)*Om/nu)
    boot = c_sob*cd**2                       # ||Delta u||_{L2} -> sup|grad w| on A (two derivatives + Sobolev)
    return C_P*nu*boot*C_q/math.sqrt(99)     # P-row nu grad^perp w -> path integral C_P -> T-row pressure slot C_q (per unit W)

def weak_lip(Lam):
    s99 = math.sqrt(99)
    jt = 2*(LG*2**(-1/6)*Lam**(-5/3)/s99 + Lp*(1/Lam + 1/Lam**2)/s99 + Lf/(Lam**2*s99))
    ct = 2*Lp*K_T/Lam**2                     # (c,t): ik h_Omega u_t in the weak P-row
    tt = 2*math.sqrt(2*K_T)*(LG*0.9086**2*Lam**(-8/3) + Lp*2**(-1/4)*1.5/Lam**2)
    return jt, ct, tt

def run(cfg, sets):
    with tempfile.NamedTemporaryFile('w', suffix='.json', delete=False, dir=HERE) as f:
        json.dump(cfg, f); p = f.name
    try:
        out = subprocess.run([sys.executable, os.path.join(HERE, 'z0z2_assemble.py'), p, '--indicative'] + sets,
                             capture_output=True, text=True).stdout
    finally:
        os.remove(p)
    keep = [l for l in out.splitlines() if l.startswith(('theta_T*', 'Z0 =', 'Z2 =', 'residual', 'VERDICT'))]
    return keep

def perron(M):
    return max(abs(np.linalg.eigvals(M)))

if __name__ == "__main__":
    base = json.load(open(os.path.join(HERE, 'z0z2_inputs.json')))
    B = ['--set=Ep_X=0', '--set=eps_round=0', '--set=A_ext=3880', '--set=b_wall=0', '--set=W_blk=0', '--set=E_nw=0']
    for Lam in (4.0, 6.03):
        print(f"\n=== Lam_P = {Lam} ===")
        for k in (0, K_T):
            print(f"C_TA^R(k={k:3d}) = {CTA_R(Lam, k):9.1f}   (Lemma 3' residual identity, RECOMMENDED)")
        jR, cR, tR = R_lip(Lam)
        print(f"Lip S-row via Lemma 3': (J,t) {jR:.1f}/theta_T, (c,t) {cR:.3g}/theta_T, (t,t) {tR:.1f}/theta_T^2")
        for k in (0, K_T):
            d = CTA_w(Lam, k)
            print(f"C_TA^w(k={k:3d}) = {d['tot']:9.1f}   (pressure-slot route, superseded) [f {d['f']:.1f}, circles {d['circ']:.2f}, h {d['h']:.2f}, G {d['G']:.1f}, pressure {d['p']:.1f}]")
        for k in (0, K_T):
            print(f"C_TA^(a)(k={k:3d}) ~ {CTA_a(k):9.3g}   (level-4 local bootstrap, order of magnitude)")
        jt, ct, tt = weak_lip(Lam)
        old = 2*142.48**2*0.564*30/Lam
        print(f"Lip S-row, (J,t) weak: {jt:.1f}/theta_T   (old Agmon bridge 2 kR^2 0.564 c_E/Lam = {old:.3g}/theta_T at c_E=30)")
        print(f"Lip S-row, (c,t) weak P-row Omega-class: {ct:.3g}/theta_T ;  (t,t) weak: {tt:.1f}/theta_T^2")
    Lam = 4.0
    jt, ct, tt = weak_lip(Lam)
    scen = {}
    # S0: as-is (bridge on, C_TA = 0: the 64 gap simply ignored)
    scen['S0 64 as-is (gap ignored)'] = (copy.deepcopy(base), B + ['--set=C_TA=0'])
    # S1: (c) tail-free last element: bridge off, C_TA = 0  (INVALID: X incomplete, 66 Lemma 1)
    c1 = copy.deepcopy(base)
    for L in c1['lip_rows']:
        if L['name'].startswith('tail -> interface sup'): L['active'] = False
    scen['S1 (c) tail-free [INVALID]'] = (c1, B + ['--set=C_TA=0'])
    # S2: recommended (b) + Lemma 3' residual transmission; S2p: superseded pressure-slot route
    jR, cR, tR = R_lip(Lam)
    for tag, (j1, t1, cta) in {"S2 (b)+Lemma3', C_TA^R(k=0)": ((jR + cR), tR, CTA_R(Lam, 0)),
                               "S2 (b)+Lemma3', C_TA^R(k=100)": ((jR + cR), tR, CTA_R(Lam, K_T)),
                               "S2p pressure-slot, C_TA^w(k=0) [superseded]": ((jt + ct), tt, CTA_w(Lam, 0)['tot'])}.items():
        c2 = copy.deepcopy(base)
        for L in c2['lip_rows']:
            if L['name'].startswith('tail -> interface sup'):
                L['expr'] = f"{j1:.6g}/theta_T"; L['name'] = 'tail -> interface (66)'
            if L['name'].startswith('tail -> T-row derivs'): L['active'] = False
        c2['lip_rows'].append({'yrow': 'S', 'name': 'tail x tail -> interface (66)', 'expr': f"{t1:.6g}/theta_T**2", 'source': '66 §3'})
        c2['params']['C_hm'] = {'value': None, 'ind': 111.6, 'status': 'INDICATIVE', 'source': '66 §4 flat model, Dirichlet lift, kappa=6.03, U_n=1'}
        c2['A_blocks']['TT'] = 'theta_T*(max(1/(nu*(1-q2)), C_hm) + beta_tc*kappa_Q)'
        c2['z0_entries'].append({'row': 't', 'col': 't', 'name': 'lift model defect', 'expr': '0.1', 'source': '66 §4.4'})
        scen[tag] = (c2, B + [f'--set=C_TA={cta:.6g}'])
    # S3: (a) level-4 local bridge: Agmon bridge row stays, C_TA^(a)
    scen['S3 (a) level-4 bridge'] = (copy.deepcopy(base), B + [f'--set=C_TA={CTA_a(0):.6g}'])
    print("\n=== assembler (64 z0z2_assemble.py, theta_T/sigma_b scan only; Lam_P = 4) ===")
    for name, (cfg, sets) in scen.items():
        print(f"-- {name}")
        for l in run(cfg, sets): print("   ", l)
    # Perron root of the block Z0 matrix (optimal diagonal scaling of c,t,g,e) vs C_TA
    print("\n=== Z0 with full diagonal scaling (Perron root of the 4x4 block-norm matrix, plug-ins, Ep=0) ===")
    print("   (edge e<-t lies on a cycle only through c<-e, g<-c, t<-g: t->e->c->g->t)")
    for C in (0, CTA_R(4.0, 0), CTA_R(4.0, K_T), CTA_w(4.0, 0)['tot'], CTA_w(4.0, K_T)['tot'], CTA_a(0)):
        #            c      t     g     e      (row <- col)
        M = np.array([[0.0,  2.0,  0.1,  0.05],
                      [0.0,  0.5,  0.02, 0.0],
                      [0.1,  0.5,  0.5,  0.0],
                      [0.09, C,    0.0,  0.0]])
        print(f"   C_TA = {C:9.3g}   rho(Z0) = {perron(M):.4f}")

    # theta_e-extended assembler: X-weight theta_e on the exterior/interface block e (64's assembler has none).
    # z_{e<-j} *= theta_e, z_{i<-e} /= theta_e; A_ext (X_e <- Y_S) *= theta_e; core Lip gets the exterior (v,v),(c,v)
    # monomials rescaled: L0 -> L0 + 2(1/theta_e^2 - 1) + 2(1/theta_e - 1).  Direct import, no edit of 64's script.
    sys.path.insert(0, HERE)
    import z0z2_assemble as Z
    print("\n=== theta_e-extended scan (theta_T, sigma_b, theta_e), Lam_P = 4, consistent GP-E baseline ===")
    def with_theta_e(cfg):
        cfg = copy.deepcopy(cfg)
        cfg['params']['theta_e'] = {'value': 1.0, 'ind': None, 'status': 'PROVED', 'source': 'scaling'}
        for e in cfg['z0_entries']:
            if e['row'] == 'e' and e['col'] != 'e': e['expr'] = f"({e['expr']})*theta_e"
            if e['col'] == 'e' and e['row'] != 'e': e['expr'] = f"({e['expr']})/theta_e"
        cfg['A_blocks']['SS'] = cfg['A_blocks']['SS'].replace('A_ext', 'A_ext*theta_e')
        for L in cfg['lip_rows']:
            if L['name'] == 'core x core -> Y_S': L['expr'] = 'L0 + 2*(1/theta_e**2 - 1) + 2*(1/theta_e - 1) + L1/sigma_b'
        return cfg
    setsB = {'Ep_X': 0, 'eps_round': 0, 'A_ext': 3880, 'b_wall': 0, 'W_blk': 0, 'E_nw': 0}
    for name, (cfg, sets) in scen.items():
        cfg = with_theta_e(cfg)
        for a in sets:
            k, v = a[6:].split('='); setsB_k = float(v)
            cfg['params'][k]['value'] = setsB_k; cfg['params'][k]['status'] = 'ASSUMED'
        best = None
        for te in [10**(x/4) for x in range(-12, 1)]:
            cfg['params']['theta_e']['value'] = te
            vals, stat, miss = Z.resolve(cfg['params'], True)
            for th in [10**(x/8) for x in range(-16, 41)]:
                for sb in [10**(x/8) for x in range(-8, 25)]:
                    r = Z.assemble(cfg, vals, th, sb); m = Z.margin(r)
                    key = (m, -r['Z0'])
                    if best is None or key > best[0]: best = (key, te, th, sb, r)
        (m, _), te, th, sb, r = best
        An = max(r['A'].values())
        tgt = (1 - r['Z0'])**2/(2*r['Z2']*An) if r['Z0'] < 1 else float('nan')
        rows = ", ".join(f"{k}={v:.3g}" for k, v in r['rows'].items())
        print(f"-- {name:44s} theta_e*={te:.3g} theta_T*={th:.3g} Z0={r['Z0']:.3g} [{rows}] Z2={r['Z2']:.3g} target={tgt:.3g}")

    print("\n=== sensitivity of S2 (k=0) in the theta_e-extended scan: which 66 inputs bind ===")
    def scan(cfg):
        best = None
        for te in [10**(x/4) for x in range(-12, 1)]:
            cfg['params']['theta_e']['value'] = te
            vals, stat, miss = Z.resolve(cfg['params'], True)
            for th in [10**(x/8) for x in range(-16, 41)]:
                for sb in [10**(x/8) for x in range(-8, 25)]:
                    r = Z.assemble(cfg, vals, th, sb); m = Z.margin(r)
                    if best is None or (m, -r['Z0']) > best[0]: best = ((m, -r['Z0']), te, th, sb, r)
        (m, _), te, th, sb, r = best
        An = max(r['A'].values()); tgt = (1 - r['Z0'])**2/(2*r['Z2']*An) if r['Z0'] < 1 else float('nan')
        lip = ", ".join(f"{n}={v:.3g}" for (y, n, v) in r['lipent'] if v > 1)
        return f"theta_e*={te:.3g} theta_T*={th:.3g} Z0={r['Z0']:.3g} Z2={r['Z2']:.3g} A={', '.join(f'{k}={v:.3g}' for k, v in r['A'].items())} target={tgt:.3g}\n        Lip>1: {lip}"
    cfg0, sets0 = scen["S2 (b)+Lemma3', C_TA^R(k=0)"]
    variants = {'S2 as run': {},
                "S2, (c,t) Omega-class row -> 0": {'lipfix': f"{jR:.6g}/theta_T"},
                'S2, no lift penalty (C_hm=46.4, defect 0)': {'C_hm': 46.4, 'nodefect': 1},
                'S2, C_TA = 0 (tail-trace cycle removed)': {'C_TA': 0.0},
                'S1 (c) for reference (INVALID)': {'S1': 1}}
    for vn, mod in variants.items():
        if 'S1' in mod:
            cfg, sets = scen['S1 (c) tail-free [INVALID]']
        else:
            cfg, sets = cfg0, sets0
        cfg = with_theta_e(cfg)
        for a in sets:
            k, v = a[6:].split('='); cfg['params'][k]['value'] = float(v); cfg['params'][k]['status'] = 'ASSUMED'
        if 'lipfix' in mod:
            for L in cfg['lip_rows']:
                if L['name'] == 'tail -> interface (66)': L['expr'] = mod['lipfix']
        if 'C_hm' in mod: cfg['params']['C_hm']['value'] = mod['C_hm']
        if 'nodefect' in mod:
            for e in cfg['z0_entries']:
                if e['name'] == 'lift model defect': e['active'] = False
        if 'C_TA' in mod: cfg['params']['C_TA']['value'] = mod['C_TA']
        print(f"-- {vn}\n        {scan(cfg)}")
