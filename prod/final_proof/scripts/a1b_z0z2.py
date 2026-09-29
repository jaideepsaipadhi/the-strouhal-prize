# 79_OUTER_EDGE_V2 §3-§4: C_TA(k) with the true E_k kernel and the (1+|k|) output weight; the Lip rows of 66 §3.5
# with the harmonic bookkeeping; the theta_e-extended NK scan with ALL exterior Lip rows rescaled.
# FLOAT, every input INDICATIVE / plug-in.  64's z0z2_assemble.py and z0z2_inputs.json are imported, not edited.
# Inputs: a1b_kernel_*.json (a1b_kernel.py), a1b_lift.log value C_hm (read below), 66's k = 0 constants.
# Usage: python3 a1b_z0z2.py      (~4 min)
import json, glob, copy, math, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import z0z2_assemble as Z

nu, Om = 2/65, 0.42
U_max, vbar, G_A, C_grad = 1.25, 0.25, 0.15, 10.0      # 66 plug-ins (P10-2 must measure)
LR0, Lc0, Lh = 292.5, 188.6, 33.34                     # k = 0: a1_weak.log / a1_weak_full.log (66)
SQ2p1 = math.sqrt(2) + 1                               # trace: ||u||_{C98} + ||u||_{C99} <= (sqrt2 + 1)||grad u|| (u(100)=0)

# ---------------------------------------------------------------- kernel table
tab = {0: dict(LR=LR0, Lc=Lc0)}
for f in glob.glob(os.path.join(HERE, 'a1b_kernel_*.json')):
    for k, v in json.load(open(f)).items():
        tab[int(k)] = dict(LR=v.get('Lambda_R_corr', v['Lambda_R']), Lc=v['Lambda_c'], LRraw=v['Lambda_R'])
KC = sorted(tab)
def LR(k):   # conservative (monotone-decreasing assumption): value at the largest computed k' <= |k|
    k = abs(k); kk = max(x for x in KC if x <= k); return tab[kk]['LR']
def LC(k):
    k = abs(k); kk = max(x for x in KC if x <= k); return tab[kk]['Lc']

def ell0(Lam):
    return 1/Lam + nu + 2*vbar/Lam + G_A/Lam**2
def c_i(k, Lam):            # 66 route: T = -E_k*(chi R_t), ||R_t|| <= ||L_k u_t||
    return LR(k)*(abs(k)*Om/Lam**2 + ell0(Lam))
def c_ii(k, Lam):           # lambda-free route (79 §1.2): T = grad N*(h) + E_k*(comm) + E_k*(chi div F_t); valid for every k
    comm = 1/Lam**2 + 2*nu/Lam + nu/(98*Lam**2)
    return Lh/Lam**2 + LR(k)*(comm + 2*vbar/Lam + G_A/Lam**2) + nu*LC(k)*SQ2p1/Lam
def c0(k, Lam):
    return min(c_i(k, Lam), c_ii(k, Lam))
def c_ct(k, Lam):           # (c,t) Omega-class row coefficient per unit |h_Omega| (i k h u_t in R_t)
    if k == 0: return 0.0
    r1 = LR(k)*abs(k)/Lam**2
    r2 = (Lh/Lam**2 + LR(k)*(1/Lam + nu + 1/Lam**2 + 2*nu/Lam + nu/(98*Lam**2)) + nu*LC(k)*SQ2p1/Lam)/Om
    return min(r1, r2)
def WK(K, s=1.0):
    ks = np.arange(-K + 1, K); return math.sqrt(np.sum((1 + np.abs(ks))**(2*s)))

def CTA_l1(K, Lam):         # exterior l^1(1+|k|) (12), tail l^2_k (47): Cauchy-Schwarz over |k| < K
    ks = np.arange(-K + 1, K); return math.sqrt(sum(((1 + abs(k))*c0(k, Lam))**2 for k in ks))
def CTA_l2s(K, Lam, s):     # exterior weighted l^2, weight (1+|k|)^s: diagonal map, sup over k
    return max((1 + k)**s*c0(k, Lam) for k in range(K))

def lip_rows(K, Lam, norm='l1', s=1.0):
    s99 = math.sqrt(99)
    base_jt = 2*LR0*((1/Lam + C_grad/Lam**2) + (1/Lam + 1/Lam**2))/s99       # 66 (J,t) per harmonic pair
    base_tt = 2*LR0*2**-0.5*Lam**-2*math.sqrt(1 + 3/Lam)                      # 66 (t,t) per harmonic pair
    ks = np.arange(-K + 1, K)
    if norm == 'l1':
        jt = base_jt*WK(K)                                   # sum_l (1+|l|)||t_l|| <= W_K ||t||_T
        ct = 2*math.sqrt(sum(((1 + abs(k))*c_ct(k, Lam))**2 for k in ks))
        tt = base_tt*WK(K)**2
    else:
        jt = base_jt*K**s                                    # (1+|k|)^s <= (1+|j|)^s (1+|l|)^s, sup_l (1+|l|)^s
        ct = 2*max((1 + k)**s*c_ct(k, Lam) for k in range(K))
        tt = base_tt*WK(K, s)*K**s
    return jt, ct, tt

def perron(M):
    return max(abs(np.linalg.eigvals(M)))

def read_Chm():
    try:
        vals = [float(l.split('|')[1].split()[0]) for l in open(os.path.join(HERE, 'a1b_lift.log'))
                if l.strip().startswith('603') and '|' in l]
        return max(vals)
    except Exception:
        return 111.6

if __name__ == "__main__":
    print("kernel table (Lambda_R deficit-corrected, Lambda_c):", {k: (round(v['LR'], 2), round(v['Lc'], 2)) for k, v in sorted(tab.items())})
    C_hm = read_Chm(); print(f"C_hm (real-annulus lift inverse, max over the a1b_lift.log runs at M_far = 603) = {C_hm:.2f}")
    for Lam in (4.0, 6.03):
        print(f"\n=== Lam_P = {Lam}:  per-k entries (unweighted and x(1+|k|)) ===")
        print("     k   Lambda_R   route(i)   route(ii)    c0(k)   (1+|k|)c0   c_ct(k)")
        for k in KC:
            print(f"  {k:4d}  {LR(k):8.2f}  {c_i(k, Lam):9.2f}  {c_ii(k, Lam):9.2f}  {c0(k, Lam):8.2f}  {(1+k)*c0(k, Lam):9.1f}  {c_ct(k, Lam):8.2f}")
        for K in (26, 100, 130, 193, 287):
            print(f"  K = {K:3d}: C_TA l1(1+|k|) exterior (Cauchy-Schwarz over |k|<K) = {CTA_l1(K, Lam):10.4g};"
                  f"  weighted-l2 exterior s=1: {CTA_l2s(K, Lam, 1.0):9.4g}, s=0.75: {CTA_l2s(K, Lam, 0.75):9.4g};"
                  f"  k=0 alone: route (i) (66) {c_i(0, Lam):.1f}, route (ii) {c_ii(0, Lam):.1f}")
    Lam = 4.0; K_T = 100
    print(f"\n=== Lip rows (Lam_P = 4, K_T = {K_T}) ===")
    old = (70.3, 3.66e3, 484)
    for nm, args in (('l1(1+|k|) exterior', ('l1', 1.0)), ('weighted-l2 s=1', ('l2', 1.0)), ('weighted-l2 s=0.75', ('l2', 0.75))):
        jt, ct, tt = lip_rows(K_T, Lam, *args)
        print(f"  {nm:22s}: (J,t) {jt:9.4g}/theta_T   (c,t) {ct:9.4g}/theta_T   (t,t) {tt:9.4g}/theta_T^2   [66: {old[0]}, {old[1]:.3g}, {old[2]}]")

    # ------------------------------------------------ Perron root of the 4x4 block matrix (66 §6(i)), theta_e-free
    print("\n=== rho(Z0) of the 4x4 block matrix (c,t,g,e), plug-ins, Ep = 0 (the e<-t edge is only on the cycle t->e->c->g->t) ===")
    for tag, C in (('C_TA = 0', 0), ('66 k=0 kernel, route (i) (121)', c_i(0, Lam)), ('79 k=0, route (ii)', c0(0, Lam)), ('l1, K=26', CTA_l1(26, Lam)),
                   ('l1, K=100', CTA_l1(100, Lam)), ('l1, K=287', CTA_l1(287, Lam)), ('l2 s=1, K=100', CTA_l2s(100, Lam, 1.0)),
                   ('l2 s=1, K=287', CTA_l2s(287, Lam, 1.0))):
        M = np.array([[0.0, 2.0, 0.1, 0.05], [0.0, 0.5, 0.02, 0.0], [0.1, 0.5, 0.5, 0.0], [0.09, C, 0.0, 0.0]])
        print(f"   {tag:32s} C_TA = {C:9.4g}   rho(Z0) = {perron(M):.4f}")
    Cstar = None
    lo, hi = 0.0, 1e7
    for _ in range(80):
        mid = (lo + hi)/2
        M = np.array([[0.0, 2.0, 0.1, 0.05], [0.0, 0.5, 0.02, 0.0], [0.1, 0.5, 0.5, 0.0], [0.09, mid, 0.0, 0.0]])
        lo, hi = (mid, hi) if perron(M) < 1 else (lo, mid)
    print(f"   rho(Z0) = 1 at C_TA = {lo:.4g}  (with the placeholders z_ce = 0.05, z_gc = 0.1, c_tg = 0.02)")

    # ------------------------------------------------ theta_e-extended assembler, exterior Lip rows ALL rescaled
    base = json.load(open(os.path.join(HERE, 'z0z2_inputs.json')))
    setsB = {'Ep_X': 0, 'eps_round': 0, 'A_ext': 3880, 'b_wall': 0, 'W_blk': 0, 'E_nw': 0}

    def cfg_S2(C_TA, jt, ct, tt, Chm, defect=0.1, Cs=1.0, full_ext=True):
        c = copy.deepcopy(base)
        for L in c['lip_rows']:
            if L['name'].startswith('tail -> interface sup'):
                L['expr'] = f"{jt + ct:.6g}/theta_T"; L['name'] = 'tail -> interface (79)'
            if L['name'].startswith('tail -> T-row derivs'): L['active'] = False
        c['lip_rows'].append({'yrow': 'S', 'name': 'tail x tail -> interface (79)', 'expr': f"{tt:.6g}/theta_T**2", 'source': '79 §3'})
        c['params']['C_hm'] = {'value': Chm, 'ind': None, 'status': 'INDICATIVE', 'source': '79 §2 real annulus'}
        c['A_blocks']['TT'] = 'theta_T*(max(1/(nu*(1-q2)), C_hm) + beta_tc*kappa_Q)'
        c['z0_entries'].append({'row': 't', 'col': 't', 'name': 'lift model defect', 'expr': f'{defect}', 'source': '79 §2'})
        c['params']['theta_e'] = {'value': 1.0, 'ind': None, 'status': 'PROVED', 'source': 'scaling'}
        for e in c['z0_entries']:
            if e['row'] == 'e' and e['col'] != 'e': e['expr'] = f"({e['expr']})*theta_e"
            if e['col'] == 'e' and e['row'] != 'e': e['expr'] = f"({e['expr']})/theta_e"
        c['A_blocks']['SS'] = c['A_blocks']['SS'].replace('A_ext', 'A_ext*theta_e')
        for L in c['lip_rows']:
            if L['name'] == 'core x core -> Y_S':
                if full_ext:   # 18 rows 7 (v,v) 2/te^2, 8 (c,v) 2/te, T1 (n_v,n_v)/(v,v) 2 max(1,1/te^2); x C_s for a weighted-l2 exterior
                    L['expr'] = (f'L0 + ({Cs}*2*(1/theta_e**2) - 2) + (2/theta_e - 2) + ({Cs}*2*max(1, 1/theta_e**2) - 2) + L1/sigma_b')
                else:          # 66 as run (rows 7-8 only, C_s = 1)
                    L['expr'] = 'L0 + 2*(1/theta_e**2 - 1) + 2*(1/theta_e - 1) + L1/sigma_b'
        for k, v in setsB.items():
            c['params'][k]['value'] = v; c['params'][k]['status'] = 'ASSUMED'
        c['params']['C_TA']['value'] = C_TA; c['params']['C_TA']['status'] = 'ASSUMED'
        return c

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
        rows = ", ".join(f"{k}={v:.3g}" for k, v in r['rows'].items())
        return f"theta_e*={te:.3g} theta_T*={th:.3g} Z0={r['Z0']:.3g} [{rows}] Z2={r['Z2']:.3g} target={tgt:.3g}"

    jt66, ct66, tt66 = 70.3, 3.66e3, 484.0
    jt1, ct1, tt1 = lip_rows(K_T, Lam, 'l1')
    jt2, ct2, tt2 = lip_rows(K_T, Lam, 'l2', 1.0)
    jt3, ct3, tt3 = lip_rows(K_T, Lam, 'l2', 0.75)
    scen = {
        "R0  66 S2 re-run (rows 7-8 only, C_hm 111.6)": cfg_S2(c_i(0, Lam), jt66, ct66, tt66, 111.6, full_ext=False),
        "R1  66 S2 + full exterior Lip (rows 7, 8, T1)": cfg_S2(c_i(0, Lam), jt66, ct66, tt66, 111.6),
        "R2  R1 + real-annulus C_hm": cfg_S2(c_i(0, Lam), jt66, ct66, tt66, C_hm),
        "R2b R2 with the k = 0 route (ii) C_TA (k = 0 only, as 66)": cfg_S2(c0(0, Lam), jt66, ct66, tt66, C_hm),
        "R3  R2, C_TA = sup_k (1+|k|)c0(k) (per-harmonic, no l2->l1 sum)": cfg_S2(max(c0(k, Lam)*(1+k) for k in range(K_T)), jt66, ct66, tt66, C_hm),
        "R4  l1(1+|k|) exterior, K_T=100: C_TA + Lip rows (79)": cfg_S2(CTA_l1(K_T, Lam), jt1, ct1, tt1, C_hm),
        "R5  R4 with C_TA -> 0 (placeholder cycle cut)": cfg_S2(0.0, jt1, ct1, tt1, C_hm),
        "R6  weighted-l2 s=1 exterior (C_s=2.14), K_T=100": cfg_S2(CTA_l2s(K_T, Lam, 1.0), jt2, ct2, tt2, C_hm, Cs=2.14),
        "R7  R6 with C_TA -> 0": cfg_S2(0.0, jt2, ct2, tt2, C_hm, Cs=2.14),
        "R8  weighted-l2 s=0.75 exterior (C_s=2.89), K_T=100": cfg_S2(CTA_l2s(K_T, Lam, 0.75), jt3, ct3, tt3, C_hm, Cs=2.89),
        "R9  R8 with C_TA -> 0": cfg_S2(0.0, jt3, ct3, tt3, C_hm, Cs=2.89),
    }
    print(f"\n=== theta_e-extended scan (theta_e in [1e-3, 1], theta_T, sigma_b), Lam_P = 4, consistent GP-E baseline ===")
    print(f"    Lip rows: 66 (J,t)+(c,t) = {jt66 + ct66:.4g}, (t,t) {tt66};  79 l1: {jt1 + ct1:.4g}, {tt1:.4g};  79 l2 s=1: {jt2 + ct2:.4g}, {tt2:.4g}")
    for name, cfg in scen.items():
        print(f"-- {name:58s} C_TA={cfg['params']['C_TA']['value']:.4g}\n       {scan(cfg)}", flush=True)
