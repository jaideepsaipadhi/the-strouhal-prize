#!/usr/bin/env python3
"""87 -- collar edges e<-t (C_TA) and e<-g (E_x) re-derived; lossy-step ledger; levers; NK what-if.  FLOAT, INDICATIVE.
Inputs: 66/79 kernel constants (a1b_kernel_*.json, k = 0 values of 66), collar2_LamS.json (true single-layer constant),
collar2_ramp.json (k = 0 sub-collar constants), a4b_ttail.py (E-hat forms/responses), a4b_assemble.py (78's exact 3x3 NK assembly).
Run (after collar2_LamS.py and collar2_ramp.py):  python3 scripts/collar2_edges.py > scripts/collar2_edges.log   (~3-5 min)"""
import sys, os, json, math, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import a4b_ttail as A
nu, Om, LAM = 2/65, 0.42, 6.025
VB, GA = 0.25, 0.15            # plug-ins (66/79): sup|Ubar - e1|, sup|grad Ubar| on the collar
LAM_H = 33.34                  # 66 Laplace-kernel constant on A = [98, 99] (reproduced by collar2_ramp.py)
P = (12.0, 12.0, 1.75, 0.25, 2.0); KE = 290; KT = 287
# ---------------------------------------------------------------- kernel tables
kern = {0: (292.5, 188.6)}
for fn in ('a1b_kernel_1_2_4.json', 'a1b_kernel_8_16_32_64_128_256_400.json'):
    for k, v in json.load(open(os.path.join(HERE, fn))).items():
        kern[int(k)] = (v['Lambda_R_corr'], v['Lambda_c'])
KS = sorted(kern)
def LR(k):
    if k in kern: return kern[k][0]
    if k >= 400: return kern[400][0]*(400/k)**0.5
    lo = max(x for x in KS if x <= k); hi = min(x for x in KS if x >= k)
    if lo == 0: lo = 1
    t = math.log(k/lo)/math.log(hi/lo); return math.exp((1-t)*math.log(kern[lo][0]) + t*math.log(kern[hi][0]))
def LC(k):
    if k in kern: return kern[k][1]
    if k >= 400: return kern[400][1]
    lo = max(x for x in KS if x <= k); hi = min(x for x in KS if x >= k)
    if lo == 0: lo = 1
    t = math.log(k/lo)/math.log(hi/lo); return math.exp((1-t)*math.log(max(kern[lo][1], 1e-9)) + t*math.log(max(kern[hi][1], 1e-9)))
# ---------------------------------------------------------------- e<-t
def CTA_i(k, Lam=LAM):
    return LR(k)*(k*Om/Lam**2 + 1/Lam + nu + 2*VB/Lam + GA/Lam**2)
def CTA_ii_terms(k, Lam=LAM, cv=2):
    L = LR(k)
    return dict(laplace=LAM_H/Lam**2, u_d1chi=L/Lam**2, grad_chi=L*2*nu/Lam, u_over_r=L*nu/(98*Lam**2),
                F_transport=L*cv*VB/Lam, F_react=L*GA/Lam**2, circles=nu*LC(k)*(2**0.5 + 1)/Lam)
def CTA(k, Lam=LAM, cv=2):
    return min(CTA_i(k, Lam), sum(CTA_ii_terms(k, Lam, cv).values()))
# ---------------------------------------------------------------- e<-g  (E-hat column; per unit ||v||_g or per unit ||w P L v||)
R1 = 100.0
def trace_raw(x, y, z):   # ||d_n v||_{L2(r=100)} from ||Av||, ||grad v||, ||v|| (78 §2.3 trace + localised D^2); all w-weighted
    return math.sqrt((4/R1)*y**2 + 2*y*(A.C_B*x + 2*A.ETA1*y + A.ETA2*z))
def Ex_ii(y, z, t, w, LRK, LCK, LSK, cv=2, parts=False):
    d = dict(F=LRK*(cv*VB*y + GA*z)/w, ramp=LRK*(z + 2*nu*y + nu*z/98)/w, circles=nu*LCK*(2**0.5 + 1)*y/w,
             laplace=LAM_H*z/w, layer=LSK*nu*t/w)
    return d if parts else sum(d.values())
def Ex_i(g, K, LRK, LSK, cD):  # 78's formula
    return A.Ex_row(K, g, P, 0.5, cD, LRK, LSK)[0]

if __name__ == '__main__':
    print("87 collar2_edges.py -- collar edges e<-t, e<-g (FLOAT, IND).  Lambda_P = 6.025, main row G = 12, K_E = 290")
    LS = {int(k): v for k, v in json.load(open(os.path.join(HERE, 'collar2_LamS.json'))).items()}
    RP = json.load(open(os.path.join(HERE, 'collar2_ramp.json')))
    # ------------------------------------------------ [1] e<-t
    print("\n[1] e<-t = C_TA(k) per unit ||Delta u_t||, route (ii) (79 §1.2) vs route (i) (66/78), Lambda = 6.025")
    print("    78 used route (i) with Lambda_R(k) <= W_max ||E_k||_{L2(R^2)} (Plancherel): 97.6 (max at k = 290)")
    print("     k   Lam_R  Lam_c | route(i)  route(ii) 2vb  route(ii) vb |  (1+k)*min")
    for k in (0, 1, 2, 4, 8, 16, 32, 64, 128, 256, 287):
        a, b, c = CTA_i(k), CTA(k, cv=2), CTA(k, cv=1)
        print(f"   {k:4d} {LR(k):7.1f} {LC(k):6.2f} | {a:8.2f}  {b:9.2f}      {c:9.2f}    | {(1+k)*b:8.1f}")
    t0 = CTA_ii_terms(0)
    print("    k = 0 route (ii) breakdown: " + ", ".join(f"{k}={v:.2f}" for k, v in t0.items()) + f"  total {sum(t0.values()):.2f}")
    ks = np.arange(0, KT + 1)
    for cv in (2, 1):
        C = np.array([CTA(int(k), cv=cv) for k in ks])
        sup = C.max(); s1 = ((1+ks)*C).max(); s34 = ((1+ks)**0.75*C).max()
        l1 = math.sqrt(C[0]**2 + 2*(((1+ks[1:])*C[1:])**2).sum())
        lap = LAM_H/LAM**2
        print(f"    aggregate (cv = {cv}): per-harmonic sup {sup:.2f} | weighted l2, s = 3/4: {s34:.0f}, s = 1: {s1:.0f} | 12's l1(1+|k|) (l2->l1 C-S): {l1:.3g}"
              f"   [Laplace floor alone: s=1 {(1+KT)*lap:.0f}, s=3/4 {(1+KT)**0.75*lap:.0f}]")
    # ------------------------------------------------ [1b] cutoff placement at k = 0
    print("\n[1b] cutoff placement (k = 0, route (ii)); Lambda over the chi-support S and the ramp A_chi (collar2_ramp.json)")
    CD = 1 + 2*0.075/LAM + 0.0122/LAM**2
    print(f"    localised D^2 constant C_D = {CD:.4f}; Hardy: ||grad u||_[100-d,100] <= 2 d C_D ||Delta u||, ||u|| <= (4/3) d^2 C_D ||Delta u||")
    def lamR(r1, r2): return RP[f"{r1}-{r2}"]['LamR0']
    # current design (linear ramp [98,99], chi = 1 on [99,100]) for reference
    print(f"    current (linear ramp [98,99], support [98,100]): {CTA(0):.2f}")
    for (r1, rm, lab) in [(99, 99.5, 'quintic ramp [99, 99.5], support [99, 100]'), (99.5, 99.75, 'quintic ramp [99.5, 99.75], support [99.5, 100]'),
                          (99.75, 99.875, 'quintic ramp [99.75, 99.875], support [99.75, 100]')]:
        dl = 100 - r1; LRS, LRA = lamR(r1, 100), lamR(r1, rm)
        Lh = RP[f"{r1}-{rm}"]['Lamh']
        c1, c2 = 3.75/dl, 23.09/dl**2
        uA = min(1/LAM**2, (4/3)*dl**2*CD); gA = min(1/LAM, 2*dl*CD)
        terms = dict(laplace=Lh*c1*uA, u_d1chi=LRA*c1*uA, grad_chi=LRA*2*nu*c1*gA, u_lap_chi=LRA*nu*(c2 + c1/99)*uA,
                     F_transport=LRS*2*VB*gA, F_react=LRS*GA*uA)
        print(f"    {lab:48s}: Lam_R(S) {LRS:6.1f}, Lam_R(A) {LRA:6.1f}, Lam_h(A) {Lh:5.1f} -> C_TA(0) = {sum(terms.values()):7.2f}  [" +
              ", ".join(f"{k} {v:.2f}" for k, v in terms.items()) + "]")
    # ------------------------------------------------ [2] e<-g
    print("\n[2] e<-g per unit column norm, harmonic K = 290 (78 §6 main row)")
    sD = A.sigma_eff(P[0], P[2], 'DA'); cDA = A.cDelta('DA')
    resp = A.E_resp(KE, P, sD, cDA)
    I = dict(A.BASE); I['gT'] = 73.1/0.85
    LR_pl = A.LamR_screened(KE); LS_fl = A.LamS_est(KE)[0]
    LRK = LR(256)          # true Lambda_R at k = 256 (79), >= Lambda_R(290) (monotone)
    LCK = LC(256); LSK = LS[290]['LamS']
    g78, e78 = A.design(KE, P, I, sD, cDA, resp, LR_pl, LS_fl)
    w = KE**0.5
    print(f"    constants: Lambda_R(K) Plancherel {LR_pl:.2f} -> true(256) {LRK:.2f};  Lambda_S flat(78) {LS_fl:.1f} -> true {LSK:.1f};  Lambda_c(256) {LCK:.3f}")
    print(f"    78 g-norm design: a0={g78['a0']:.4g} a1={g78['a1']:.4g} a2={g78['a2']:.4g} Gam_E={g78['Gam']:.4g};  responses per ||wf||: x_A={resp['x']:.4g} y={resp['y']:.4g} z={resp['z']:.4g}")
    tau78 = trace_raw(g78['a2'], g78['a1'], g78['a0'])
    rows = []
    E0 = Ex_i(g78, KE, LR_pl, LS_fl, cDA); rows.append(("E0  78 as published: route (i), Plancherel Lam_R, flat Lam_S, g-norm", E0))
    E1 = Ex_i(g78, KE, LRK, LSK, cDA); rows.append(("E1  = E0 with true Lambda_R(K), Lambda_S", E1))
    E2 = Ex_ii(g78['a1'], g78['a0'], tau78, w, LR_pl, LCK, LS_fl); rows.append(("E2  route (ii) for E-hat (Lemma 87-G), 78's constants, g-norm", E2))
    E3p = Ex_ii(g78['a1'], g78['a0'], tau78, w, LRK, LCK, LSK, parts=True); E3 = sum(E3p.values())
    rows.append(("E3  route (ii) + true constants, g-norm (78 design)", E3))
    tr = trace_raw(resp['x'], resp['y'], resp['z'])
    E4p = Ex_ii(resp['y'], resp['z'], tr, w, LRK, LCK, LSK, parts=True); E4 = sum(E4p.values())
    rows.append(("E4  route (ii) + true constants, GRAPH norm ||w P L v|| (Lemma 87-N)", E4))
    E4b = Ex_ii(resp['y'], resp['z'], tr, w, LRK, LCK, LSK, cv=1)
    rows.append(("E4b = E4 with F-transport coefficient v-bar (not 2 v-bar)", E4b))
    for lab, v in rows: print(f"    {lab:72s}: {v:8.2f}")
    print("    E3 parts: " + ", ".join(f"{k} {v:.2f}" for k, v in E3p.items()) + f"  (trace/w = {tau78/w:.3f})")
    print("    E4 parts: " + ", ".join(f"{k} {v:.3f}" for k, v in E4p.items()) + f"  (trace/w = {tr/w:.3f})")
    print(f"    theta_g-free comparison (e<-g x Gam per unit data): 78 {E0*g78['Gam']:.1f}; E3 {E3*g78['Gam']:.2f}; graph norm E4 {E4:.2f} (Gam = 1)")
    # k-dependence (F3 / harmonic weight)
    print("\n[2b] k-dependence of the graph-norm e<-g (route (ii)); w_k = k^alpha; exterior weight (1+k)^s")
    ek = {}
    for k in sorted(LS):
        rk = resp if k == KE else A.E_resp(k, P, sD, cDA)
        trk = trace_raw(rk['x'], rk['y'], rk['z'])
        for al in (0.5, 0.75, 1.0):
            ek[(k, al)] = Ex_ii(rk['y'], rk['z'], trk, k**0.5, LR(k), LC(k), LS[k]['LamS'])*k**(0.5 - al)
        print(f"    k={k:5d}: x_A={rk['x']:.4g} y={rk['y']:.4g} z={rk['z']:.3g} Lam_S={LS[k]['LamS']:.1f} | E_x(k): alpha=1/2 {ek[(k,0.5)]:.3f}, 3/4 {ek[(k,0.75)]:.3f}, 1 {ek[(k,1.0)]:.3f}"
              f" | (1+k)^s E_x at alpha=1/2: s=3/4 {(1+k)**0.75*ek[(k,0.5)]:.1f}, s=1 {(1+k)*ek[(k,0.5)]:.1f}", flush=True)
    ksrt = sorted(LS)
    for al in (0.5, 0.75, 1.0):
        p = math.log(ek[(ksrt[-1], al)]/ek[(ksrt[0], al)])/math.log(ksrt[-1]/ksrt[0])
        print(f"    alpha={al}: E_x(k) ~ k^{p:.3f}  ->  sup_k (1+k)^s E_x(k) finite iff s <= {-p:.2f}")
    # ------------------------------------------------ [3] NK what-if in 78's assembly
    print("\n[3] NK what-if in 78's exact 3x3 assembly (a4b_assemble.py; per-harmonic frame of 78 §8, theta_e = 1 unless stated)")
    def Ex_patched(K, g, P_, alpha, cD, LamR, LamS):
        t = trace_raw(g['a2'], g['a1'], g['a0'])
        return Ex_ii(g['a1'], g['a0'], t, K**alpha, LR(K if K != KE else 256), LC(256), LS.get(K, LS[290])['LamS']), 0.0, t/K**alpha
    A.Ex_row = Ex_patched
    import a4b_assemble as AS
    CTA_new = max(CTA(int(k)) for k in ks)
    base5 = dict(Ep_X=0.0, kappa_QB=4.0, eps_l=0.0, L_lg=0.01, kappa_ct=0.3, beta=0.3, lam_tc=0.3, lam_gc=0.3)
    for lab, over, dov in [("P2 eps = 1e-6", dict(Ep_X=0.0), {}),
                           ("P4", dict(Ep_X=0.0, kappa_QB=4.0, eps_l=0.0, L_lg=0.01), {}),
                           ("P5", base5, {}),
                           ("P5, E_x -> graph-norm value x Gam_E^-1 (upper bound for re-plumbed row g; IND)", base5, 'graph')]:
        vals, D = AS.make_vals(over); vals['C_TA'] = CTA_new
        if dov == 'graph': vals['E_x'] = E4/D['Gam_E']
        th, r = AS.scan(vals)
        print(f"   {lab}: C_TA = {vals['C_TA']:.2f}, E_x = {vals['E_x']:.2f} (redesigned g-norm: lam={D['lam_E']:.3g}, a2={D['a2']:.3g}, Gam_E={D['Gam_E']:.3g})")
        AS.show(lab, vals, th, r)
        th, r = AS.scan(vals, te_free=True); AS.show(lab + " [theta_e free]", vals, th, r)
    print("\n[3b] eps threshold at P5 with the new C_TA, E_x (redesigned g-norm)")
    for eps in (1e-3, 3e-4, 1e-4, 3e-5, 1e-5):
        vals, D = AS.make_vals(dict(base5, Ep_X=eps)); vals['C_TA'] = CTA_new
        th, r = AS.scan(vals)
        print(f"   eps={eps:.0e}: Z0={r['Z0']:.3g} (row {max(r['rows'], key=r['rows'].get)}), Z2={r['Z2']:.3g}, target={r['tgt']:.3g}, theta=({th[0]:.3g},{th[1]:.3g},{th[2]:.3g})", flush=True)
    json.dump(dict(CTA_perharm=CTA_new, E=dict(E0=E0, E1=E1, E2=E2, E3=E3, E4=E4, E4b=E4b), LamS=LSK, LamR_K=LRK,
                   resp=resp), open(os.path.join(HERE, 'collar2_edges.json'), 'w'), indent=1, default=float)
