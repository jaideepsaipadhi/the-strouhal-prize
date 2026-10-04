#!/usr/bin/env python3
"""102 (r101) -- rerun of 84's NK assembly (Z0 Perron, eps*, Z2, target window) with the v23 inputs of 101 (weighted tail
slot l2(1+|k|)).  FLOAT, INDICATIVE.  Imports r78_param / r78_nk / r78_thresh / a4b_assemble / kn0_rows UNMODIFIED.
Inputs changed vs 84 (r78_main, SP1, alpha = 1, K_E = 290):
  C_TA      -> (sum_{|k|<K} cta(k)^2)^{1/2}   (101 L101-1; = 681 at K 290), plus the 300 low-k-kernel-corrected estimate
  S_Jt      -> 99 §3.2 (J,t) row with w_k removed: bjt (S_R' + S_H'), S_R' = (sum Lam_R^2)^{1/2}, S_H' = max_{K<=k<2K} Lam_R
  S_Om_t    -> 99 §3.2 (c,t) row with w_k removed: 2 (sum c_ct(k)^2)^{1/2}                        (101 L101-1/2)
  S_tt      -> 99 §3.2 (t,t) row with w_k removed: btt (T_L' + T_H'), T_L' = sum Lam_R           (101 L101-2)
  E_x       -> 40.2 (87 Lemma 87-G, g-norm) and 5.29 (87-N own energy slot; conditional)
  g<-P~     -> G_P = C_tr sup k/(1+k) = 0.665 (98 at alpha = 1, REFEREE MF4), booked as in r78_thresh (P~ in the e group)
  K_E       -> 290 (84 design) and 160 (101 L101-3): the 78 E-hat/joint design at 160 is attempted; if absent, 290's
               A_t/A_g/... are used and the run is LABELLED OPTIMISTIC.
Variant 'Sgt_w': 84 §5.2's E x T bound redone with the tail in l2(w) (||(1+j)a||_l1 <= sqrt(2K-1)||a||_l2(w),
  ||a||_l1 <= (sum w^-2)^{1/2}||a||_l2(w)); elementary, not refereed.
Run: python3 scripts/r101_nk.py > scripts/r101_nk.log    (~3-6 min)
"""
import sys, os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
_argv = sys.argv; sys.argv = [sys.argv[0]]
import kn0_rows as KR
sys.argv = _argv
import r78_param as R
import r78_nk as N
import r78_thresh as T
import a4b_assemble as B

KJ = json.load(open(os.path.join(HERE, 'kn0_rows.json')))
PK = {int(k): v for k, v in KJ['per_k'].items()}
GP = 0.664861 * 1.0        # 98: C_tr * sup_{k>=K} k/(1+k) -> 1 at alpha = s = 1
GROUPS = ('c', 't', 'g', 'e', 'l')

def rows_w(K):
    """101-weighted rows from kn0_rows (per-k from kn0_rows.json for |k|<290, kn0_rows.LR beyond)."""
    ks = range(-K + 1, K)
    LR = lambda k: PK[abs(k)]['LR'] if abs(k) < 290 else KR.LR(k)
    cta = lambda k: PK[abs(k)]['cta']
    CTA_w = math.sqrt(sum(cta(k)**2 for k in ks))
    CTA_old = math.sqrt(sum(((1 + abs(k))*cta(k))**2 for k in ks))
    s99 = math.sqrt(99); Lam = KR.Lam
    bjt = 2*((1/Lam + KR.C_grad/Lam**2) + (1/Lam + 1/Lam**2))/s99
    btt = 2*2**-0.5*Lam**-2*math.sqrt(1 + 3/Lam)
    SR = math.sqrt(sum(LR(k)**2 for k in ks)); SH = max(KR.LR(k) for k in range(K, 2*K))
    SR_old = math.sqrt(sum(((1 + abs(k))*LR(k))**2 for k in ks))
    TL = sum(LR(k) for k in ks); TL_old = sum((1 + abs(k))*LR(k) for k in ks)
    TH = min(math.sqrt(sum(KR.LR(k)**2 for k in range(K, 2*K)))*math.sqrt(2), max(KR.LR(k) for k in range(K, 2*K))*math.sqrt(2*K - 1))
    jt = bjt*(SR + SH); ct = 2*math.sqrt(sum(KR.c_ct(k)**2 for k in ks)); tt = btt*(TL + TH)
    return dict(C_TA=CTA_w, C_TA_old=CTA_old, SR=SR, SR_old=SR_old, SH=SH, TL=TL, TL_old=TL_old, TH=TH, jt=jt, ct=ct, tt=tt)

def Sgt_w(r):
    L, M, K = r['L'], r['L']['M'], r['K']; sq = math.sqrt(2*K)
    old = min(M['Mg0']*M['Mt0']*M['Cs'], (1 + sq)*(M['Mt0'] + sq*M['Mg0']))
    Cw = math.sqrt(sum((1 + abs(j))**-2 for j in range(-K + 1, K)))
    new = min(M['Mg0']*math.sqrt(2*K - 1)*M['Cs'], (1 + sq)*(math.sqrt(2*K - 1) + Cw*M['Mg0']))
    return L['S_gt']*new/old, Cw

def base_vals(r, W, eps, CTA, Ex, sgt=None):
    v = N.vals_for(r, dict(N.P4, Ep_X=eps))
    v['cP'] = GP; v['MPf'] = 1.0
    v['C_TA'] = CTA; v['E_x'] = Ex
    v['lip_S_Jt'] = W['jt']; v['lip_S_Om_t'] = W['ct']; v['lip_S_tt'] = W['tt']
    if sgt is not None: v['lip_S_gt'] = sgt
    return v

def Zmat(v, withP=True):
    """unscaled Z0 matrix M (all theta = 1; entry theta_i M_ij / theta_j form), P~ entries in the e column iff withP."""
    ns = dict(v, theta_T=1.0, theta_g=1.0, theta_l=1.0, sigma_b=100.0, theta_e=1.0)
    if not withP: ns['cP'] = 0.0
    M = np.zeros((5, 5))
    for rr, c, n, x in T.B.Z0:
        cc = 'e' if c == 'P' else c
        M[GROUPS.index(rr), GROUPS.index(cc)] += float(B.ev(x, ns))
    return M

def perron(v, withP=True):
    return float(max(abs(np.linalg.eigvals(Zmat(v, withP)))))

def bis(f, lo, hi, n=40):
    """largest x in [10^lo,10^hi] with f(x) True (f monotone decreasing); None if f(10^lo) False."""
    if not f(10**lo): return None
    if f(10**hi): return 10**hi
    for _ in range(n):
        m = (lo + hi)/2
        if f(10**m): lo = m
        else: hi = m
    return 10**lo

def best_target(v):
    rr = T.ev(v); z0 = rr['Z0']; ok = z0 < 1
    TE, TH, TG, TL = T.MESH
    if not ok.any():
        i = np.unravel_index(np.argmin(z0), z0.shape); return dict(Z0grid=float(z0[i]), F=0.0)
    tg = np.where(ok, rr['tgt'], 0); i = np.unravel_index(np.argmax(tg), tg.shape)
    pick = lambda x: float(np.broadcast_to(x, z0.shape)[i])
    th = (float(TH[i]), float(TG[i]), float(TL[i]), float(TE[i]))
    t, g, l, e = th
    lipS = {'core': max(1, 1/e**2)*(v['L0'] + v['L1']/100), 'S_Jt': v['lip_S_Jt']/t, 'S_Om_t': v['lip_S_Om_t']/t, 'S_tt': v['lip_S_tt']/t**2,
            'S_gg': v['lip_S_gg']/g**2, 'S_gc': v['lip_S_gc']/g, 'S_gt': v['lip_S_gt']/(g*t), 'S_Om_g': v['lip_S_Om_g']/g}
    return dict(Z0grid=pick(z0), F=float(tg[i]), Z2=pick(rr['Z2']), An=pick(rr['An']), th=th,
                z2={k: pick(x) for k, x in rr['z2'].items()}, a={k: pick(x) for k, x in rr['a'].items()},
                lip={k: pick(x) for k, x in rr['lip'].items()}, lipS=lipS,
                thT=(float(TH[ok].min()), float(TH[ok].max())), thg=(float(TG[ok].min()), float(TG[ok].max())))

def single_thresholds(v, eps):
    """for each pending constant: largest value keeping Perron < 1 with the others at their inputs (factor = input/threshold)."""
    out = {}
    for key, lo, hi in (('C_TA', -3, 6), ('E_x', -4, 4), ('z_ce', -5, 1), ('L_lg', -5, 1), ('cP', -6, 1)):
        x0 = v[key] if key != 'cP' else GP
        thr = bis(lambda x: perron(dict(v, **{key: x}), True) < 1, lo, hi)
        out[key] = (x0, thr, (x0/thr) if thr else math.inf)
    return out


def perron_theta(v, withP):
    M = Zmat(v, withP); w, V = np.linalg.eig(M); i = int(np.argmax(abs(w))); x = np.abs(np.real(V[:, i])) + 1e-300
    x = x/x[0]          # theta_c = 1
    return dict(zip(GROUPS, 1/x))

def opt_target(v, withP):
    """maximise F = (1-Z0)^2/(2 Z2 ||A||) over (theta_T, theta_g, theta_l, theta_e) by Nelder-Mead from the Perron scaling."""
    from scipy.optimize import minimize
    if not withP: v = dict(v, cP=0.0)
    th0 = perron_theta(v, withP)
    def ev1(p):
        t, g, l, e = np.exp(p)
        rr = B.evaluate(v, np.array(t), np.array(g), np.array(l), np.array(100.0), np.array(min(e, 1.0)))
        return rr
    def f(p):
        rr = ev1(p); z = float(rr['Z0'])
        return -math.log(float(rr['tgt'])) if z < 1 else 1e3 + z
    best = None
    for s in (np.log([th0['t'], th0['g'], th0['l'], min(th0['e'], 1.0)]),) + tuple(np.log([a, b, c, d]) for a in (1e2, 1e3) for b in (30, 300) for c in (1e3, 1e4) for d in (0.1, 1.0)):
        r = minimize(f, s, method='Nelder-Mead', options=dict(xatol=1e-4, fatol=1e-7, maxiter=4000))
        if best is None or r.fun < best.fun: best = r
    rr = ev1(best.x); t, g, l, e = np.exp(best.x); e = min(e, 1.0)
    A = {k: float(x) for k, x in rr['a'].items()}
    SSparts = dict(A_core=v['A_core'], th_e_A_ext=e*v['A_ext'], th_l_C_hmK=l*v['C_hmK'])
    lipS = {'core': max(1, 1/e**2)*(v['L0'] + v['L1']/100), 'S_gg': v['lip_S_gg']/g**2, 'S_gt': v['lip_S_gt']/(g*t), 'S_Om_g': v['lip_S_Om_g']/g,
            'S_gc': v['lip_S_gc']/g, 'S_Om_t': v['lip_S_Om_t']/t, 'S_Jt': v['lip_S_Jt']/t, 'S_tt': v['lip_S_tt']/t**2}
    return dict(Z0=float(rr['Z0']), F=float(rr['tgt']) if float(rr['Z0']) < 1 else 0.0, Z2=float(rr['Z2']), An=float(rr['An']), th=(t, g, l, e),
                z2={k: float(x) for k, x in rr['z2'].items()}, a=A, SS=SSparts, lipS=lipS, lip={k: float(x) for k, x in rr['lip'].items()}, perron=perron(v, withP))

def thresholds_dec(v):
    out = {}
    for key, lo, hi in (('C_TA', -3, 6), ('E_x', -4, 4), ('z_ce', -5, 1), ('L_lg', -5, 1), ('A_c_scale', -4, 0)):
        if key == 'A_c_scale':
            thr = bis(lambda x: perron(dict(v, Ep_X=v['Ep_X']*x), False) < 1, lo, hi); out['eps (core defect)'] = (v['Ep_X'], thr and thr*v['Ep_X'], (1/thr) if thr else math.inf); continue
        thr = bis(lambda x: perron(dict(v, **{key: x}), False) < 1, lo, hi)
        out[key] = (v[key], thr, (v[key]/thr) if thr else math.inf)
    return out

def part2(r, res):
    print("\n\n=== PART 2: optimised target (Nelder-Mead over theta from the Perron scaling), K_E = 290, E x T row = l2(w) variant ===")
    W = rows_w(290); sgt, _ = Sgt_w(r)
    for CT in (W['C_TA'], 300.0):
        for Ex in (40.2, 5.29):
            for withP in (False, True):
                pl = 'P~ decoupled (OPTIMISTIC)' if not withP else 'P~ in e'
                print(f"\n  -- C_TA={CT:.0f} E_x={Ex} [{pl}]")
                for eps in (1e-7, 1e-6, 1e-5, 3e-5, 1e-4):
                    v = base_vals(r, W, eps, CT, Ex, sgt)
                    o = opt_target(v, withP)
                    if o['Z0'] >= 1:
                        print(f"     eps={eps:.0e}: Perron {o['perron']:.3g}; no theta with Z0<1 found"); continue
                    need = (1 - o['Z0'])**2/(2*o['An']*1e-12)
                    dom = max(o['lipS'], key=o['lipS'].get); ssd = max(o['SS'], key=o['SS'].get)
                    print(f"     eps={eps:.0e}: Perron {o['perron']:.3g}  Z0 {o['Z0']:.3g}  F* {o['F']:.3g}  Z2 {o['Z2']:.3g}  ||A|| {o['An']:.3g}  th(T,g,l,e)=(" + ",".join(f"{x:.3g}" for x in o['th']) + ")"
                          f"\n         Z2 needed for F=1e-12: {need:.3g} (x{o['Z2']/need:.3g});  z2 " + ", ".join(f"{k}={x:.3g}" for k, x in o['z2'].items())
                          + "\n         a: " + ", ".join(f"{k}={x:.3g}" for k, x in o['a'].items()) + f" | a_SS parts " + ", ".join(f"{k}={x:.3g}" for k, x in o['SS'].items()) + f" (max {ssd})"
                          + "\n         Lip " + ", ".join(f"{k}={x:.3g}" for k, x in o['lip'].items()) + " | Lip_S " + ", ".join(f"{k}={x:.3g}" for k, x in o['lipS'].items()) + f" (dominant {dom})", flush=True)
                    res.setdefault('part2', {})[f"CT={CT:.0f} Ex={Ex} {pl} eps={eps:g}"] = dict(Z0=o['Z0'], F=o['F'], Z2=o['Z2'], An=o['An'], th=o['th'], need=need, dom=dom, ssd=ssd)
                if not withP:
                    for eps in (1e-4, 3e-4):
                        st = thresholds_dec(base_vals(r, W, eps, CT, Ex, sgt))
                        print(f"     single-constant thresholds (P~ decoupled, Perron<1) eps={eps:.0e}: " +
                              "; ".join(f"{k} {x0:.3g} < {('%.3g' % t) if t else 'none'} (x{f:.3g})" for k, (x0, t, f) in st.items()))
                        res.setdefault('part2', {})[f"thr_dec CT={CT:.0f} Ex={Ex} eps={eps:g}"] = {k: dict(val=x0, thr=t, factor=f if math.isfinite(f) else None) for k, (x0, t, f) in st.items()}
                else:
                    # joint threshold on the P~ loops: t<-P~ x C_TA and g<-P~ x E_x
                    e = r['e']; gT = 73.1/(1 - 0.15)
                    print(f"     P~ loops: t<-P~ * e<-t = gT lY d G_P C_TA = {gT*e['lY']*e['d']*GP*CT:.3g};  g<-P~ * e<-g = Gh d G_P E_x = {e['Gh']*e['d']*GP*Ex:.3g}")

if __name__ == '__main__':
    print("102 r101_nk.py -- 84 NK assembly rerun with the 101 weighted-tail inputs. FLOAT, INDICATIVE. P4 placeholders (z_ce = 0.05, L_lg = 0.01, kappa_QB = 4).")
    res = {}
    # ---- design availability at K_E = 160
    r160 = None
    try:
        r160 = R.run(1.0, 160, 'SP1')
    except Exception as ex:
        print("R.run(1, 160, SP1) raised:", ex)
    if r160 is None:
        print("[K=160] 78 E-hat design: NONE (q <= 0.9 not attainable) -> A_t/A_g at 160 UNAVAILABLE")
    else:
        print(f"[K=160] 78 E-hat design exists: rho^={r160['e']['rho']:.4g}  A_t={r160['e']['A_t']:.4g} A_g={r160['e']['A_g']:.4g}"
              + ("  -> JOINT BLOCK NOT INVERTIBLE (rho^ >= 1): A_t/A_g at 160 UNAVAILABLE" if not r160['e']['rho'] < 1 else ""))
    r = R.run(1.0, 290, 'SP1'); e = r['e']
    print(f"[K=290 design] rho^={e['rho']:.4g} d={e['d']:.4g} Gh={e['Gh']:.4g} A_c={e['A_c']:.4g} A_t={e['A_t']:.4g} A_g={e['A_g']:.4g}")
    print(f"   loop g<-P~ x e<-g : Gh d G_P = {e['Gh']*e['d']*GP:.4g}  => theta-free necessary E_x < {1/(e['Gh']*e['d']*GP):.4g} (P~ in e group)")
    for K in (290, 160):
        W = rows_w(K)
        sgt, Cw = Sgt_w(r)
        if K == 160 and (r160 is None or not r160['e']['rho'] < 1):
            sgt = None   # E x T variant uses 290's Mg0; skip at 160
        print(f"\n=== K_E = {K} {'(A_t/A_g/design from K=290: OPTIMISTIC)' if K == 160 else ''} ===")
        print(f" C_TA: old l2->l1(w) {W['C_TA_old']:.4g} -> weighted-tail {W['C_TA']:.4g}")
        print(f" S_R: {W['SR_old']:.4g} -> {W['SR']:.4g} (+S_H' {W['SH']:.3g});  T_L: {W['TL_old']:.4g} -> {W['TL']:.4g} (+T_H' {W['TH']:.3g})")
        print(f" rows: (J,t) {W['jt']:.4g} [99: {KJ['jt']:.4g}; 84 r78: {r['L']['S_Jt']:.4g}]  (c,t) {W['ct']:.4g} [99: {KJ['ct']:.4g}; 84: {r['L']['S_Om_t']:.4g}]"
              f"  (t,t) {W['tt']:.4g} [99: {KJ['tt']:.4g}; 84: {r['L']['S_tt']:.4g}]")
        print(f" S_gt: 84 {r['L']['S_gt']:.4g};  l2(w)-tail variant {Sgt_w(r)[0]:.4g} (C_w = {Cw:.4f});  S_gg {r['L']['S_gg']:.4g} (unchanged: E x E)")
        res[K] = {}
        cases = [('C_TA=%.0f' % W['C_TA'], W['C_TA']), ('C_TA=300', 300.0)]
        for lab, CT in cases:
            for Ex in (40.2, 5.29):
                for sg_lab, sg in (('Sgt 84', None), ('Sgt_w', sgt)):
                    if sg_lab == 'Sgt_w' and sg is None: continue
                    tag = f"K={K} {lab} E_x={Ex} {sg_lab}"
                    print(f"\n  -- {tag}")
                    rec = {}
                    for withP in (True, False):
                        pl = 'P~ in e (98/MF4)' if withP else 'P~ decoupled, row-free (OPTIMISTIC)'
                        pr = {eps: perron(base_vals(r, W, eps, CT, Ex, sg), withP) for eps in (1e-6, 1e-5, 1e-4, 3e-4)}
                        es = bis(lambda x: perron(base_vals(r, W, x, CT, Ex, sg), withP) < 1, -12, -1)
                        print(f"     [{pl}] Perron: " + "  ".join(f"eps={k:.0e}: {x:.4g}" for k, x in pr.items()) + f"  | eps* = {es if es is None else f'{es:.3g}'}")
                        rec[pl] = dict(perron=pr, eps_star=es)
                        if es is None:
                            M = Zmat(base_vals(r, W, 1e-12, CT, Ex, sg), withP)
                            print(f"        floor (eps->0) Perron = {max(abs(np.linalg.eigvals(M))):.4g}; M[g,e] (g<-P~) = {M[2,3]:.4g}, M[e,g] (E_x) = {M[3,2]:.4g}")
                            continue
                        for eps in sorted({min(es/2, 1e-4), es/2, 1e-7}, reverse=True):
                            if eps >= es: continue
                            v = base_vals(r, W, eps, CT, Ex, sg)
                            if not withP: v['cP'] = 0.0
                            b = best_target(v)
                            if b['F'] == 0:
                                print(f"        eps={eps:.3g}: grid Z0 min {b['Z0grid']:.3g} (theta grid too coarse vs Perron {perron(v, withP):.3g})"); continue
                            need = (1 - b['Z0grid'])**2/(2*b['An']*1e-12)
                            dom = max(b['lipS'], key=b['lipS'].get)
                            print(f"        eps={eps:.3g}: Perron {perron(v, withP):.3g}, grid Z0 {b['Z0grid']:.3g}, F* = {b['F']:.3g}  Z2={b['Z2']:.3g} ||A||={b['An']:.3g}"
                                  f" th(T,g,l,e)=({b['th'][0]:.3g},{b['th'][1]:.3g},{b['th'][2]:.3g},{b['th'][3]:.3g})"
                                  f"\n          windows theta_T [{b['thT'][0]:.3g},{b['thT'][1]:.3g}] theta_g [{b['thg'][0]:.3g},{b['thg'][1]:.3g}];  Z2 needed for F=1e-12: {need:.3g} (x{b['Z2']/need:.3g} over)"
                                  f"\n          z2 rows " + ", ".join(f"{k}={x:.3g}" for k, x in b['z2'].items()) + " | Lip " + ", ".join(f"{k}={x:.3g}" for k, x in b['lip'].items())
                                  + "\n          Lip_S terms " + ", ".join(f"{k}={x:.3g}" for k, x in b['lipS'].items()) + f"  (dominant: {dom})")
                            rec[pl]['eps=%g' % eps] = dict(F=b['F'], Z2=b['Z2'], An=b['An'], th=b['th'], thT=b['thT'], thg=b['thg'], need=need, dom=dom)
                    for eps in (1e-5, 1e-4):
                        st = single_thresholds(base_vals(r, W, eps, CT, Ex, sg), eps)
                        print(f"     single-constant thresholds (Perron<1, P~ in e) eps={eps:.0e}: " +
                              "; ".join(f"{k} {x0:.3g} < {('%.3g' % t) if t else 'none'} (x{f:.3g})" for k, (x0, t, f) in st.items()))
                        rec['thr_%g' % eps] = {k: dict(val=x0, thr=t, factor=f if math.isfinite(f) else None) for k, (x0, t, f) in st.items()}
                    res[K][tag] = rec
    part2(r, res)
    json.dump(res, open(os.path.join(HERE, 'r101_nk.json'), 'w'), indent=1, default=str)
    print("\nwrote r101_nk.json")
