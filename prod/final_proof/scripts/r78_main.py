#!/usr/bin/env python3
"""84 (r78) -- the CHOSEN exterior norm (extnorm_choice.json: SPLIT, s = alpha = 1) at K_E = 290 / 340: full entry list,
eps* (Z0 < 1 with the derived collars), best target, Z2 breakdown, theta windows, Z2 needed for F = 1e-12.  FLOAT, INDICATIVE.
Run: python3 scripts/r78_main.py > scripts/r78_main.log   (~2-4 min)
"""
import sys, os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import r78_param as R
import r78_nk as N
import r78_thresh as T

def best(vals):
    rr = T.ev(vals); z0 = rr['Z0']; ok = z0 < 1
    if not ok.any():
        i = np.unravel_index(np.argmin(z0), z0.shape); tg = None
    else:
        tg = np.where(ok, rr['tgt'], 0); i = np.unravel_index(np.argmax(tg), tg.shape)
    pick = lambda x: float(np.broadcast_to(x, z0.shape)[i])
    TE, TH, TG, TL = T.MESH
    out = dict(Z0=pick(z0), F=0.0 if tg is None else float(tg[i]), Z2=pick(rr['Z2']), An=pick(rr['An']),
               th=(float(TH[i]), float(TG[i]), float(TL[i]), float(TE[i])),
               rows={k: pick(v) for k, v in rr['rows'].items()}, z2={k: pick(v) for k, v in rr['z2'].items()},
               a={k: pick(v) for k, v in rr['a'].items()}, lip={k: pick(v) for k, v in rr['lip'].items()}, z2x={k: pick(v) for k, v in rr['z2x'].items()})
    if ok.any():
        out['thT'] = (float(TH[ok].min()), float(TH[ok].max())); out['thg'] = (float(TG[ok].min()), float(TG[ok].max()))
    return out

def lipS_terms(v, th):
    t, g, l, e = th
    return {'core (L0+L1/sb)*max(1,1/te^2)': max(1, 1/e**2)*(v['L0'] + v['L1']/100), 'S_Jt/tT': v['lip_S_Jt']/t, 'S_Om_t/tT': v['lip_S_Om_t']/t,
            'S_tt/tT^2': v['lip_S_tt']/t**2, 'S_gg/tg^2': v['lip_S_gg']/g**2, 'S_gc/tg': v['lip_S_gc']/g, 'S_gt/(tg tT)': v['lip_S_gt']/(g*t),
            'S_Om_g/tg': v['lip_S_Om_g']/g}

if __name__ == '__main__':
    print("84 r78_main.py -- chosen norm SP1 (split, s = 1), alpha = 1. FLOAT, INDICATIVE. P4 placeholders, L_lg = 0.01, c_P = 0 unless stated.")
    ch = json.load(open(os.path.join(HERE, 'extnorm_choice.json'))); print("extnorm_choice.json:", ch)
    res = {}
    for K in [int(x) for x in (sys.argv[1].split(',') if len(sys.argv) > 1 else ['290', '340'])]:
        r = R.run(1.0, K, 'SP1'); g, e, L = r['g'], r['e'], r['L']
        print(f"\n=== K_E = {K} ===")
        print(f" E-hat design: q={g['q']:.3f} lam={g['lam']:.3g} s0={g['s0']:.3g} s2={g['s2']:.3g} Gam_E={g['Gam']:.3g} a0={g['a0']:.3g} a1={g['a1']:.3g} a2={g['a2']:.4g} c_inf={g['cinf']:.3g}")
        print(" joint block: " + ", ".join(f"{k}={e[k]:.4g}" for k in ('rho', 'd', 'Gh', 'mh_gt', 'lY', 'ell_gcX', 'ell_cg', 'A_c', 'A_t', 'A_g') if k in e))
        print(f" collars: C_TA (e<-t) = {r['C_TA']:.4g};  E_x (e<-g) = {r['E_x']:.4g} (route (i) only {r['E_x_route_i']:.4g}; A0 extn_scan: {ch.get('constants', {}).get('E_x')})")
        print(f" lift: G_l = {r['G_l']:.4g} -> g<-l = {e['Gh']*e['d']*r['G_l']:.4g} th_g/th_l; loop condition L_lg < {1/(e['Gh']*e['d']*r['G_l']):.4g}")
        print(f" g<-P~ weight M_P = sup k^a/W = {r['MP'][0]:.4g}; g<-P~ = {e['Gh']*e['d']*r['MP'][0]:.4g} c_P th_g/th_e")
        print(" Lip rows: " + ", ".join(f"{k}={v:.4g}" for k, v in L.items() if k != 'M'))
        print(" weight factors: " + ", ".join(f"{k}={v:.4g}" for k, v in L['M'].items()))
        rec = dict(entries=dict(g={k: g[k] for k in ('q', 'lam', 'Gam', 'a0', 'a1', 'a2', 'cinf')}, e={k: e[k] for k in ('rho', 'd', 'Gh', 'mh_gt', 'lY', 'A_c', 'A_t', 'A_g')},
                   C_TA=r['C_TA'], E_x=r['E_x'], G_l=r['G_l'], M_P=r['MP'][0], lip={k: v for k, v in L.items() if k != 'M'}))
        for lab, Ex in (('derived E_x', r['E_x']), ('A0 E_x', ch['constants']['E_x']['K%d' % K])):
            def V(eps, f=1.0):
                v = N.vals_for(r, dict(N.P4, Ep_X=eps)); v['cP'] = 0.0; v['MPf'] = r['MP'][0]; v['E_x'] = Ex
                return T.scaled(v, f, f)
            es = T.bisect_log(lambda x: T.zmin(V(x))[0] < 1, -12, -3, n=14)
            print(f"\n [{lab} = {Ex:.4g}] eps*(Z0 < 1, derived collars) = {es}")
            rec[lab] = dict(eps_star=es, pts={})
            if es is None: continue
            # F-threshold: largest common collar factor f with best target >= 1e-12, per eps
            for eps in (1e-3, 3e-4, 1e-5, 1e-7):
                fF = T.bisect_log(lambda x: best(V(eps, x))['F'] >= 1e-12, -7, 0, n=10)
                fz = T.bisect_log(lambda x: T.zmin(V(eps, x))[0] < 1, -7, 0, n=10)
                print(f"   eps={eps:.0e}: Z0-threshold f={fz}  -> C_TA < {fz and fz*r['C_TA']}, E_x < {fz and fz*Ex};  F>=1e-12 threshold f={fF} -> C_TA < {fF and fF*r['C_TA']}, E_x < {fF and fF*Ex}", flush=True)
                rec[lab]['fthr_%g' % eps] = dict(fZ0=fz, fF=fF)
            for eps in sorted({es/2, 1e-12}):
                v = V(eps); b = best(v)
                need = (1 - b['Z0'])**2/(2*b['An']*1e-12) if b['Z0'] < 1 else None
                print(f"   eps={eps:.3g}: Z0={b['Z0']:.3g} rows=" + ", ".join(f"{k}:{x:.3g}" for k, x in b['rows'].items()) +
                      f"\n      F*={b['F']:.3g} Z2={b['Z2']:.3g} " + ", ".join(f"z2_{k}={x:.3g}" for k, x in b['z2'].items()) + f" ||A||={b['An']:.3g} th(T,g,l,e)={b['th']}"
                      f"\n      windows: theta_T {b.get('thT')}, theta_g {b.get('thg')};  Z2 needed for F = 1e-12: {need if need is None else f'{need:.3g}'}"
                      f"\n      a-blocks: " + ", ".join(f"{k}={x:.3g}" for k, x in b['a'].items()) + " | Lip S/T/E: " + ", ".join(f"{k}={x:.3g}" for k, x in b['lip'].items()) +
                      "\n      Lip_S terms: " + ", ".join(f"{k}={x:.3g}" for k, x in lipS_terms(v, b['th']).items()), flush=True)
                rec[lab]['pts'][eps] = dict(Z0=b['Z0'], F=b['F'], Z2=b['Z2'], An=b['An'], th=b['th'], need=need, thT=b.get('thT'), thg=b.get('thg'))
        res[K] = rec
    with open(os.path.join(HERE, 'r78_main_%s.json' % '_'.join(map(str, res))), 'w') as fh:
        json.dump(res, fh, indent=1, default=lambda x: None if (isinstance(x, float) and not math.isfinite(x)) else str(x))
    print("wrote r78_main.json")
