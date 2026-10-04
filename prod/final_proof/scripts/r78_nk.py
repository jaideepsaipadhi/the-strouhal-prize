#!/usr/bin/env python3
"""84 (r78) -- NK verdicts over (alpha, exterior norm) x K_E x eps, with 78's exact 3x3 assembly (a4b_assemble.evaluate,
unmodified) fed with the PARAMETRIC entries of r78_param.py.  FLOAT, INDICATIVE.
g<-P~ : option (a) (Q_DD, Dirichlet at 98 and 99) -> all P~ columns 0 in Z0, P-row entries scale with theta_P -> 0 (84 §2).
Placeholders: 78's P4 set (kappa_QB = 4, eps_l = 0, L_lg = 0.01, rest plug-ins) with z_ce, c_GammaXi x reverse-edge factors
(referee 79 (a)) and (L0 + L1/sigma_b) x C_s (conservative; 79 rows 7/T1).  eps := Ep_X (eps_round = 0).
Scalings scanned: theta_T, theta_g, theta_l, theta_e (theta_e in [1e-3, 1] with 78's 1/theta_e^2 guard on L_S).
Run: python3 scripts/r78_nk.py > scripts/r78_nk.log     (~3-6 min; needs r78_param's cache -> recomputes entries)
"""
import sys, os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import r78_param as R
import a4b_assemble as B

EPS = (1e-3, 3e-4, 1e-5)
GT = np.array([10**(x/4) for x in range(-4, 17)])
GG = np.array([10**(x/4) for x in range(-4, 21)])
GL = np.array([10**(x/4) for x in range(-4, 33, 2)])
GE = np.array([1.0, 0.3, 0.1, 0.03, 0.01, 0.001])
P4 = dict(Ep_X=0.0, eps_round=0.0, kappa_QB=4.0, eps_l=0.0, L_lg=0.01)
P5 = dict(P4, kappa_ct=0.3, beta=0.3, lam_tc=0.3, lam_gc=0.3)

def vals_for(r, ph_over, P=R.P_MAIN):
    ph = {k: v[0] for k, v in B.PH.items()}; ph.update(ph_over)
    g, e, L = r['g'], r['e'], r['L']; M = L['M']
    K = r['K']; al = r['alpha']
    vals = dict(B.EXACT); vals.update(ph)
    vals['K_T'] = float(K)
    vals['z_ce'] = ph['z_ce']*M['rev_c']   # reverse edge exterior -> core (referee 79 (a)); c_GammaXi is core -> exterior (forward; no loss for s <= 1)
    vals['L0'] = B.EXACT['L0']*M['Cs']; vals['L1'] = B.EXACT['L1']*M['Cs']
    D = dict(gT=73.1/(1 - ph['loss_b']), Gh=e['Gh'], d=e['d'], mh_gt=e['mh_gt'], lY=e['lY'], ell_gcX=e['ell_gcX'], ell_cg=e['ell_cg'],
             E_x=r['E_x'], C_TA=r['C_TA'], G_l=r['G_l'], Xi_Om=L['Xi_Om'], lam_tcB_=ph['lam_tcB'], z2x_g=L['z2x_g'],
             lt_g=(P[3]/2*g['a1'] + P[4]/2*g['a0'])/K**al)
    for k, v in L.items():
        if k[:2] in ('T_', 'E_', 'S_'): D['lip_' + k] = v
    vals.update(D)
    return vals

def best(vals):
    TE, TH, TG, TL = np.meshgrid(GE, GT, GG, GL, indexing='ij')
    r = B.evaluate(vals, TH, TG, TL, 100.0, TE)
    z0 = r['Z0']; tgt = r['tgt']; marg = r['marg']
    ok = (z0 < 1)
    if not ok.any():
        i = np.unravel_index(np.argmin(z0), z0.shape)
        rows = {k: float(np.broadcast_to(v, z0.shape)[i]) for k, v in r['rows'].items()}
        return dict(Z0=float(z0[i]), tgt=0.0, marg=0.0, Z2=float(np.broadcast_to(r['Z2'], z0.shape)[i]), An=float(np.broadcast_to(r['An'], z0.shape)[i]),
                    th=(TH[i], TG[i], TL[i], TE[i]), bind=max(rows, key=rows.get), rows=rows)
    key = np.where(ok, marg, -1.0)
    i = np.unravel_index(np.argmax(key), key.shape)
    rows = {k: float(np.broadcast_to(v, z0.shape)[i]) for k, v in r['rows'].items()}
    zmin = float(z0.min())
    return dict(Z0=float(z0[i]), Z0min=zmin, tgt=float(tgt[i]), marg=float(marg[i]), Z2=float(np.broadcast_to(r['Z2'], z0.shape)[i]),
                An=float(np.broadcast_to(r['An'], z0.shape)[i]), th=(float(TH[i]), float(TG[i]), float(TL[i]), float(TE[i])),
                bind=max(rows, key=rows.get), rows=rows)

def verdict(b):
    return 'PASS' if (b['Z0'] < 1 and b['marg'] > 1) else ('Z0' if b['Z0'] >= 1 else 'Z2')

def collar_factor(vals0):
    """largest f in [1e-4, 1] such that C_TA, E_x -> f C_TA, f E_x gives PASS (None if not even at 1e-4)."""
    def ok(f):
        v = dict(vals0); v['C_TA'] = vals0['C_TA']*f; v['E_x'] = vals0['E_x']*f
        return verdict(best(v)) == 'PASS'
    if ok(1.0): return 1.0
    if not ok(1e-4): return None
    lo, hi = -4.0, 0.0
    for _ in range(10):
        m = (lo + hi)/2
        if ok(10**m): lo = m
        else: hi = m
    return 10**lo

def eps_max(r, ph):
    """largest eps (log bisection in [1e-9, 1e-1]) with a PASS; None if none."""
    def ok(eps):
        v = vals_for(r, dict(ph, Ep_X=eps)); return verdict(best(v)) == 'PASS'
    if not ok(1e-9): return None
    lo, hi = -9.0, -1.0
    for _ in range(10):
        m = (lo + hi)/2
        if ok(10**m): lo = m
        else: hi = m
    return 10**lo

if __name__ == '__main__':
    print("84 r78_nk.py -- NK verdicts, parametric (alpha, norm, K_E, eps). FLOAT, INDICATIVE. Placeholders P4 (78) unless noted.")
    table = {}
    for K in R.KES:
        for alpha in R.ALPHAS:
            for norm in R.NORMS:
                tag = f"a={alpha} K={K} {norm}"
                r = R.run(alpha, K, norm)
                if r is None:
                    print(f"  {tag:22s}: NO E-hat FORM (q > 0.9)"); table[tag] = dict(status='noform'); continue
                if not (r['e']['rho'] < 1):
                    print(f"  {tag:22s}: JOINT BLOCK NOT INVERTIBLE (rho^ = {r['e']['rho']:.3g})"); table[tag] = dict(status='rho', rho=r['e']['rho']); continue
                fin = all(math.isfinite(x) for x in (r['E_x'], r['C_TA'], *[v for k, v in r['L'].items() if k != 'M']))
                if not fin:
                    bad = [k for k in ('E_x',) if not math.isfinite(r[k])] + [k for k, v in r['L'].items() if k != 'M' and not math.isfinite(v)]
                    print(f"  {tag:22s}: INFINITE entries {bad}"); table[tag] = dict(status='inf', bad=bad); continue
                row = dict(status='ok', rho=r['e']['rho'], C_TA=r['C_TA'], E_x=r['E_x'], A_g=r['e']['A_g'], A_t=r['e']['A_t'], A_c=r['e']['A_c'], G_l=r['G_l'], cells={})
                for eps in EPS:
                    v = vals_for(r, dict(P4, Ep_X=eps)); b = best(v)
                    f = collar_factor(v) if verdict(b) != 'PASS' else 1.0
                    row['cells'][eps] = dict(v=verdict(b), Z0=b['Z0'], tgt=b['tgt'], marg=b['marg'], Z2=b['Z2'], An=b['An'], th=b['th'], bind=b['bind'], f=f)
                    print(f"  {tag:22s} eps={eps:.0e}: {verdict(b):4s} Z0={b['Z0']:.3g} (bind {b['bind']}) Z2={b['Z2']:.3g} ||A||={b['An']:.3g} target={b['tgt']:.3g} "
                          f"marg={b['marg']:.3g} th(T,g,l,e)=({b['th'][0]:.3g},{b['th'][1]:.3g},{b['th'][2]:.3g},{b['th'][3]:.3g}) | collar factor for PASS: {f if f is None else f'{f:.3g}'}", flush=True)
                row['eps_max_P4'] = eps_max(r, P4)
                row['eps_max_P5'] = eps_max(r, P5)
                v5 = vals_for(r, dict(P5, Ep_X=1e-5)); row['f_P5_1e-5'] = collar_factor(v5)
                print(f"  {tag:22s} eps_max (derived collars): P4 {row['eps_max_P4']}, P5 {row['eps_max_P5']}; P5 eps=1e-5 collar factor {row['f_P5_1e-5']}", flush=True)
                table[tag] = row
    with open(os.path.join(HERE, 'r78_nk.json'), 'w') as f:
        json.dump(table, f, indent=1, default=lambda x: None if (isinstance(x, float) and not math.isfinite(x)) else float(x))
    print("wrote r78_nk.json")
