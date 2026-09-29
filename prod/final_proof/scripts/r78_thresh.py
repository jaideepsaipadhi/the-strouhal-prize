#!/usr/bin/env python3
"""84 (r78) -- thresholds for the PENDING edge constants, per (norm, alpha, K_E, eps).  FLOAT, INDICATIVE.
Replaces r78_diag.py (syntax error, never ran).  Uses r78_param (entries) + a4b_assemble.evaluate (78's exact 3x3 NK form),
with the Z0 list EXTENDED by the g<-P~ column (option (b) of REFEREE 78-79: trace constant c_P):
   g<-P~ = theta_g Gh d c_P M_P / theta_e,  t<-P~ = theta_T gT lY d c_P M_P / theta_e,
   c<-P~ = d (kappa_ct gT lY + kappa_QB ell_cg Gh) c_P M_P / theta_e,     M_P = sup_{k>=K} k^alpha / W_ext(k)  (84 §2).
Symbolic pending inputs (other agents): C_TA (collar e<-t), E_x (collar e<-g), L_lg (l<-g), c_P (g<-P~ trace).
Per cell:
  Z0*    min Z0 over the scalings with the derived C_TA, E_x (L_lg = 0.01, c_P = 0)
  f*     largest common factor on (C_TA, E_x) with min Z0 < 1  ->  thresholds C_TA < f* C_TA, E_x < f* E_x
  CT*, EX*  single-constant thresholds (other one at its derived value; None = impossible)
  at the working point f_w = min(1, f*/2):  L_lg*, c_P* (largest values keeping min Z0 < 1), theta_T / theta_g windows,
  F* = max (1 - Z0)^2/(2 Z2 ||A||)  (the ||F(xbar)||_Y needed; working value 1e-12).
Run: python3 scripts/r78_thresh.py SP1 > scripts/r78_thresh_SP1.log  (one norm per process; ~5-10 min each)
"""
import sys, os, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import r78_param as R
import r78_nk as N
import a4b_assemble as B

B.Z0 = B.Z0 + [
    ('g', 'P', 'g<-P~ trace (84 §2 option (b))', 'theta_g*Gh*d*cP*MPf/theta_e'),
    ('t', 'P', 't<-P~ via (A_D)_tg', 'theta_T*gT*lY*d*cP*MPf/theta_e'),
    ('c', 'P', 'c<-P~ via (A_D)_cg', 'd*(kappa_ct*gT*lY + kappa_QB*ell_cg*Gh)*cP*MPf/theta_e'),
]
GT = np.array([10**(x/4) for x in range(-4, 29)])
GG = np.array([10**(x/4) for x in range(-8, 25)])
GL = np.array([10**(x/2) for x in range(-4, 17, 2)])
GE = np.array([1.0, 0.1, 0.01, 0.001])
MESH = np.meshgrid(GE, GT, GG, GL, indexing='ij')
NORMS = ('SP1', 'SP0.75', 'S1', 'S0.75', 'L1')
ALPHAS = (0.75, 1.0, 1.5)

def ev(vals):
    TE, TH, TG, TL = MESH
    return B.evaluate(vals, TH, TG, TL, 100.0, TE)

def zmin(vals):
    r = ev(vals); z0 = r['Z0']; i = np.unravel_index(np.argmin(z0), z0.shape)
    rows = {k: float(np.broadcast_to(v, z0.shape)[i]) for k, v in r['rows'].items()}
    return float(z0[i]), max(rows, key=rows.get), r

def scaled(v0, fT=1.0, fX=1.0, **kw):
    v = dict(v0); v['C_TA'] = v0['C_TA']*fT; v['E_x'] = v0['E_x']*fX; v.update(kw); return v

def bisect_log(ok, lo, hi, n=9):
    """largest x in [10^lo, 10^hi] with ok(x) (assumes monotone decreasing ok); None if not ok(10^lo)."""
    if not ok(10**lo): return None
    if ok(10**hi): return 10**hi
    for _ in range(n):
        m = (lo + hi)/2
        if ok(10**m): lo = m
        else: hi = m
    return 10**lo

def cell(r, eps):
    v0 = N.vals_for(r, dict(N.P4, Ep_X=eps)); v0['cP'] = 0.0; v0['MPf'] = r['MP'][0] if math.isfinite(r['MP'][0]) else 1e30
    z, row, _ = zmin(v0)
    f = bisect_log(lambda x: zmin(scaled(v0, x, x))[0] < 1, -6, 0)
    CT = bisect_log(lambda x: zmin(scaled(v0, x, 1.0))[0] < 1, -6, 0)
    EX = bisect_log(lambda x: zmin(scaled(v0, 1.0, x))[0] < 1, -6, 0)
    out = dict(Z0=z, row=row, f=f, CT=None if CT is None else CT*v0['C_TA'], EX=None if EX is None else EX*v0['E_x'])
    if f is None: return out
    fw = min(1.0, f/2); vw = scaled(v0, fw, fw)
    out['fw'] = fw
    out['Llg'] = bisect_log(lambda x: zmin(dict(vw, L_lg=x))[0] < 1, -4, 3)
    out['cP'] = bisect_log(lambda x: zmin(dict(vw, cP=x))[0] < 1, -8, 3)
    zw, roww, rr = zmin(vw)
    z0 = rr['Z0']; ok = z0 < 1
    TE, TH, TG, TL = MESH
    out['thT'] = (float(TH[ok].min()), float(TH[ok].max())); out['thg'] = (float(TG[ok].min()), float(TG[ok].max()))
    tg = np.where(ok, rr['tgt'], 0); i = np.unravel_index(np.argmax(tg), tg.shape)
    z2 = {k: float(np.broadcast_to(x, z0.shape)[i]) for k, x in rr['z2'].items()}
    out.update(F=float(tg[i]), Z0w=float(z0[i]), Z2=float(np.broadcast_to(rr['Z2'], z0.shape)[i]), An=float(np.broadcast_to(rr['An'], z0.shape)[i]),
               th=(float(TH[i]), float(TG[i]), float(TL[i]), float(TE[i])), z2row=max(z2, key=z2.get))
    return out

def fmt(x, p='.3g'):
    return '-' if x is None else (f"{x:{p}}" if not isinstance(x, tuple) else '[' + ', '.join(f"{y:{p}}" for y in x) + ']')

if __name__ == '__main__':
    print("84 r78_thresh.py -- pending-constant thresholds (P4 placeholders, eps = Ep_X). FLOAT, INDICATIVE.")
    try: print("extnorm_choice.json:", json.load(open(os.path.join(HERE, 'extnorm_choice.json'))))
    except Exception as ex: print("extnorm_choice.json unreadable:", ex)
    out = {}
    sel = sys.argv[1].split(',') if len(sys.argv) > 1 else NORMS
    for norm in sel:
        for K in R.KES:
            for al in ALPHAS:
                tag = f"{norm} K={K} a={al}"
                r = R.run(al, K, norm)
                if r is None:
                    print(f"  {tag:22s}: NO E-hat FORM (q > 0.9)"); out[tag] = 'noform'; continue
                if not r['e']['rho'] < 1:
                    print(f"  {tag:22s}: JOINT BLOCK NOT INVERTIBLE rho^={r['e']['rho']:.3g}"); out[tag] = dict(rho=r['e']['rho']); continue
                bad = [k for k in ('E_x', 'C_TA') if not math.isfinite(r[k])] + [k for k, v in r['L'].items() if k != 'M' and not math.isfinite(v)]
                if bad:
                    print(f"  {tag:22s}: INFINITE {bad}"); out[tag] = dict(inf=bad); continue
                e = r['e']
                hdr = (f"  {tag:22s}: rho^={e['rho']:.3g} d={e['d']:.3g} A_c={e['A_c']:.4g} A_t={e['A_t']:.4g} A_g={e['A_g']:.4g} "
                       f"C_TA={r['C_TA']:.4g} E_x={r['E_x']:.4g} G_l={r['G_l']:.3g} M_P={r['MP'][0]:.3g} | loop Gh d G_l = {e['Gh']*e['d']*r['G_l']:.3g}")
                print(hdr, flush=True)
                rec = dict(rho=e['rho'], d=e['d'], A_c=e['A_c'], A_t=e['A_t'], A_g=e['A_g'], C_TA=r['C_TA'], E_x=r['E_x'], G_l=r['G_l'],
                           M_P=r['MP'][0], cells={})
                for eps in N.EPS:
                    c = cell(r, eps); rec['cells'][str(eps)] = c
                    s = f"      eps={eps:.0e}: Z0*={c['Z0']:.3g}({c['row']}) f*={fmt(c['f'])} CT*={fmt(c['CT'])} EX*={fmt(c['EX'])}"
                    if c['f'] is not None:
                        s += (f" | at f_w={c['fw']:.3g}: L_lg*={fmt(c['Llg'])} c_P*={fmt(c['cP'])} thT={fmt(c['thT'])} thg={fmt(c['thg'])} "
                              f"F*={c['F']:.3g} (Z0={c['Z0w']:.3g} Z2={c['Z2']:.3g}[{c['z2row']}] ||A||={c['An']:.3g} th={fmt(c['th'])})")
                    print(s, flush=True)
                out[tag] = rec
    with open(os.path.join(HERE, f"r78_thresh_{'_'.join(sel)}.json"), 'w') as fh:
        json.dump(out, fh, indent=1, default=lambda x: None if (isinstance(x, float) and not math.isfinite(x)) else (list(x) if isinstance(x, tuple) else str(x)))
    print(f"wrote r78_thresh_{'_'.join(sel)}.json")
