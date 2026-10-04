#!/usr/bin/env python3
"""78 (A4b) -- NK assembly with the unified time-tail entries (A-pairing, Schur on T(+)E-hat, Lambda_P = 6.025).
FLOAT, INDICATIVE.  Run: python3 scripts/a4b_assemble.py > scripts/a4b_assemble.log   (~3-6 min)

1. Recomputes the DERIVED per-unit values (a4b_ttail functions; main row G = 12, K_E = 290) for each placeholder case.
2. Writes scripts/z0z2_inputs_a4b.json (copy of 64's z0z2_inputs.json format; every param tagged kind = DERIVED or PLACEHOLDER;
   extra keys A_blocks3 / lip_rows3 / z2_extra carry the exact 3x3 block form that the stock 64 assembler cannot express).
3. Evaluates Z0 (block row sums), Z2 = max_i sum_j a_ij Lip_j + non-product Omega x E terms, Y0, target, over a
   (theta_T, theta_g, theta_l, sigma_b) grid; also runs the stock z0z2_assemble.py on the JSON (folded 2x2 form).
Components: X = max(||x_S||, theta_T ||u||_T, theta_g ||v||_g, theta_l ||l||, theta_e ||x_e||), Y = Y_S + Y_T + Y_E (theta_Y = 1).
"""
import sys, os, json, math, copy, itertools, io, contextlib
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import a4b_ttail as A
import z0z2_assemble as Z

nu, Om = 2/65, 0.42
K = 290
P_MAIN = (12.0, 12.0, 1.75, 0.25, 2.0)

PH = dict(   # PLACEHOLDERS (OPEN/ASSUMED): value, status, source
    Ep_X=(0.1, 'OPEN', '64/48 core defect ||R|| = ||I - C L_cc||_X (LSQ proxy); 75 needs <~3e-3'),
    eps_round=(1e-6, 'OPEN', '38/74 certinv a-posteriori'),
    kappa_QB=(1000.0, 'OPEN', '69 ||C||_{band L2 -> X_S} (64 kappa_Q plug-in); certinv band composite'),
    kappa_ct=(2.0, 'OPEN', '75 ||C L_ct||_{T -> X_S}'),
    beta=(1.0, 'OPEN', '75 ||L_tc||_{X_S -> Y_T} (75 R3: could be >> 1)'),
    lam_tc=(1.0, 'OPEN', '75 ||L_tc C||_{Y_S -> Y_T}'),
    lam_gc=(1.0, 'OPEN', '78 ||w L_gc C||_{Y_S -> Y_E} (band composite; plug = lam_tc)'),
    kappa_PB=(0.1, 'OPEN', '78 ||P_top L_tc C L_ct||_{T -> Y_T} (top-band Schur correction; certinv)'),
    c_nn=(1.0, 'ASSUMED', '69/78 band core response kQ1 = c_nn/sqrt(nu k Om), kQ0 = c_nn/(k Om)'),
    lam_tcB=(0.5, 'OPEN', '78 ||L_tc C||_{band L2 -> Y_T} (= 69 kappa_tcQ)'),
    loss_b=(0.15, 'INDICATIVE', '62 (b)-form loss: g_T = ||T||/(1 - loss)'),
    L_lg=(0.1, 'OPEN', '78 lift rows <- E-hat (kappa^{3/2} trace of Lemma-3prime image; 66 §4.4(ii))'),
    eps_l=(0.1, 'OPEN', '66 §4.3 lift-defect entry'),
    C_hmK=(45.0, 'INDICATIVE', '66 §4.3 Dirichlet-lift inverse, k = 100 column (flat model)'),
    z_ce=(0.05, 'OPEN', '64 exterior -> core rows'),
    z_ec=(0.05, 'OPEN', '64 core -> exterior rows'),
    cGXi=(0.04, 'OPEN', '19 §2 collar commutator c_Gamma*Xi (|k| < K_E)'),
    eps_ext=(0.0, 'OPEN', 'exterior group-A inverse defect'),
    A_core=(3000.0, 'OPEN', '64 ||A_dagger|| column sweep'),
    A_ext=(3880.0, 'INDICATIVE', '63 exterior block'),
    C_grad=(10.0, 'ASSUMED', '47 C_nabla'),
    F_S=(1e-12, 'OPEN', '||F(xbar)||_{Y_S} working target'),
    F_T=(1e-12, 'OPEN', '||P_T F(xbar)||_{Y_T}'),
    r_cap=(0.03, 'INDICATIVE', '10 §B.3'),
)
EXACT = dict(nu=nu, Omega=Om, L0=299.67, L1=286.96, I_W=1.584, c_E=1.0, kappa_R=142.48, Lam_P=6.025, K_T=float(K), F_E=0.0)

def derived(ph, P=P_MAIN, cache={}):
    """DERIVED per-unit values at the given placeholders (design re-optimised)."""
    key = (P, tuple(sorted((k, v) for k, v in ph.items() if k in ('kappa_QB', 'kappa_ct', 'beta', 'lam_tc', 'lam_gc',
                                                                       'kappa_PB', 'c_nn', 'lam_tcB', 'loss_b'))))
    if key in cache: return cache[key]
    cDA = A.cDelta('DA'); sD = A.sigma_eff(P[0], P[2], 'DA')
    I = dict(A.BASE)
    for k in ('kappa_QB', 'kappa_ct', 'beta', 'lam_tc', 'lam_gc', 'kappa_PB', 'c_nn', 'lam_tcB'):
        I[k] = ph[k]
    I['gT'] = 73.1/(1 - ph['loss_b'])
    LRK = A.LamR_screened(K)
    LRkk = max(A.LamR_screened(k)*k for k in range(0, K+1, 5))
    I['LamR_K'] = LRK; I['LamR_kmax'] = LRkk
    if ('resp', P) not in cache: cache[('resp', P)] = A.E_resp(K, P, sD, cDA)
    resp = cache[('resp', P)]
    LamS = A.LamS_est(K)[0]
    g, e = A.design(K, P, I, sD, cDA, resp, LRK, LamS)
    L = A.lip_rows(K, g, P, I, e)
    Ex = A.Ex_row(K, g, P, 0.5, cDA, LRK, LamS)[0]
    if ('lift',) not in cache: cache[('lift',)] = A.lift_consts(0.018, [0, 1, 2, 5] + [int(x) for x in np.logspace(1, 5, 41)])
    Gl = A.G_ell(K, 0.018, P, 0.5, cache[('lift',)])[0]
    C_TA = max(A.LamR_screened(k)*(k*Om/6.025**2 + 1/6.025 + nu + 2*0.25/6.025 + 0.15/6.025**2) for k in range(0, K+1, 5))
    lt_g = (P[3]/2*g['a1'] + P[4]/2*g['a0'])/K**0.5
    D = dict(gT=I['gT'], Gh=e['Gh'], d=e['d'], mh_gt=e['mh_gt'], lY=e['lY'], rho_hat=e['rho'], ell_gcX=e['ell_gcX'],
             ell_cg=e['ell_cg'], Gam_E=g['Gam'], c_inf=g['cinf'], a1=g['a1'], a2=g['a2'], q_E=g['q'], lam_E=g['lam'],
             E_x=Ex, C_TA=C_TA, G_l=Gl, Xi_Om=L['Xi_Om'], lt_g=lt_g, lam_tcB_=ph['lam_tcB'])
    for k, v in L.items():
        if k[:2] in ('T_', 'E_', 'S_'): D['lip_' + k] = v
    D['z2x_g'] = L['z2x_g']
    cache[key] = D
    return D

# ------------------------------------------------------------------ expressions (shared by the JSON and the evaluator)
Z0 = [  # (row, col, name, expr)
    ('c', 'c', 'D-block core defect x Schur amplification (78 §4.3)',
     '(Ep_X + eps_round)*(1 + d*(kappa_ct*gT*beta + kappa_ct*gT*lY*ell_gcX + kappa_QB*ell_cg*Gh*mh_gt*beta + kappa_QB*ell_cg*Gh*ell_gcX))'),
    ('c', 't', 'c<-t (exact Schur: 0)', '0'), ('c', 'g', 'c<-g (exact Schur: 0)', '0'),
    ('c', 'e', 'c<-e_ext (64 z_ce)', 'z_ce/theta_e'),
    ('c', 'l', 'c<-l (lift via (A_D)_cg L_gl; 78 §5)', 'd*(kappa_ct*gT*lY + kappa_QB*ell_cg*Gh)*G_l/theta_l'),
    ('t', 'c', 't<-c = theta_T eps d g_T (beta + lY ell_gcX) (78 §4.3)', 'theta_T*(Ep_X + eps_round)*d*gT*(beta + lY*ell_gcX)'),
    ('t', 't', 't<-t (exact Schur: 0)', '0'), ('t', 'g', 't<-g (exact Schur: 0)', '0'),
    ('t', 'l', 't<-l (78 §5)', 'theta_T*gT*lY*d*G_l/theta_l'),
    ('g', 'c', 'g<-c = theta_g eps d Gam^_E (m^_gt beta + ell_gcX) (78 §4.3)', 'theta_g*(Ep_X + eps_round)*d*Gh*(mh_gt*beta + ell_gcX)'),
    ('g', 't', 'g<-t (exact Schur: 0)', '0'), ('g', 'g', 'g<-g (exact Schur: 0)', '0'),
    ('g', 'e', 'g<-e_ext and g<-P~ (PROVED 0; 78 §5.1)', '0'),
    ('g', 'l', 'g<-l lift -> E-hat rows (78 §5.2)', 'theta_g*Gh*d*G_l/theta_l'),
    ('e', 'c', 'e<-c (64: c_Gamma Xi + z_ec)', 'theta_e*(cGXi + z_ec)'),
    ('e', 't', 'e<-t = C_TA^R (66 Lemma 3prime, Lambda = 6.025, screened)', 'theta_e*C_TA/theta_T'),
    ('e', 'g', 'e<-g = E_x (Lemma 3prime for E-hat; 78 §6)', 'theta_e*E_x/theta_g'),
    ('e', 'e', 'exterior defect', 'eps_ext'),
    ('l', 'g', 'l<-g (lift rows <- E-hat)', 'theta_l*L_lg/theta_g'),
    ('l', 'l', 'lift defect (66)', 'eps_l'),
]
A3 = {  # exact 3x3 blocks (X-row, Y-col); S row carries core, exterior and lift X-rows
    'SS': 'max(A_core, theta_e*A_ext, theta_l*C_hmK) + d*(kappa_ct*gT*lam_tc + kappa_ct*gT*lY*lam_gc + kappa_QB*ell_cg*Gh*mh_gt*lam_tc + kappa_QB*ell_cg*Gh*lam_gc)',
    'ST': 'd*(kappa_ct*gT + kappa_QB*ell_cg*Gh*mh_gt)',
    'SE': 'd*(kappa_ct*gT*lY + kappa_QB*ell_cg*Gh)',
    'TS': 'theta_T*d*gT*(lam_tc + lY*lam_gc)', 'TT': 'theta_T*gT*d', 'TE': 'theta_T*gT*lY*d',
    'GS': 'theta_g*d*Gh*(mh_gt*lam_tc + lam_gc)', 'GT': 'theta_g*Gh*mh_gt*d', 'GE': 'theta_g*Gh*d',
}
LIP3 = {
    'S': 'max(1, 1/theta_e**2)*(L0 + L1/sigma_b) + lip_S_Jt/theta_T + lip_S_Om_t/theta_T + lip_S_tt/theta_T**2 + lip_S_gg/theta_g**2 + lip_S_gc/theta_g + lip_S_gt/(theta_g*theta_T) + lip_S_Om_g/theta_g',
    'T': '2*I_W*C_grad + 2*(1/Lam_P + C_grad/Lam_P**2)/sqrt(2)/theta_T + 2*sqrt(2*K_T)*0.5642*c_E/(Lam_P**2*theta_T**2) + lip_T_Om_t/theta_T + lip_T_gg/theta_g**2 + lip_T_gc/theta_g + lip_T_gt/(theta_g*theta_T)',
    'E': 'lip_E_cc + lip_E_gc/theta_g + lip_E_gg/theta_g**2 + lip_E_gt/(theta_g*theta_T) + lip_E_tt/theta_T**2 + lip_E_ct/theta_T',
}
Z2X = {'S': '2*(kappa_ct*gT*(1 + lam_tcB_)*lt_g + kappa_QB*ell_cg)*Xi_Om/Omega/theta_g',
       'T': '2*gT*(1 + lam_tcB_)*lt_g*Xi_Om/Omega*theta_T/theta_g', 'G': 'z2x_g'}

import functools
_CC = {}
def _mx(*a):
    return functools.reduce(np.maximum, a)
def ev(expr, ns):
    c = _CC.get(expr)
    if c is None: c = _CC[expr] = compile(expr, '<78>', 'eval')
    return eval(c, {"__builtins__": {}, 'sqrt': np.sqrt, 'max': _mx, 'min': np.minimum}, ns)

def evaluate(vals, th, tg, tl, sb, te=1.0):
    """vectorised over broadcastable arrays th, tg, tl, sb, te."""
    ns = dict(vals, theta_T=th, theta_g=tg, theta_l=tl, sigma_b=sb, theta_e=te)
    rows = {}
    for r, c, n, x in Z0:
        rows[r] = rows.get(r, 0.0) + ev(x, ns)
    Z0v = _mx(*rows.values())
    a = {k: ev(x, ns) + 0*th*tg*tl*sb*te for k, x in A3.items()}
    lip = {k: ev(x, ns) for k, x in LIP3.items()}
    z2x = {k: ev(x, ns) for k, x in Z2X.items()}
    z2 = {i: a[i+'S']*lip['S'] + a[i+'T']*lip['T'] + a[i+'E']*lip['E'] + z2x[i] for i in 'STG'}
    Z2v = _mx(*z2.values())
    Y0 = _mx(*[a[i+'S']*vals['F_S'] + a[i+'T']*vals['F_T'] + a[i+'E']*vals['F_E'] for i in 'STG'])
    An = _mx(*a.values())
    ok = Z0v < 1
    tgt = np.where(ok, (1 - Z0v)**2/(2*Z2v*An), 0.0)
    marg = np.where(ok, (1 - Z0v)**2/(2*Z2v*Y0), 0.0)
    return dict(Z0=Z0v, rows=rows, a=a, lip=lip, z2=z2, z2x=z2x, Z2=Z2v, Y0=Y0, An=An, tgt=tgt, marg=marg)

GRID_T = np.array([10**(x/8) for x in range(-8, 25)])
GRID_G = np.array([10**(x/8) for x in range(-8, 33)])
GRID_L = np.array([10**(x/8) for x in range(-8, 41)])
GRID_SB = np.array([10**(x/8) for x in range(-8, 17, 2)])

def _pick(r, idx):
    out = {}
    for k, v in r.items():
        if isinstance(v, dict): out[k] = {kk: float(np.broadcast_to(vv, r['Z0'].shape)[idx]) for kk, vv in v.items()}
        else: out[k] = float(np.broadcast_to(v, r['Z0'].shape)[idx])
    return out

def scan(vals, te_free=False):
    tes = np.array([10**(x/4) for x in range(-12, 1)]) if te_free else np.array([1.0])
    TE, TH, TG, TL = np.meshgrid(tes, GRID_T, GRID_G, GRID_L, indexing='ij')
    r = evaluate(vals, TH, TG, TL, 1.39, TE)
    key = np.where(r['tgt'] > 0, np.log(np.maximum(r['tgt'], 1e-300)), -1e3 - r['Z0'])
    idx = np.unravel_index(np.argmax(key), key.shape)
    th = (float(TH[idx]), float(TG[idx]), float(TL[idx]), float(TE[idx]))
    best = _pick(r, idx); best['sb'] = 1.39
    for sb in GRID_SB:
        r2 = _pick(evaluate(vals, np.array(th[0]), np.array(th[1]), np.array(th[2]), np.array(sb), np.array(th[3])), ())
        if (r2['tgt'], -r2['Z0']) > (best['tgt'], -best['Z0']): best = r2; best['sb'] = float(sb)
    return th, best

def show(label, vals, th, r):
    t, g_, l_, e_ = th
    rows = ", ".join(f"{k}={v:.3g}" for k, v in r['rows'].items())
    z2 = ", ".join(f"{k}={v:.3g}" for k, v in r['z2'].items())
    verdict = 'PASS' if (r['Z0'] < 1 and r['marg'] > 1) else 'FAIL'
    print(f"  {label}\n     theta_T*={t:.3g} theta_g*={g_:.3g} theta_l*={l_:.3g} theta_e={e_:.3g} sigma_b={r['sb']:.3g} | Z0={r['Z0']:.3g} [{rows}]")
    print(f"     Z2={r['Z2']:.3g} [{z2}] (Omega x E extras: " + ", ".join(f"{k}={v:.3g}" for k, v in r['z2x'].items()) + ")")
    print(f"     ||A||={r['An']:.3g}  Y0={r['Y0']:.3g}  target (1-Z0)^2/(2 Z2 ||A||) = {r['tgt']:.3g}  margin (1-Z0)^2/(2 Z2 Y0) = {r['marg']:.3g}  -> {verdict}", flush=True)

def make_vals(ph_over=None, P=P_MAIN):
    ph = {k: v[0] for k, v in PH.items()}
    if ph_over: ph.update(ph_over)
    D = derived(ph, P)
    vals = dict(EXACT); vals.update(ph); vals.update(D)
    return vals, D

def write_json(vals, D):
    base = json.load(open(os.path.join(HERE, 'z0z2_inputs.json')))
    params = {}
    for k, v in EXACT.items():
        params[k] = dict(value=v, ind=None, status='PROVED' if k not in ('I_W', 'Lam_P', 'K_T') else 'INDICATIVE',
                         kind='DERIVED', source='exact / 47 / 61 P4 (Lam_P = 6.025, M = 603) / 78 (F_E = 0: xbar has 25 harmonics)')
    for k, (v, st, src) in PH.items():
        params[k] = dict(value=None, ind=v, status=st, kind='PLACEHOLDER', source=src)
    for k, v in D.items():
        params[k] = dict(value=None, ind=v, status='INDICATIVE', kind='DERIVED',
                         source='78 a4b_ttail.py (formula PROVED unless noted in 78 §0; float at G=12, K_E=290; depends on placeholders kappa_PB, c_nn, lam_tcB, loss_b)')
    for k in ('theta_g', 'theta_l', 'theta_e'):
        params[k] = dict(value=None, ind=1.0, status='INDICATIVE', kind='SCALING', source='78: scanned by a4b_assemble.py (the stock assembler scans theta_T, sigma_b only)')
    cfg = dict(meta="78_TTAIL_UNIFIED A4b copy of 64's inputs: unified conventions (A-pairing 72, Schur on T(+)E-hat 62/75, Lam_P = 6.025). "
                    "kind = DERIVED | PLACEHOLDER | SCALING. The stock 2x2 keys (z0_entries, A_blocks, lip_rows) are a CONSERVATIVE fold "
                    "(Y_T (+) Y_E summed, X-rows t,g maxed); A_blocks3 / lip_rows3 / z2_extra are exact and are evaluated by a4b_assemble.py.",
               params=params,
               z0_entries=[dict(row=r, col=c, name=n, expr=x, source='78') for r, c, n, x in Z0],
               lip_rows=[dict(yrow='S', name='Y_S (core, Lemma-3prime T-row rows)', expr=LIP3['S'], source='78 §7'),
                         dict(yrow='T', name='Y_T + Y_E (folded)', expr='(' + LIP3['T'] + ') + (' + LIP3['E'] + ')', source='78 §7'),
                         dict(yrow='T', name='Omega x E non-product terms (folded, max of rows t, g; conservative)',
                              expr='max(' + Z2X['T'] + ', ' + Z2X['G'] + ')/max(theta_T*gT*d, theta_T*gT*lY*d, theta_g*Gh*mh_gt*d, theta_g*Gh*d)', source='78 §7.3'),
                         dict(yrow='S', name='Omega x E non-product term, row S', expr='(' + Z2X['S'] + ')/(' + A3['SS'] + ')', source='78 §7.3')],
               A_blocks=dict(SS=A3['SS'], ST=f"max({A3['ST']}, {A3['SE']})", TS=f"max({A3['TS']}, {A3['GS']})",
                             TT=f"max({A3['TT']}, {A3['TE']}, {A3['GT']}, {A3['GE']})"),
               A_blocks3=A3, lip_rows3=LIP3, z2_extra=Z2X, Y0_direct=False,
               scan=dict(theta_T=[float(x) for x in GRID_T], sigma_b=[float(x) for x in GRID_SB]))
    with open(os.path.join(HERE, 'z0z2_inputs_a4b.json'), 'w') as f:
        json.dump(cfg, f, indent=1)

CASES = [
    ("P0 plug-ins (eps = 0.1, kQB = 1e3, kct = 2, beta = 1)", {}),
    ("P1 eps = 1e-3", dict(Ep_X=1e-3)),
    ("P2 eps = 1e-6 (57 exact coupled core, eps_round only)", dict(Ep_X=0.0)),
    ("P3 = P2 + kQB = 4", dict(Ep_X=0.0, kappa_QB=4.0)),
    ("P4 = P3 + lift exact (eps_l = 0, L_lg = 0.01)", dict(Ep_X=0.0, kappa_QB=4.0, eps_l=0.0, L_lg=0.01)),
    ("P5 = P4 + kct = 0.3, beta = 0.3, lam_tc = lam_gc = 0.3", dict(Ep_X=0.0, kappa_QB=4.0, eps_l=0.0, L_lg=0.01, kappa_ct=0.3, beta=0.3, lam_tc=0.3, lam_gc=0.3)),
    ("P6 = P4 with kappa_PB = 1 (Schur band correction large)", dict(Ep_X=0.0, kappa_QB=4.0, eps_l=0.0, L_lg=0.01, kappa_PB=1.0)),
    ("P7 = P4 with c_nn = 3", dict(Ep_X=0.0, kappa_QB=4.0, eps_l=0.0, L_lg=0.01, c_nn=3.0)),
]

if __name__ == '__main__':
    print("78 a4b_assemble.py -- unified NK assembly (FLOAT, INDICATIVE); main row G = 12, K_E = 290")
    vals, D = make_vals()
    write_json(vals, D)
    print("\n[0] DERIVED values at the plug-in placeholders (written to z0z2_inputs_a4b.json):")
    print("   " + ", ".join(f"{k}={v:.4g}" for k, v in D.items()))
    print("\n[1] stock 64 assembler on z0z2_inputs_a4b.json --indicative (folded 2x2 form; theta_g = theta_l = theta_e = 1 fixed):")
    buf = io.StringIO()
    with contextlib.redirect_stdout(buf):
        sys.argv = ['z0z2_assemble.py', os.path.join(HERE, 'z0z2_inputs_a4b.json'), '--indicative']
        try: Z.main()
        except SystemExit: pass
    lines = buf.getvalue().splitlines()
    for ln in lines:
        if ln.startswith(('theta_T*', 'Z0 =', 'Z2 =', 'Y0 =', 'VERDICT', 'residual', '   row sums')):
            print("   " + ln)
    print("\n[2] exact 3x3 assembly, scan theta_T, theta_g, theta_l (theta_e = 1: exterior not rescaled)")
    res = {}
    for label, over in CASES:
        vals, D = make_vals(over)
        th, r = scan(vals)
        res[label] = (th, r, D)
        print(f"   [rho^ = {D['rho_hat']:.3g}, d = {D['d']:.3g}]")
        show(label, vals, th, r)
    print("\n[3] eps threshold (P4 placeholders otherwise): largest eps with Z0 < 1, and with target >= 1e-12")
    for eps in (1e-2, 3e-3, 1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 1e-6):
        vals, D = make_vals(dict(Ep_X=eps, kappa_QB=4.0, eps_l=0.0, L_lg=0.01))
        th, r = scan(vals)
        print(f"   eps={eps:.0e}: Z0={r['Z0']:.3g} (binding row {max(r['rows'], key=r['rows'].get)}), Z2={r['Z2']:.3g}, target={r['tgt']:.3g}, theta=({th[0]:.3g},{th[1]:.3g},{th[2]:.3g})")
    print("\n[4] OPTIMISTIC variant: theta_e scanned in [1e-3, 1] (exterior Lip scaled as 1/theta_e^2 in Lip_S -- 66 R6 conservative guard)")
    for label, over in (CASES[3], CASES[4], CASES[5]):
        vals, D = make_vals(over)
        th, r = scan(vals, te_free=True)
        show(label + " [theta_e free]", vals, th, r)
    print("\n[5] pessimistic sups (G = 12, C_U = 2.1, C_osc = 0.5, G_osc = 6) at P4 placeholders")
    vals, D = make_vals(dict(Ep_X=0.0, kappa_QB=4.0, eps_l=0.0, L_lg=0.01), P=(12.0, 12.0, 2.1, 0.5, 6.0))
    print(f"   rho^ = {D['rho_hat']:.3g} (joint T(+)E-hat Schur {'invertible' if D['rho_hat'] < 1 else 'NOT certified'})")
    if D['rho_hat'] < 1:
        th, r = scan(vals); show("pessimistic", vals, th, r)
    print("\n[6] what-if on the collar constants (DERIVED values overridden; theta_e = 1), P5 placeholders, eps = 1e-6")
    base_over = dict(Ep_X=0.0, kappa_QB=4.0, eps_l=0.0, L_lg=0.01, kappa_ct=0.3, beta=0.3, lam_tc=0.3, lam_gc=0.3)
    for lab, dov in [("C_TA = 10", dict(C_TA=10.0)), ("E_x = 10", dict(E_x=10.0)), ("C_TA = E_x = 10", dict(C_TA=10.0, E_x=10.0)),
                     ("C_TA = E_x = 1", dict(C_TA=1.0, E_x=1.0)), ("C_TA = E_x = 1, F_S = F_T = 1e-13", dict(C_TA=1.0, E_x=1.0, F_S=1e-13, F_T=1e-13))]:
        vals, D = make_vals(base_over); vals.update(dov)
        th, r = scan(vals); show("P5 + " + lab, vals, th, r)
    print("\n[7] eps threshold at P5 + C_TA = E_x = 10")
    for eps in (1e-2, 3e-3, 1e-3, 3e-4, 1e-4):
        vals, D = make_vals(dict(base_over, Ep_X=eps)); vals.update(C_TA=10.0, E_x=10.0)
        th, r = scan(vals)
        print(f"   eps={eps:.0e}: Z0={r['Z0']:.3g} (row {max(r['rows'], key=r['rows'].get)}), Z2={r['Z2']:.3g}, target={r['tgt']:.3g}, theta=({th[0]:.3g},{th[1]:.3g},{th[2]:.3g})")

    print("\n[8] theta_T window (75 redone): for each theta_T, min over (theta_g, theta_l) of Z0, and max of target; theta_e = 1")
    def window(vals):
        TH, TG, TL = np.meshgrid(GRID_T, GRID_G, GRID_L, indexing='ij')
        r = evaluate(vals, TH, TG, TL, 100.0, 1.0)
        z0min = r['Z0'].reshape(len(GRID_T), -1).min(1)
        tmax = r['tgt'].reshape(len(GRID_T), -1).max(1)
        ok = GRID_T[z0min < 1]; ok12 = GRID_T[tmax >= 1e-12]
        w = f"[{ok.min():.3g}, {ok.max():.3g}]" if len(ok) else "EMPTY"
        w12 = f"[{ok12.min():.3g}, {ok12.max():.3g}]" if len(ok12) else "none"
        return w, w12, z0min.min(), tmax.max()
    for lab, over, dov in [("P0 plug-ins, eps = 0.1", {}, {}), ("P2 eps = 1e-6", dict(Ep_X=0.0), {}),
                           ("P4 eps = 1e-5", dict(Ep_X=1e-5, kappa_QB=4.0, eps_l=0.0, L_lg=0.01), {}),
                           ("P4 eps = 1e-6", dict(Ep_X=0.0, kappa_QB=4.0, eps_l=0.0, L_lg=0.01), {}),
                           ("P5 + C_TA = E_x = 10, eps = 3e-4", dict(base_over, Ep_X=3e-4), dict(C_TA=10.0, E_x=10.0)),
                           ("P5 + C_TA = E_x = 10, eps = 1e-6", base_over, dict(C_TA=10.0, E_x=10.0))]:
        vals, D = make_vals(over); vals.update(dov)
        w, w12, zmin, tmax = window(vals)
        print(f"   {lab:36s}: Z0<1 for theta_T in {w:18s} (min Z0 {zmin:.3g});  target >= 1e-12 for theta_T in {w12} (max target {tmax:.3g})")
